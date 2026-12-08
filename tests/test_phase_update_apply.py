"""Exercise the installed updater as a separate process, including on Windows."""

import json
from pathlib import Path
import shutil
import stat
import subprocess
import sys

import phase_update
import pytest


def _engine(folder: Path, tag: str) -> None:
    folder.mkdir(parents=True)
    for relative in phase_update.REQUIRED_FILES:
        target = folder / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text("fixture", encoding="utf-8")
    (folder / "phase-release.json").write_text(
        json.dumps({"tag": tag, "updateSchema": 1}), encoding="utf-8")


@pytest.mark.parametrize("partial_runtime", [False, True])
def test_apply_replaces_engine_when_updater_runs_from_it(tmp_path, partial_runtime):
    prefix = tmp_path / "PHASE with spaces"
    engine = prefix / "engine"
    _engine(engine, "v7.0.3")
    shutil.copy2(Path(phase_update.__file__), engine / "phase_update.py")
    (engine / "StaMPS").mkdir()
    (engine / "StaMPS" / "runtime.txt").write_text("keep", encoding="utf-8")
    (engine / "TRAIN").mkdir()
    (engine / "TRAIN" / "runtime.txt").write_text("keep", encoding="utf-8")
    (prefix / "install.json").write_text(
        json.dumps({"updateSchema": 1, "version": "v7.0.3"}), encoding="utf-8")
    pending = prefix / "pending-update"
    _engine(pending / "engine", "v7.0.4")
    if partial_runtime:
        for name in ("StaMPS", "TRAIN"):
            staged = pending / "engine" / name
            staged.mkdir()
            (staged / "partial.txt").write_text("incomplete", encoding="utf-8")
        locked_pack = pending / "engine" / "StaMPS" / ".git" / "objects" / "pack" / "partial.idx"
        locked_pack.parent.mkdir(parents=True)
        locked_pack.write_text("read-only Git metadata", encoding="utf-8")
        locked_pack.chmod(stat.S_IREAD)
    (pending / "update.json").write_text(
        json.dumps({"updateSchema": 1, "version": "v7.0.4"}), encoding="utf-8")

    try:
        result = subprocess.run(
            [sys.executable, str(engine / "phase_update.py"), "apply", "--prefix", str(prefix)],
            text=True, capture_output=True, check=False)
        assert result.returncode == 0, result.stdout + result.stderr
    finally:
        if partial_runtime:
            for location in (pending / "engine", prefix / "engine"):
                pack = location / "StaMPS" / ".git" / "objects" / "pack" / "partial.idx"
                if pack.exists():
                    pack.chmod(stat.S_IREAD | stat.S_IWRITE)
    assert phase_update.read_json(prefix / "install.json")["version"] == "v7.0.4"
    assert (prefix / "engine" / "StaMPS" / "runtime.txt").read_text() == "keep"
    assert (prefix / "engine" / "TRAIN" / "runtime.txt").read_text() == "keep"
    # Existing staged files are not removed while repairing a partial copy;
    # required runtime files are overlaid from the installed engine.
    assert (prefix / "engine" / "StaMPS" / "runtime.txt").is_file()


def _managed_install(prefix: Path, tag: str) -> Path:
    engine = prefix / "engine"
    _engine(engine, tag)
    shutil.copy2(Path(phase_update.__file__), engine / "phase_update.py")
    (prefix / "install.json").write_text(
        json.dumps({"updateSchema": 1, "version": tag}), encoding="utf-8")
    return engine


def _stage(prefix: Path, tag: str, files, manifest_extra=None) -> Path:
    candidate = prefix / "pending-update" / "engine"
    candidate.mkdir(parents=True)
    for relative in files:
        target = candidate / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text("fixture", encoding="utf-8")
    manifest = {"tag": tag, "updateSchema": 1, **(manifest_extra or {})}
    (candidate / "phase-release.json").write_text(json.dumps(manifest), encoding="utf-8")
    (prefix / "pending-update" / "update.json").write_text(
        json.dumps({"updateSchema": 1, "version": tag}), encoding="utf-8")
    return candidate


def _run_apply(prefix: Path):
    result = subprocess.run(
        [sys.executable, str(prefix / "engine" / "phase_update.py"), "apply",
         "--prefix", str(prefix)], text=True, capture_output=True, check=False)
    return result.returncode, json.loads(result.stdout)


def test_manifest_required_files_allow_reorganized_engine(tmp_path):
    prefix = tmp_path / "install"
    engine = _managed_install(prefix, "v7.2.9")
    (engine / "PHASE_Preprocessing" / "input_StaMPS.mat").write_text("local", encoding="utf-8")
    layout = ["PHASE_Hub.m", "phase_update.py", "+phase/+hub/App.m"]
    _stage(prefix, "v7.3.0", layout, {"requiredFiles": layout})
    code, reply = _run_apply(prefix)
    assert code == 0, reply
    assert (prefix / "engine" / "+phase" / "+hub" / "App.m").is_file()
    # The old folder is not recreated just to carry a legacy local file.
    assert not (prefix / "engine" / "PHASE_Preprocessing").exists()


def test_manifest_required_files_are_enforced(tmp_path):
    prefix = tmp_path / "install"
    _managed_install(prefix, "v7.2.9")
    _stage(prefix, "v7.3.0", ["PHASE_Hub.m", "phase_update.py"],
           {"requiredFiles": ["PHASE_Hub.m", "+phase/+hub/App.m"]})
    code, reply = _run_apply(prefix)
    assert code == 1 and "incomplete" in reply["error"]
    assert phase_update.read_json(prefix / "install.json")["version"] == "v7.2.9"


def test_core_files_are_required_even_if_manifest_omits_them(tmp_path):
    candidate = tmp_path / "engine"
    candidate.mkdir()
    (candidate / "PHASE_Hub.m").write_text("fixture", encoding="utf-8")
    (candidate / "phase-release.json").write_text(
        json.dumps({"tag": "v7.3.0", "updateSchema": 1, "requiredFiles": []}), encoding="utf-8")
    assert phase_update.missing_files(candidate) == ["phase_update.py"]


def test_manifest_without_list_uses_legacy_required_files(tmp_path):
    candidate = tmp_path / "engine"
    _engine(candidate, "v7.2.8")
    assert phase_update.missing_files(candidate) == []
    (candidate / "+phase_model_beta" / "App.m").unlink()
    assert phase_update.missing_files(candidate) == ["+phase_model_beta/App.m"]


@pytest.mark.parametrize("listed", ["PHASE_Hub.m", ["../outside.m"], ["/abs.m"],
                                    ["a\\b.m"], ["C:/x.m"], [""], [3]])
def test_invalid_required_files_lists_are_rejected(listed):
    with pytest.raises(RuntimeError, match="requiredFiles"):
        phase_update.required_files({"requiredFiles": listed})


def test_release_package_lists_its_required_files(tmp_path):
    import zipfile
    root = Path(phase_update.__file__).resolve().parent
    output = tmp_path / "phase7-engine.zip"
    subprocess.run([sys.executable, str(root / "installer" / "build-update-package.py"),
                    "--tag", "v7.9.9", "--output", str(output), "--dev-build"],
                   check=True, capture_output=True, text=True)
    with zipfile.ZipFile(output) as archive:
        manifest = json.loads(archive.read("phase-release.json"))
        names = set(archive.namelist())
    assert manifest["tag"] == "v7.9.9"
    assert "phase_update.py" in manifest["requiredFiles"]
    assert set(phase_update.required_files(manifest)) <= names
