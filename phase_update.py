#!/usr/bin/env python3
"""Stage PHASE 7 GitHub releases and apply them before MATLAB starts.

Only the engine is replaced. Projects live outside the installation; StaMPS
and TRAIN bundled by the installer are carried forward into the new engine.
"""

from __future__ import annotations

import argparse
from contextlib import contextmanager
from datetime import datetime, timezone
import filecmp
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import stat
import ssl
import subprocess
import sys
import tempfile
import time
import urllib.request
import zipfile


API_URL = "https://api.github.com/repos/robimonti/PHASE/releases/latest"
ASSET_NAME = "phase7-engine.zip"
# Files every engine up to v7.2.8 must contain. Since v7.2.9 an engine lists
# its own required files in phase-release.json ("requiredFiles"), so later
# releases can reorganize folders without changing this updater; this tuple is
# only the fallback for manifests without that list.
REQUIRED_FILES = (
    "PHASE_Hub.m", "PHASE_Hub_UI.html", "PHASE_Stamps_Dataset_UI.html", "PHASE_logo.png",
    "PHASE_mod1a.png", "PHASE_mod1b.png", "PHASE_mod2.png",
    "+phase_hub/App.m", "+phase_project/open.m", "+phase_project/displayVersion.m",
    "+phase_project/workflowStatus.m",
    "PHASE_Preprocessing_beta.m", "+phase_model_beta/App.m",
    "+phase_model_beta/ProcessingEngine.m",
    "PHASE_Preprocessing/+phase_preprocessing_beta/ProcessingEngine.m",
    "PHASE_Preprocessing/+phase_stamps_beta/App.m",
    "PHASE_Preprocessing/+phase_stamps_beta/ProcessingContext.m",
)
# Files that must exist whatever the engine layout: the hub entry point (also
# checked by managed_prefix) and this updater, which the launchers call.
CORE_FILES = ("PHASE_Hub.m", "phase_update.py")
# Local files carried over from the installed engine when the new engine has
# the same folder and no file of that name.
LOCAL_FILES = ("project.conf.template", "PHASE_Preprocessing/input_StaMPS.mat",
               "PHASE_Preprocessing/input_preprocessing.mat")
RELEASE_TAG = re.compile(r"^v(\d+)\.(\d+)\.(\d+)$")
MAX_ARCHIVE_BYTES = 1_000_000_000


def copy_runtime_file(source: str, destination: str) -> str:
    """Reuse identical staged files; Windows can deny overwriting locked copies."""
    if Path(destination).is_file() and filecmp.cmp(source, destination, shallow=False):
        return destination
    return shutil.copy2(source, destination)


def read_json(path: Path) -> dict:
    """Read a JSON object (BOM tolerated); reject other JSON values."""
    data = json.loads(path.read_text(encoding="utf-8-sig"))
    if not isinstance(data, dict):
        raise RuntimeError(f"Invalid JSON object: {path}")
    return data


def managed_prefix(path: str) -> tuple[Path, dict]:
    """Resolved prefix and install.json of a managed, updatable PHASE 7 installation."""
    prefix = Path(path).expanduser().resolve()
    metadata = prefix / "install.json"
    if not metadata.is_file() or not (prefix / "engine" / "PHASE_Hub.m").is_file():
        raise RuntimeError("PHASE update requires a managed PHASE 7 installation.")
    info = read_json(metadata)
    if info.get("updateSchema") != 1:
        raise RuntimeError("This installation does not support in-app updates; reinstall PHASE 7.")
    return prefix, info


def safe_relative(name: object) -> bool:
    """True if NAME is a relative POSIX path that stays inside the engine."""
    if not isinstance(name, str) or not name or "\\" in name:
        return False
    path = PurePosixPath(name)
    return (not path.is_absolute() and ":" not in path.parts[0] and
            all(part not in {"", ".", ".."} for part in path.parts))


def required_files(manifest: dict) -> tuple[str, ...]:
    """Files an engine must contain, as listed by its phase-release.json.

    Manifests written before v7.2.9 have no "requiredFiles" list; the legacy
    REQUIRED_FILES apply to them unchanged. A listed manifest always requires
    CORE_FILES as well.
    """
    listed = manifest.get("requiredFiles")
    if listed is None:
        return REQUIRED_FILES
    if not isinstance(listed, list) or not all(safe_relative(name) for name in listed):
        raise RuntimeError("Invalid requiredFiles list in the PHASE release manifest.")
    return tuple(dict.fromkeys(CORE_FILES + tuple(listed)))


def missing_files(engine: Path) -> list[str]:
    """Required files absent from ENGINE, judged by its own release manifest."""
    manifest_path = engine / "phase-release.json"
    if not manifest_path.is_file():
        return ["phase-release.json"]
    return [name for name in required_files(read_json(manifest_path))
            if not (engine / name).is_file()]


def version_tuple(tag: str) -> tuple[int, int, int]:
    """(major, minor, patch) of a vX.Y.Z release tag; PHASE 7 or newer only."""
    match = RELEASE_TAG.fullmatch(tag)
    if not match or int(match.group(1)) < 7:
        raise RuntimeError(f"Unsupported PHASE release tag: {tag}")
    return tuple(int(part) for part in match.groups())


def tls_context() -> ssl.SSLContext:
    """Keep system/custom roots and add certifi for Python macOS installs.

    Loading a CA bundle does not disable hostname or certificate validation.
    Both GitHub metadata and release-asset redirects use this same policy.
    """
    context = ssl.create_default_context()
    try:
        import certifi
    except ImportError:
        # Existing installations may not have certifi; retain verified system
        # trust rather than silently using an unverified connection.
        return context
    context.load_verify_locations(cafile=certifi.where())
    return context


def release_info() -> dict:
    """Version, asset URL and SHA-256 digest of the latest stable GitHub release."""
    request = urllib.request.Request(API_URL, headers={
        "Accept": "application/vnd.github+json", "User-Agent": "PHASE-7-Updater"
    })
    with urllib.request.urlopen(request, timeout=15, context=tls_context()) as response:
        data = json.load(response)
    if data.get("draft") or data.get("prerelease"):
        raise RuntimeError("Latest GitHub release is not a stable PHASE release.")
    tag = data.get("tag_name", "")
    version_tuple(tag)
    asset = next((item for item in data.get("assets", [])
                  if item.get("name") == ASSET_NAME), None)
    if asset is None:
        raise RuntimeError(f"Release {tag} has no {ASSET_NAME} asset.")
    digest = asset.get("digest", "")
    if not re.fullmatch(r"sha256:[0-9a-fA-F]{64}", digest):
        raise RuntimeError(f"Release {tag} has no SHA-256 asset digest.")
    url = asset.get("browser_download_url", "")
    expected = f"https://github.com/robimonti/PHASE/releases/download/{tag}/{ASSET_NAME}"
    if url != expected:
        raise RuntimeError("Unexpected PHASE release asset URL.")
    return {"version": tag, "url": url, "digest": digest.lower()}


def check(prefix: Path, installed: dict) -> dict:
    """Installed and available versions, and whether an update is available."""
    current = installed.get("version", "dev")
    try:
        available = release_info()
    except RuntimeError as error:
        if (str(error).startswith("Unsupported PHASE release tag:") or
                "has no phase7-engine.zip asset" in str(error)):
            return {"current": current, "available": None, "updateAvailable": False}
        raise
    newer = current == "dev" or version_tuple(available["version"]) > version_tuple(current)
    return {"current": current, "available": available["version"], "updateAvailable": newer}


def download_verified(url: str, digest: str, destination: Path) -> None:
    """Download URL to DESTINATION, enforcing the size limit and the SHA-256 digest."""
    request = urllib.request.Request(url, headers={"User-Agent": "PHASE-7-Updater"})
    hash_value = hashlib.sha256()
    total = 0
    with urllib.request.urlopen(request, timeout=60, context=tls_context()) as response, destination.open("wb") as output:
        while True:
            chunk = response.read(1024 * 1024)
            if not chunk:
                break
            total += len(chunk)
            if total > MAX_ARCHIVE_BYTES:
                raise RuntimeError("PHASE release archive is unexpectedly large.")
            hash_value.update(chunk)
            output.write(chunk)
    if hash_value.hexdigest() != digest.split(":", 1)[1]:
        raise RuntimeError("PHASE release checksum does not match GitHub metadata.")


def extract_engine(archive: Path, destination: Path, tag: str) -> None:
    """Extract the release archive into DESTINATION, rejecting unsafe entries."""
    destination.mkdir()
    total = 0
    with zipfile.ZipFile(archive) as package:
        for item in package.infolist():
            member = PurePosixPath(item.filename)
            if (member.is_absolute() or not member.parts or
                    any(part in {"", ".", ".."} for part in member.parts) or
                    "\\" in item.filename or ":" in member.parts[0]):
                raise RuntimeError(f"Unsafe path in PHASE release: {item.filename}")
            mode = (item.external_attr >> 16) & 0o170000
            if mode not in {0, stat.S_IFREG, stat.S_IFDIR}:
                raise RuntimeError(f"Unsupported archive entry: {item.filename}")
            total += item.file_size
            if total > MAX_ARCHIVE_BYTES:
                raise RuntimeError("PHASE release contents are unexpectedly large.")
            target = destination.joinpath(*member.parts)
            if item.is_dir():
                target.mkdir(parents=True, exist_ok=True)
            else:
                target.parent.mkdir(parents=True, exist_ok=True)
                if target.exists():
                    raise RuntimeError(f"Duplicate PHASE release entry: {item.filename}")
                with package.open(item) as source, target.open("wb") as output:
                    shutil.copyfileobj(source, output)
    missing = missing_files(destination)
    if missing:
        raise RuntimeError("Incomplete PHASE 7 update: " + ", ".join(missing))
    bundled_runtime = [name for name in ("StaMPS", "TRAIN")
                       if (destination / name).exists()]
    if bundled_runtime:
        raise RuntimeError("PHASE engine update unexpectedly contains native runtimes: " +
                           ", ".join(bundled_runtime))
    manifest = read_json(destination / "phase-release.json")
    if manifest.get("tag") != tag or manifest.get("updateSchema") != 1:
        raise RuntimeError("PHASE release manifest does not match the GitHub tag.")


def prepare(prefix: Path, installed: dict) -> dict:
    """Download, verify and stage the latest release in <prefix>/pending-update.

    The staged engine is applied by apply() the next time PHASE starts.
    """
    release = release_info()
    current = installed.get("version", "dev")
    if current != "dev" and version_tuple(release["version"]) <= version_tuple(current):
        return {"prepared": False, "version": current, "reason": "already current"}
    with tempfile.TemporaryDirectory(prefix=".phase-download-", dir=prefix) as temporary:
        temporary = Path(temporary)
        archive = temporary / ASSET_NAME
        download_verified(release["url"], release["digest"], archive)
        engine = temporary / "engine"
        extract_engine(archive, engine, release["version"])
        # Optional screening support must not prevent an engine update while
        # offline. The screening entry point retries in its actual processing
        # interpreter, including when this update is applied by an older updater.
        dependency_warning = ""
        probe = next((candidate for candidate in (
            engine / "python/snap2stamps/bin/phase_python_dependencies.py",
            engine / "PHASE_Preprocessing/snap2stamps/bin/phase_python_dependencies.py",
        ) if candidate.is_file()), None)
        if probe is not None:
            try:
                result = subprocess.run([sys.executable, str(probe), "--ensure"],
                                        capture_output=True, text=True, timeout=300)
                if result.returncode:
                    dependency_warning = (result.stdout + result.stderr)[-4000:]
            except (OSError, subprocess.TimeoutExpired) as exc:
                dependency_warning = str(exc)
        staged = temporary / "ready"
        staged.mkdir()
        engine.rename(staged / "engine")
        (staged / "update.json").write_text(json.dumps({
            "updateSchema": 1, "version": release["version"],
            "digest": release["digest"],
        }, indent=2) + "\n", encoding="utf-8")
        pending = prefix / "pending-update"
        previous = temporary / "previous-pending"
        if pending.exists():
            if not (pending / "update.json").is_file():
                raise RuntimeError("Unrecognized pending-update directory; inspect it manually.")
            pending.rename(previous)
        try:
            staged.rename(pending)
        except Exception:
            if previous.exists():
                previous.rename(pending)
            raise
    result = {"prepared": True, "version": release["version"],
              "message": "Close MATLAB, then launch PHASE again to apply the update."}
    if dependency_warning:
        result["dependencyWarning"] = dependency_warning
    return result


@contextmanager
def exclusive_lock(path: Path, timeout: float = 0):
    """Hold an OS-released lock across competing restart/launcher processes."""
    stream = path.open('a+b')
    acquired = False
    try:
        deadline = time.monotonic() + timeout
        while True:
            try:
                if os.name == 'nt':
                    import msvcrt
                    if path.stat().st_size == 0:
                        stream.write(b'0')
                        stream.flush()
                    stream.seek(0)
                    msvcrt.locking(stream.fileno(), msvcrt.LK_NBLCK, 1)
                else:
                    import fcntl
                    fcntl.flock(stream.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
                break
            except OSError as error:
                if time.monotonic() >= deadline:
                    raise RuntimeError('Another PHASE update or restart is already in progress.') from error
                time.sleep(0.1)
        acquired = True
        yield
    finally:
        if acquired:
            if os.name == 'nt':
                import msvcrt
                stream.seek(0)
                msvcrt.locking(stream.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                import fcntl
                fcntl.flock(stream.fileno(), fcntl.LOCK_UN)
        stream.close()


def apply(prefix: Path, installed: dict) -> dict:
    """Serialize transactional engine replacement with every managed launcher."""
    with exclusive_lock(prefix / '.phase-update.lock'):
        return apply_locked(prefix, installed)


def apply_locked(prefix: Path, installed: dict) -> dict:
    """Replace the engine with the staged update, keeping a backup of the old one.

    StaMPS/TRAIN runtimes and local configuration files are carried over from
    the installed engine. On failure the original engine is restored.
    """
    pending = prefix / "pending-update"
    if not pending.exists():
        return {"applied": False, "reason": "no pending update"}
    if not (pending / "update.json").is_file():
        raise RuntimeError("Unrecognized pending-update directory; inspect it manually.")
    update = read_json(pending / "update.json")
    tag = update.get("version", "")
    version_tuple(tag)
    candidate = pending / "engine"
    missing = missing_files(candidate)
    if missing or read_json(candidate / "phase-release.json").get("tag") != tag:
        raise RuntimeError("Pending PHASE update is incomplete.")
    old_engine = prefix / "engine"
    for name in ("StaMPS", "TRAIN"):
        source = old_engine / name
        if source.exists():
            target = candidate / name
            if target.exists():
                # A previous apply may have copied this runtime, then failed
                # before replacing the engine. Merge the authoritative
                # installed copy instead of deleting the staged directory:
                # Git pack files in it can be read-only or locked on Windows.
                if not target.is_dir() or target.is_symlink():
                    raise RuntimeError(f"Invalid staged {name} runtime; inspect pending-update.")
            shutil.copytree(source, target, dirs_exist_ok=True,
                            ignore=shutil.ignore_patterns(".git"),
                            copy_function=copy_runtime_file)
    for name in LOCAL_FILES:
        source = old_engine / name
        target = candidate / name
        # A reorganized engine may no longer have the folder: do not recreate it.
        if source.is_file() and target.parent.is_dir() and not target.exists():
            shutil.copy2(source, target)
    backup = prefix / "backups" / datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    backup.mkdir(parents=True)
    moved_old = False
    moved_new = False
    try:
        old_engine.rename(backup / "engine")
        moved_old = True
        candidate.rename(old_engine)
        moved_new = True
        revised = dict(installed, version=tag, updatedAt=datetime.now(timezone.utc).isoformat())
        temporary_info = prefix / "install.json.new"
        temporary_info.write_text(json.dumps(revised, indent=2) + "\n", encoding="utf-8")
        os.replace(temporary_info, prefix / "install.json")
    except Exception:
        if moved_new:
            old_engine.rename(candidate)
        if moved_old:
            (backup / "engine").rename(old_engine)
        raise
    shutil.rmtree(pending)
    return {"applied": True, "version": tag, "backup": str(backup / "engine")}


def main() -> int:
    """Command line: check | prepare | apply --prefix PREFIX; prints one JSON result."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("check", "prepare", "apply"))
    parser.add_argument("--prefix", required=True)
    args = parser.parse_args()
    try:
        prefix, installed = managed_prefix(args.prefix)
        result = {"check": check, "prepare": prepare, "apply": apply}[args.action](
            prefix, installed)
        print(json.dumps(result, ensure_ascii=False))
        return 0
    except Exception as error:
        print(json.dumps({"error": str(error)}, ensure_ascii=False))
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
