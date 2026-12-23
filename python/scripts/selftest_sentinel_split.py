"""Self-test of the Sentinel-1 split step with a simulated SNAP.

Usage: python selftest_sentinel_split.py EMPTY_FOLDER

Four synthetic dates: normal, AOI just outside one subswath, SNAP out of
memory, damaged ZIP. Only the last two may be reported as failures.
"""

import os
from pathlib import Path
import subprocess
import sys
import zipfile

ROOT = Path(sys.argv[1]).resolve()
BIN = Path(__file__).resolve().parent.parent / "snap2stamps" / "bin"
sys.path.insert(0, str(BIN))
from phase_sentinel_swaths import explain_failure, swaths_over_aoi  # noqa: E402

FAKE_GPT = """#!/bin/sh
case "$(cat "$1")" in
  *IW1*) echo "Error: [NodeId: TOPSAR-Split] wktAOI does not overlap any burst"; exit 1;;
  *20210118*) echo "java.lang.OutOfMemoryError: Java heap space"; exit 1;;
esac
out=$(sed -n 's/.*<file>\\(.*\\.dim\\)<.*/\\1/p' "$1"); mkdir -p "${out%.dim}.data"; echo ok > "$out"
"""


def annotation(west, east):
    """Geolocation grid of a slanted subswath between two longitudes."""
    points = []
    for line in range(4):
        for pixel in range(5):
            lon = west + (east - west) * pixel / 4 - 0.1 * line
            points.append("<geolocationGridPoint><line>%d</line><pixel>%d</pixel><latitude>%f</latitude>"
                          "<longitude>%f</longitude></geolocationGridPoint>"
                          % (line * 1500, pixel * 5000, 45.0 + 0.2 * line + 0.05 * pixel, lon))
    return "<product>" + "".join(points) + "</product>"


def product(date):
    """A ZIP with the annotations of three neighbouring subswaths."""
    name = f"S1A_IW_SLC__1SDV_{date}T171404_{date}T171432_009213_0124E4_AB7F"
    folder = ROOT / "slaves" / date
    folder.mkdir(parents=True)
    path = folder / (name + ".zip")
    with zipfile.ZipFile(path, "w") as archive:
        for swath, limits in {"iw1": (8.0, 9.0), "iw2": (9.0, 10.0), "iw3": (10.0, 11.0)}.items():
            archive.writestr(f"{name}.SAFE/annotation/s1a-{swath}-slc-vv-{date}t1.xml", annotation(*limits))
            archive.writestr(f"{name}.SAFE/annotation/calibration/calibration-s1a-{swath}-slc-vv.xml", "<x/>")
    return path


ALL = ["IW1", "IW2", "IW3"]
first = product("20210106")
for date in ("20210112", "20210118"):
    product(date)
broken = ROOT / "slaves" / "20210124"
broken.mkdir()
(broken / "S1A_IW_SLC__1SDV_20210124T171404_20210124T171432_009213_0124E4_AB7F.zip").write_text("damaged")

assert swaths_over_aoi([first], (9.3, 45.3, 9.4, 45.35), ALL) == ["IW2"]
assert swaths_over_aoi([first], (8.8, 45.3, 9.4, 45.35), ALL) == ["IW1", "IW2"]
assert swaths_over_aoi([first], (20, 45, 21, 46), ALL) == []
assert explain_failure("Error: [NodeId: Write] No space left on device", 1)[0] == "the disk is full"
assert explain_failure("INFO: x\nError: [NodeId: Read] odd problem", 1)[0].endswith("odd problem")

if os.name != "nt":
    gpt = ROOT / "gpt"
    gpt.write_text(FAKE_GPT)
    gpt.chmod(0o755)
    (ROOT / "logs").mkdir()
    # IW1 is within the margin, so SNAP itself rejects it.
    conf = {"PROJECTFOLDER": ROOT, "GRAPHSFOLDER": BIN.parent / "graphs", "SWATHS": "IW1,IW2,IW3",
            "MASTER": ROOT / "master" / "x_split_IW2_Orb.dim", "POLARISATION": "VV",
            "LONMIN": 8.93, "LATMIN": 45.3, "LONMAX": 8.94, "LATMAX": 45.31,
            "GPTBIN_PATH": gpt, "CPU": 1, "CACHE": "1G"}
    (ROOT / "project.conf").write_text("".join(f"{k}={v}\n" for k, v in conf.items()))
    run = subprocess.run([sys.executable, str(BIN / "SEN_splitting_slaves.py"), str(ROOT / "project.conf")],
                         cwd=BIN, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    text = run.stdout
    assert run.returncode == 1, text
    assert "Slave split: 2 product(s) failed." in text, text
    assert "SNAP ran out of memory" in text and "damaged or incomplete" in text, text
    assert "does not overlap" not in text and text.count("IW1 not needed") == 3, text
    assert (ROOT / "split/20210106/20210106_IW2.dim").is_file(), text
    assert not (ROOT / "split/20210118/20210118_IW2.dim").exists(), text
print("Sentinel-1 split self-test passed.")
