"""Which Sentinel-1 subswaths the AOI needs, and what a SNAP failure means.

A subswath (IW1, IW2, IW3) that does not touch the AOI is not an error: it is
simply not needed. SNAP reports it as a failed graph, so PHASE reads the
footprint from the product annotation first and runs SNAP only where the AOI
can lie. Every other failure is a real one and is reported with its cause.
"""

import os
import re
import xml.etree.ElementTree as ET
import zipfile

# SNAP TOPSAR-Split message when no burst touches the AOI.
NO_OVERLAP = re.compile(r"wktAOI does not overlap any burst", re.I)
# Subswaths closer than this to the AOI are left to SNAP's own burst test.
MARGIN_DEG = 0.03

_CAUSES = (
    (r"OutOfMemoryError|Java heap space|GC overhead|Cannot construct DataBuffer",
     "SNAP ran out of memory",
     "Lower the SNAP cache or CPU cores, close other programs, then resume from this step."),
    (r"No space left on device|not enough space|spazio .*insufficiente|disk full",
     "the disk is full",
     "Free disk space in the project drive, then resume from this step."),
    (r"zip END header not found|invalid LOC header|invalid CEN|ZipException|Unexpected end of ZLIB|BadZipFile",
     "the image file is damaged or incomplete",
     "Delete the ZIP, download the image again, then resume from step 1."),
    (r"No valid orbit file|Unable to find .*orbit|orbit file .*(not found|could not)|qc\.sentinel1|dataspace\.copernicus",
     "the precise orbit file could not be downloaded",
     "Check the internet connection. For very recent images wait about 20 days, then resume from this step."),
    (r"UnknownHostException|Connection (refused|reset|timed out)|SocketTimeout|SSLHandshake",
     "a download made by SNAP failed",
     "Check the internet connection, then resume from this step."),
    (r"Access is denied|Permission denied|AccessDenied|being used by another process",
     "SNAP could not read or write a file",
     "Close programs using the project folder and check its permissions, then resume from this step."),
)


def _footprint(xml_bytes):
    """Convex quads (lon, lat) between neighbouring geolocation grid points."""
    rows = {}
    for point in ET.fromstring(xml_bytes).iter("geolocationGridPoint"):
        rows.setdefault(int(point.findtext("line")), []).append(
            (int(point.findtext("pixel")), float(point.findtext("longitude")),
             float(point.findtext("latitude"))))
    lines = [sorted(rows[key]) for key in sorted(rows)]
    quads = []
    for upper, lower in zip(lines, lines[1:]):
        for k in range(min(len(upper), len(lower)) - 1):
            quads.append([upper[k][1:], upper[k + 1][1:], lower[k + 1][1:], lower[k][1:]])
    return quads


def _touches(quad, box):
    """Separating-axis test between a convex quad and a lon/lat box."""
    west, south, east, north = box
    lons, lats = [p[0] for p in quad], [p[1] for p in quad]
    if max(lons) < west or min(lons) > east or max(lats) < south or min(lats) > north:
        return False
    corners = [(west, south), (east, south), (east, north), (west, north)]
    for (x0, y0), (x1, y1) in zip(quad, quad[1:] + quad[:1]):
        normal = (y1 - y0, x0 - x1)
        a = [normal[0] * x + normal[1] * y for x, y in quad]
        b = [normal[0] * x + normal[1] * y for x, y in corners]
        if max(a) < min(b) or max(b) < min(a):
            return False
    return True


def swaths_over_aoi(products, box, swaths, margin=MARGIN_DEG):
    """Subset of SWATHS that may touch BOX = (west, south, east, north).

    PRODUCTS are the ZIP files (one or more slices) of one date. A subswath
    whose footprint cannot be read is kept, so SNAP decides. A ZIP that cannot
    be opened raises zipfile.BadZipFile.
    """
    wider = (box[0] - margin, box[1] - margin, box[2] + margin, box[3] + margin)
    known, touching = set(), set()
    for product in products:
        with zipfile.ZipFile(product) as archive:
            for name in archive.namelist():
                match = re.search(r"/annotation/s1[a-d]-(iw[123])-slc-[^/]+\.xml$", name, re.I)
                if not match:
                    continue
                swath = match.group(1).upper()
                if swath in touching:
                    continue
                try:
                    quads = _footprint(archive.read(name))
                except (ET.ParseError, TypeError, ValueError):
                    continue
                if not quads:
                    continue
                known.add(swath)
                if any(_touches(quad, wider) for quad in quads):
                    touching.add(swath)
    return [s for s in swaths if s in touching or s not in known]


def explain_failure(output, returncode):
    """(cause, what to do) for the output of a failed SNAP run."""
    for pattern, cause, action in _CAUSES:
        if re.search(pattern, output, re.I):
            return cause, action
    errors = [line.strip() for line in output.splitlines()
              if re.match(r"\s*(Error:|org\.esa.*Exception|java\..*(Exception|Error)|Caused by:)", line)]
    detail = errors[-1] if errors else "SNAP stopped with exit code %s" % returncode
    return detail[:300], "Read the SNAP lines above in the console, then resume from this step."


class Failures:
    """Real failures of a step, listed together at its end."""

    def __init__(self, step, log):
        self.step, self.log, self.items = step, log, []

    def add(self, item, output, returncode):
        """Record a failed SNAP run and print its cause at once."""
        cause, action = explain_failure(output, returncode)
        self.items.append((item, cause, action))
        self._write("ERROR: %s failed: %s\n" % (item, cause))

    def _write(self, text):
        print(text, flush=True)
        self.log.write(text)
        self.log.flush()

    def finish(self):
        """Exit with an error and a summary when something really failed."""
        if not self.items:
            return
        self._write("%s: %d product(s) failed." % (self.step, len(self.items)))
        for item, cause, _ in self.items[:4]:
            self._write("  %s: %s" % (item, cause))
        if len(self.items) > 4:
            self._write("  ... and %d more, listed above and in the step log." % (len(self.items) - 4))
        for action in dict.fromkeys(entry[2] for entry in self.items[:4]):
            self._write("What to do: %s" % action)
        raise SystemExit(1)


def remove_product(dim_path):
    """Delete the partial output of a failed run (.dim file and .data folder)."""
    import shutil
    if os.path.isfile(dim_path):
        os.remove(dim_path)
    data = os.path.splitext(dim_path)[0] + ".data"
    if os.path.isdir(data):
        shutil.rmtree(data)
