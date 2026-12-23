"""Silent, live-output subprocess helpers for PHASE SNAP scripts."""

from __future__ import print_function

from contextlib import contextmanager
import os
from pathlib import Path
import re
import subprocess
import sys


_ORIGINAL_POPEN = subprocess.Popen


def live_popen(*args, **kwargs):
    """Create a Popen-compatible process whose communicate() tees output.

    On Windows CREATE_NO_WINDOW prevents SNAP gpt.exe from flashing separate
    console windows.  Existing PHASE scripts can keep using communicate()[0]
    and returncode while their output is streamed to MATLAB at the same time.
    EXPECTED = (compiled pattern, text) shows TEXT instead of an output line
    that is a normal outcome, not an error; communicate() still returns it.
    """

    expected = kwargs.pop("expected", None)

    if args and isinstance(args[0], (list, tuple)):
        command, notice = safe_gpt_command(args[0])
        args = (command,) + args[1:]
        if notice:
            print(notice, flush=True)
    if os.name == "nt":
        kwargs["creationflags"] = (
            int(kwargs.get("creationflags", 0))
            | int(getattr(subprocess, "CREATE_NO_WINDOW", 0x08000000))
        )
    return _LiveProcess(_ORIGINAL_POPEN(*args, **kwargs), expected)


def _size_bytes(value):
    """Bytes of a "4G"/"512M"/"64K" size, or None."""
    match = re.fullmatch(r"\s*(\d+(?:\.\d+)?)\s*([KMG])\s*", str(value), re.I)
    if not match:
        return None
    return int(float(match.group(1)) * 1024 ** {"K": 1, "M": 2, "G": 3}[match.group(2).upper()])


def _mac_physical_memory():
    """Physical memory of a Mac (8 GiB when it cannot be read)."""
    try:
        return int(subprocess.check_output(
            ["/usr/sbin/sysctl", "-n", "hw.memsize"], text=True, timeout=3).strip())
    except (OSError, ValueError, subprocess.SubprocessError):
        return 8 * 1024 ** 3  # Conservative when macOS cannot report RAM.


def _physical_memory():
    """Read installed RAM without third-party packages on supported systems."""
    if sys.platform == "darwin":
        return _mac_physical_memory()
    if os.name == "nt":
        try:
            import ctypes

            class MemoryStatus(ctypes.Structure):
                _fields_ = [("dwLength", ctypes.c_ulong),
                            ("dwMemoryLoad", ctypes.c_ulong),
                            ("ullTotalPhys", ctypes.c_ulonglong),
                            ("ullAvailPhys", ctypes.c_ulonglong),
                            ("ullTotalPageFile", ctypes.c_ulonglong),
                            ("ullAvailPageFile", ctypes.c_ulonglong),
                            ("ullTotalVirtual", ctypes.c_ulonglong),
                            ("ullAvailVirtual", ctypes.c_ulonglong),
                            ("ullAvailExtendedVirtual", ctypes.c_ulonglong)]

            status = MemoryStatus()
            status.dwLength = ctypes.sizeof(status)
            if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(status)):
                return int(status.ullTotalPhys)
        except (AttributeError, OSError, ValueError):
            pass
    else:
        try:
            return os.sysconf("SC_PHYS_PAGES") * os.sysconf("SC_PAGE_SIZE")
        except (AttributeError, OSError, ValueError):
            pass
    return 8 * 1024 ** 3  # Conservative fallback if RAM cannot be queried.


def _gpt_heap_bytes(gpt, physical):
    """GPT -Xmx heap from gpt.vmoptions; the JVM default (1/4 of RAM) if unset."""
    options = Path(str(gpt)).with_name("gpt.vmoptions")
    try:
        content = options.read_text(encoding="utf-8", errors="replace")
    except OSError:
        content = ""
    values = re.findall(r"(?m)^\s*-Xmx\s*(\d+(?:\.\d+)?\s*[KMG])\s*$", content, re.I)
    heap = _size_bytes(values[-1]) if values else None
    return min(heap or physical // 4, physical)


# Up to this much RAM the original conservative guard applies: these are
# the laptops on which SNAP exhausted memory next to MATLAB.
SMALL_MACHINE_BYTES = 16 * 1024 ** 3
# SNAP's own guidance: tile cache about 70 % of the GPT heap.
CACHE_SHARE_OF_HEAP = 0.70


def safe_gpt_command(command, physical_bytes=None, heap_bytes=None, cpu_count=None):
    """Keep GPT tile cache and threads within what the device can hold.

    On machines with more than 16 GiB of RAM only impossible requests are
    corrected: a tile cache above 70 % of the GPT heap (it would end in an
    out-of-memory error) and more threads than processor cores. On smaller
    machines the cache, threads and tile clearing (-x) stay conservative.
    PHASE_SNAP_MEMORY_GUARD=off disables every change. The PHASE project
    configuration is not rewritten; each change is logged. This changes
    performance, not processing operators or scientific parameters.
    """
    adjusted = list(command)
    if not adjusted or Path(str(adjusted[0])).name.lower() not in {"gpt", "gpt.exe", "gpt.bat"}:
        return adjusted, ""
    if os.environ.get("PHASE_SNAP_MEMORY_GUARD", "").strip().lower() in {"off", "0", "false", "no"}:
        return adjusted, ""
    physical = physical_bytes if physical_bytes is not None else _physical_memory()
    heap = heap_bytes if heap_bytes is not None else _gpt_heap_bytes(adjusted[0], physical)
    cores = cpu_count if cpu_count is not None else (os.cpu_count() or 4)
    mebibyte = 1024 ** 2
    small = physical <= SMALL_MACHINE_BYTES
    if small:
        budget = min(int(physical * 0.08), int(heap * 0.20))
        safe_mebibytes = max(128, 2 ** max(7, (budget // mebibyte).bit_length() - 1))
        safe_threads = min(cores, 2 if physical <= 12 * 1024 ** 3 else 4)
        reason = "%d GiB RAM" % round(physical / 1024 ** 3)
    else:
        safe_mebibytes = max(128, int(heap * CACHE_SHARE_OF_HEAP) // mebibyte)
        safe_threads = max(1, cores)
        reason = "70%% of GPT heap %d GiB" % round(heap / 1024 ** 3)
    safe_cache = safe_mebibytes * mebibyte
    changes = []
    for flag in ("-c", "-q"):
        if flag not in adjusted:
            continue
        index = adjusted.index(flag) + 1
        if index >= len(adjusted):
            continue
        original = str(adjusted[index])
        if flag == "-c":
            requested = _size_bytes(original)
            if requested is None or requested > safe_cache:
                adjusted[index] = "%dM" % safe_mebibytes
        else:
            try:
                requested = int(original)
            except ValueError:
                requested = safe_threads + 1
            if requested > safe_threads:
                adjusted[index] = str(safe_threads)
        if str(adjusted[index]) != original:
            limit = reason if flag == "-c" else "%d cores" % cores if not small else reason
            changes.append("%s %s → %s (%s)" % (flag, original, adjusted[index], limit))
    if small and "-x" not in adjusted:
        adjusted.append("-x")
        changes.append("-x (clear completed tile rows)")
    notice = "PHASE SNAP memory guard: " + ", ".join(changes) if changes else ""
    return adjusted, notice


def macos_gpt_command(command, physical_bytes=None, heap_bytes=None):
    """Backward-compatible name for existing PHASE integrations."""
    return safe_gpt_command(command, physical_bytes, heap_bytes)


class _LiveProcess(object):
    """Popen wrapper whose communicate() streams output while collecting it."""
    def __init__(self, process, expected=None):
        self._process = process
        self._expected = expected

    @property
    def returncode(self):
        return self._process.returncode

    @property
    def stdout(self):
        return self._process.stdout

    def communicate(self, input=None, timeout=None):
        """Stream stdout to the console and return it like Popen.communicate."""
        if input is not None or timeout is not None or self._process.stdout is None:
            return self._process.communicate(input=input, timeout=timeout)

        chunks = []
        while True:
            chunk = self._process.stdout.readline()
            if not chunk:
                if self._process.poll() is not None:
                    break
                continue
            chunks.append(chunk)
            if self._expected and self._expected[0].search(chunk.decode("utf-8", "replace")):
                chunk = (self._expected[1] + "\n").encode("utf-8")
            _forward(chunk)
        self._process.wait()
        return b"".join(chunks), None

    def __getattr__(self, name):
        return getattr(self._process, name)


def _forward(chunk):
    """Write a raw output chunk to the console immediately."""
    stream = getattr(sys.stdout, "buffer", None)
    if stream is not None:
        stream.write(chunk)
        stream.flush()
        return
    if sys.stdout is not None:
        sys.stdout.write(chunk.decode("utf-8", errors="replace"))
        sys.stdout.flush()


class _LogTee:
    """Text stream that writes to the console and to a log file."""
    def __init__(self, stream, log):
        self.stream, self.log = stream, log

    def write(self, text):
        if self.stream is not None:
            self.stream.write(text)
            self.stream.flush()
        self.log.write(text)
        self.log.flush()
        return len(text)

    def flush(self):
        if self.stream is not None:
            self.stream.flush()
        self.log.flush()


@contextmanager
def log_console(path):
    """Keep streamed SNAP diagnostics on disk, including exceptions."""
    import traceback
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, 'a', encoding='utf-8') as log:
        stdout, stderr = sys.stdout, sys.stderr
        sys.stdout, sys.stderr = _LogTee(stdout, log), _LogTee(stderr, log)
        try:
            yield
        except Exception:
            traceback.print_exc(file=log)
            raise
        finally:
            sys.stdout, sys.stderr = stdout, stderr
