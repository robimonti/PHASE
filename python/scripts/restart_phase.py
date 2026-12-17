#!/usr/bin/env python3
"""Restart a managed PHASE installation only after its MATLAB process exits.

The ready handshake happens before MATLAB is asked to quit. The worker and
updater are copied outside engine/, so replacing the engine cannot invalidate
them. No process is killed. Existing platform launchers restore the installed
Python/SNAP environment; restart-result.json carries the project to the hub.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
import uuid


def read_json(path):
    """Read an installation-owned JSON object, including older Windows BOMs."""
    value = json.loads(Path(path).read_text(encoding='utf-8-sig'))
    if not isinstance(value, dict):
        raise ValueError('Expected a JSON object.')
    return value


def write_json(path, value):
    """Atomically publish worker status without exposing partial JSON."""
    path = Path(path)
    temporary = path.with_suffix('.tmp')
    temporary.write_text(json.dumps(value, ensure_ascii=True, indent=2), encoding='utf-8')
    os.replace(temporary, path)


def load_updater(path):
    """Load the private worker copy of the validated production updater."""
    spec = importlib.util.spec_from_file_location('phase_restart_updater', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def pid_alive(pid):
    """True while PID exists; permission failures conservatively mean alive."""
    if os.name == 'nt':
        import ctypes
        kernel = ctypes.WinDLL('kernel32', use_last_error=True)
        kernel.OpenProcess.argtypes = [ctypes.c_ulong, ctypes.c_int, ctypes.c_ulong]
        kernel.OpenProcess.restype = ctypes.c_void_p
        kernel.WaitForSingleObject.argtypes = [ctypes.c_void_p, ctypes.c_ulong]
        kernel.CloseHandle.argtypes = [ctypes.c_void_p]
        handle = kernel.OpenProcess(0x00100000, False, pid)  # SYNCHRONIZE
        if not handle:
            return ctypes.get_last_error() != 87  # invalid PID, not access denied
        try:
            return kernel.WaitForSingleObject(handle, 0) != 0
        finally:
            kernel.CloseHandle(handle)
    try:
        os.kill(pid, 0)
        return True
    except ProcessLookupError:
        return False
    except PermissionError:
        return True


def clean_environment():
    """Child environment without the Python settings MATLAB may have injected.

    An in-process MATLAB Python (pyenv) can leave PYTHONHOME/PYTHONPATH in
    the session environment; another interpreter then starts with the wrong
    standard library or prints start-up errors instead of the JSON reply.
    """
    environment = {key: value for key, value in os.environ.items()
                   if key.upper() not in PYTHON_VARIABLES}
    environment['PYTHONIOENCODING'] = 'utf-8'
    return environment


PYTHON_VARIABLES = ('PYTHONHOME', 'PYTHONPATH', 'PYTHONSTARTUP', 'PYTHONUSERBASE',
                    'PYTHONEXECUTABLE', 'PYTHONNOUSERSITE')


def detached_options():
    """Detach the worker from MATLAB's lifetime and console on each platform."""
    if os.name == 'nt':
        return {'creationflags': subprocess.DETACHED_PROCESS | subprocess.CREATE_NEW_PROCESS_GROUP}
    return {'start_new_session': True}


def launcher_command(prefix):
    """Use the existing installation launcher, never an engine-local script."""
    prefix = Path(prefix)
    if os.name == 'nt':
        launcher = prefix / 'launch-phase.ps1'
        command = [str(Path(os.environ['SystemRoot']) / 'System32/WindowsPowerShell/v1.0/powershell.exe'),
                   '-NoProfile', '-NonInteractive', '-ExecutionPolicy', 'Bypass', '-File', str(launcher)]
    else:
        launcher = prefix / 'launch-phase.sh'
        command = ['/bin/sh', str(launcher)]
    if not launcher.is_file():
        raise RuntimeError('The installed PHASE launcher is missing. Reinstall PHASE to enable automatic restart.')
    return command


def notify_failure(message):
    """Show a startup failure when no MATLAB window could be opened."""
    try:
        if os.name == 'nt':
            import ctypes
            ctypes.windll.user32.MessageBoxW(None, message, 'PHASE update', 0x10)
        elif sys.platform == 'darwin':
            # JSON quoting is also valid for an AppleScript string here; no shell.
            subprocess.run(['osascript', '-e', 'display alert "PHASE update" message ' + json.dumps(message)], check=False)
        elif shutil.which('zenity'):
            subprocess.run(['zenity', '--error', '--title=PHASE update', '--text=' + message], check=False)
    except Exception:
        pass  # The persistent log/result is authoritative when no desktop is available.


def prepare(prefix, parent_pid, project):
    """Validate staged update, detach worker and wait for its ready handshake."""
    prefix = Path(prefix).expanduser().resolve()
    updater_path = prefix / 'engine/phase_update.py'
    updater = load_updater(updater_path)
    updater.managed_prefix(str(prefix))
    parent_pid = int(parent_pid)
    if parent_pid <= 1 or not pid_alive(parent_pid):
        raise RuntimeError('The MATLAB process is no longer available for restart.')
    project = str(Path(project).expanduser().resolve()) if project else ''
    if project and not (Path(project) / 'phase-project.json').is_file():
        raise RuntimeError('The open PHASE project cannot be reopened: its manifest is missing.')
    launcher_command(prefix)
    pending = prefix / 'pending-update'
    tag = read_json(pending / 'update.json').get('version', '')
    updater.version_tuple(tag)
    candidate = pending / 'engine'
    manifest = updater.read_json(candidate / 'phase-release.json')
    if updater.missing_files(candidate) or manifest.get('tag') != tag:
        raise RuntimeError('The staged update is incomplete. Download it again before restarting.')
    job = prefix / 'update-restarts' / uuid.uuid4().hex
    job.mkdir(parents=True)
    shutil.copy2(Path(__file__), job / 'restart_phase.py')
    shutil.copy2(updater_path, job / 'phase_update.py')
    request = {'schema': 1, 'prefix': str(prefix), 'parentPid': parent_pid,
               'project': project, 'tag': tag, 'job': str(job), 'parentTimeout': 120}
    write_json(job / 'request.json', request)
    log = job / 'restart.log'
    with log.open('ab') as stream:
        process = subprocess.Popen([sys.executable, '-I', str(job / 'restart_phase.py'), 'run',
                                    '--request', str(job / 'request.json')], cwd=prefix,
                                   stdin=subprocess.DEVNULL, stdout=stream, stderr=stream,
                                   env=clean_environment(), **detached_options())
    # Antivirus scanning of the freshly copied worker can delay its start.
    deadline = time.monotonic() + 30
    while time.monotonic() < deadline:
        if (job / 'ready.json').is_file():
            ready = read_json(job / 'ready.json')
            if not ready.get('ready'):
                raise RuntimeError(ready.get('error', 'The restart worker could not start.'))
            return {'scheduled': True, 'tag': tag, 'log': str(log)}
        if process.poll() is not None:
            break
        time.sleep(0.05)
    raise RuntimeError('The restart worker did not become ready. MATLAB has not been closed. Log: ' + str(log))


def launch(prefix, log):
    """Start PHASE with the installed launcher and retain its diagnostic output."""
    print('Starting the installed PHASE launcher.', flush=True)
    options = ({'creationflags': subprocess.CREATE_NO_WINDOW | subprocess.CREATE_NEW_PROCESS_GROUP}
               if os.name == 'nt' else detached_options())
    with Path(log).open('ab') as stream:
        child = subprocess.Popen(launcher_command(prefix), cwd=prefix, stdin=subprocess.DEVNULL,
                                 stdout=stream, stderr=stream, env=clean_environment(), **options)
    print('PHASE launcher started: PID ' + str(child.pid), flush=True)
    time.sleep(1)
    status = child.poll()
    if status not in (None, 0):
        raise RuntimeError('The PHASE launcher exited with code ' + str(status))


def run_job(request, alive=pid_alive, launch_fn=launch, sleep=time.sleep):
    """Wait, apply transactionally, recover failed staging and launch once.

    Injectable process/launcher functions permit deterministic failure tests;
    production always uses the operating-system process check and launcher.
    """
    prefix = Path(request['prefix'])
    job = Path(request['job'])
    updater = load_updater(job / 'phase_update.py')
    log = str(job / 'restart.log')
    result = {'schema': 1, 'project': request['project'], 'tag': request['tag'],
              'log': log, 'createdAt': datetime.now(timezone.utc).isoformat()}
    try:
        with updater.exclusive_lock(prefix / '.phase-restart.lock'):
            write_json(job / 'ready.json', {'ready': True})
            deadline = time.monotonic() + request.get('parentTimeout', 120)
            while alive(request['parentPid']):
                if time.monotonic() >= deadline:
                    write_json(job / 'result.json', {**result, 'status': 'cancelled',
                               'message': 'MATLAB did not close. Update remains staged; no files were replaced.'})
                    return
                sleep(0.2)
            print('MATLAB exited. Applying ' + request['tag'], flush=True)
            with updater.exclusive_lock(prefix / '.phase-update.lock', timeout=30):
                pending = prefix / 'pending-update'
                if pending.exists() and read_json(pending / 'update.json').get('version') != request['tag']:
                    raise RuntimeError('The staged update changed after restart was requested.')
                try:
                    pending = prefix / 'pending-update'
                    _, installed = updater.managed_prefix(str(prefix))
                    updater.apply_locked(prefix, installed)
                    installed = updater.read_json(prefix / 'install.json')
                    if installed.get('version') != request['tag']:
                        raise RuntimeError('The expected update was not installed.')
                    result.update(status='installed', message='PHASE ' + request['tag'] + ' was installed successfully.')
                except Exception as error:
                    print('Update failed: ' + str(error), flush=True)
                    # Preserve failed staging for diagnosis; prevent the ordinary
                    # launcher from immediately retrying the failed apply in a loop.
                    pending = prefix / 'pending-update'
                    if pending.exists():
                        failed = prefix / 'failed-updates' / job.name
                        failed.mkdir(parents=True, exist_ok=True)
                        pending.rename(failed / 'pending-update')
                    if not (prefix / 'engine/PHASE_Hub.m').is_file():
                        raise RuntimeError('PHASE could not restore its engine. Inspect backups and ' + log) from error
                    result.update(status='failed', message='The update could not be installed. The previous PHASE version was reopened. ' + str(error))
            write_json(prefix / 'restart-result.json', result)
            write_json(job / 'result.json', result)
            try:
                launch_fn(prefix, log)
            except Exception as error:
                result.update(status='launch_failed', message='PHASE could not reopen automatically. Launch it from its shortcut. ' + str(error))
                write_json(prefix / 'restart-result.json', result)
                write_json(job / 'result.json', result)
                notify_failure(result['message'] + '\nLog: ' + log)
    except Exception as error:
        print(str(error), flush=True)
        write_json(job / 'ready.json', {'ready': False, 'error': str(error)})
        write_json(job / 'result.json', {**result, 'status': 'failed', 'message': str(error)})
        # A pre-handshake error is shown by the still-running MATLAB hub.
        if not alive(request['parentPid']):
            notify_failure(str(error) + '\nLog: ' + log)


def main():
    """CLI prepare returns one JSON reply; run is the detached worker entry."""
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='action', required=True)
    start = sub.add_parser('prepare')
    start.add_argument('--prefix', required=True)
    start.add_argument('--pid', required=True, type=int)
    start.add_argument('--project', default='')
    worker = sub.add_parser('run')
    worker.add_argument('--request', required=True)
    args = parser.parse_args()
    try:
        if args.action == 'prepare':
            print(json.dumps(prepare(args.prefix, args.pid, args.project), ensure_ascii=True))
        else:
            run_job(read_json(args.request))
        return 0
    except Exception as error:
        print(json.dumps({'error': str(error)}, ensure_ascii=True))
        return 1


if __name__ == '__main__':
    raise SystemExit(main())
