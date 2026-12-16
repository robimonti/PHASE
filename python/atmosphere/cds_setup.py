"""Copernicus CDS API key setup for the ERA5 correction of PHASE.

Called by matlab/+phase_stamps/cdsSetup.m as

    python cds_setup.py status|save|test

and prints one JSON line {ok, message, configured?, source?}. For 'save' the
API key is read from stdin as {"token": ...}: it never appears on a command
line, in a project or in a log. It is stored in ~/.phase/cds.json, protected
with Windows DPAPI or readable only by the user elsewhere, and only after the
CDS server accepted it. An existing CDS setup (CDSAPI_KEY or ~/.cdsapirc) is
used when PHASE has no key of its own; it is never modified.
"""
import argparse
import base64
import contextlib
import io
import json
import os
from pathlib import Path
import re
import tempfile

CDS_URL = 'https://cds.climate.copernicus.eu/api'


def config_path():
    """PHASE's own CDS configuration, in the user profile."""
    return Path.home() / '.phase' / 'cds.json'


def protect(data, decrypt=False):
    """Windows DPAPI, bound to the current user's logon credentials."""
    import ctypes
    from ctypes import wintypes
    class Blob(ctypes.Structure):
        _fields_ = [('size', wintypes.DWORD), ('data', ctypes.POINTER(ctypes.c_ubyte))]
    buffer = ctypes.create_string_buffer(data)
    source = Blob(len(data), ctypes.cast(buffer, ctypes.POINTER(ctypes.c_ubyte)))
    output = Blob()
    function = (ctypes.windll.crypt32.CryptUnprotectData if decrypt
                else ctypes.windll.crypt32.CryptProtectData)
    if not function(ctypes.byref(source), None, None, None, None, 1, ctypes.byref(output)):
        raise OSError('Windows credential protection failed.')
    try:
        return ctypes.string_at(output.data, output.size)
    finally:
        ctypes.windll.kernel32.LocalFree(output.data)


def saved_token():
    """API key saved by PHASE for this user and system, or None."""
    path = config_path()
    if not path.is_file():
        return None
    if os.name != 'nt' and path.stat().st_mode & 0o077:
        raise ValueError('PHASE CDS configuration has unsafe permissions.')
    value = json.loads(path.read_text(encoding='utf-8'))
    if value.get('storage') == 'windows-dpapi' and os.name == 'nt':
        return protect(base64.b64decode(value['secret']), decrypt=True).decode('utf-8')
    if value.get('storage') == 'user-only-file' and os.name != 'nt':
        return value['secret']
    raise ValueError('CDS credentials belong to another user or operating system.')


def store_token(token):
    """Atomically replace only PHASE's configuration, never ~/.cdsapirc."""
    path = config_path()
    path.parent.mkdir(parents=True, exist_ok=True, mode=0o700)
    if os.name == 'nt':
        value = {'storage': 'windows-dpapi', 'secret': base64.b64encode(protect(token.encode())).decode()}
    else:
        value = {'storage': 'user-only-file', 'secret': token}
    fd, temporary = tempfile.mkstemp(prefix='.cds-', dir=path.parent)
    try:
        if os.name != 'nt':
            os.fchmod(fd, 0o600)
        with os.fdopen(fd, 'w', encoding='utf-8') as stream:
            json.dump(value, stream)
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, path)
    finally:
        Path(temporary).unlink(missing_ok=True)


def resolved_token():
    """PHASE's API key, else the one of the existing CDS configuration."""
    token = saved_token()
    if token:
        return token
    from cdsapi.api import get_url_key_verify
    return get_url_key_verify(CDS_URL, None, True)[1]


def create_client():
    """Same credential selection for actual ERA5 downloads and GUI checks."""
    import cdsapi
    return cdsapi.Client(url=CDS_URL, key=resolved_token(), verify=True, quiet=True, debug=False)


def authenticate(token=None):
    """Read-only official authentication check; no data job or licence acceptance."""
    from ecmwf.datastores import Client
    if token is None:
        token = resolved_token()
    kwargs = dict(url=CDS_URL, timeout=(5, 15), maximum_tries=1,
                  retry_after=0, progress=False)
    if token:
        kwargs['key'] = token
    client = Client(**kwargs)
    client.check_authentication()


def status():
    """Say whether an API key is configured, without contacting CDS."""
    own = config_path().is_file()
    rc_file = Path(os.environ.get('CDSAPI_RC', str(Path.home() / '.cdsapirc')))
    external = bool(os.environ.get('CDSAPI_KEY')) or rc_file.is_file()
    if own:
        source = 'profile'
    elif external:
        source = 'cdsapirc'
    else:
        source = 'none'
    if own:
        message = 'An API key is saved in your user profile. Test the connection to check it with CDS.'
    elif external:
        message = 'Using your existing CDS configuration (~/.cdsapirc or CDSAPI_KEY). Test the connection to check it with CDS.'
    else:
        message = 'No API key yet. Paste your CDS API key, then verify and save it.'
    return {'ok': True, 'configured': own or external, 'source': source, 'message': message}


def run(action, token=None):
    """Perform ACTION ('status', 'save' or 'test') and return the JSON answer."""
    if action == 'status':
        return status()
    if action == 'test' and not status()['configured']:
        return {'ok': False, 'stage': 'verify', 'configured': False, 'source': 'none',
                'message': 'No API key is saved yet. Paste your CDS API key, then choose Verify and save.'}
    if action == 'save':
        token = (token or '').strip()
        if not re.fullmatch(r'[A-Za-z0-9._~+/=-]{16,1024}', token):
            return {'ok': False, 'stage': 'verify', 'message': 'This does not look like a CDS API key. Paste only the key shown on your CDS profile page, without "key:", spaces or the old UID:KEY format.'}
    try:
        # Third-party exceptions/logs may carry headers or account information.
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            authenticate(token if action == 'save' else None)
        if action == 'save':
            store_token(token)
        return {'ok': True, 'configured': True, 'source': 'profile' if action == 'save' else status()['source'],
                'message': 'CDS accepted the API key' + (' and PHASE saved it in your user profile.' if action == 'save' else '.') +
                ' Remember to accept the ERA5 licence on the CDS website: this check does not download data.'}
    except Exception as exc:
        code = getattr(getattr(exc, 'response', None), 'status_code', None)
        if code in (401, 403):
            message = 'CDS rejected the API key. Copy it again from your CDS profile page.'
        elif isinstance(exc, (OSError, ValueError)):
            message = 'The API key could not be checked. Check your internet connection and the permissions of your user profile.'
        else:
            message = 'CDS could not be reached. Check your internet connection and the CDS service status, then retry.'
        return {'ok': False, 'stage': 'verify', 'message': message + (' Nothing was saved.' if action == 'save' else '')}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=['status', 'save', 'test'])
    args = parser.parse_args()
    try:
        import sys
        payload = json.loads(sys.stdin.read(8192) or '{}') if args.action == 'save' else {}
        result = run(args.action, payload.get('token'))
    except Exception:
        result = {'ok': False, 'message': 'CDS setup could not be completed. Check Python dependencies and user-profile permissions.'}
    print(json.dumps(result))
