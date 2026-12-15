function ensureEra5Dependencies()
%ENSUREERA5DEPENDENCIES Install the optional ERA5 Python packages on first use.
%   phase_stamps.ensureEra5Dependencies() checks that the Python used by
%   PHASE can import PyAPS 0.3.7, the CDS API, NetCDF4 and SciPy, and
%   installs them with pip when it cannot. The installers and the updater
%   never install these packages: only projects that select ERA5, or users
%   who save/test a CDS token, need them.
%
%   A successful check is remembered until MATLAB is closed, so it is run
%   once per session. Errors with PHASE:ERA5Dependencies and the pip/probe
%   output when the packages cannot be installed.
%
%   See also phase_stamps.prepareAtmosphere, phase_stamps.cdsSetup.

persistent ready
if isequal(ready,true), return; end

python = phase_preprocessing.resolvePython(getenv('PHASE_PYTHON'));
probe = fullfile(phase_project.installationRoot(),'python','snap2stamps','bin', ...
    'phase_python_dependencies.py');
fprintf('Checking the ERA5 Python packages (first use installs them; this can take a few minutes)...\n');
[status,output] = system(sprintf('"%s" "%s" --ensure --era5 2>&1',python,probe));
if status ~= 0
    error('PHASE:ERA5Dependencies','ERA5 Python dependencies unavailable: %s',strtrim(output));
end
ready = true;
end
