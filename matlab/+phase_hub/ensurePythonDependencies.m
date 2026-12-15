function ensurePythonDependencies(installRoot,figure)
%ENSUREPYTHONDEPENDENCIES Install missing Python packages after an update.
%   phase_hub.ensurePythonDependencies(INSTALLROOT, FIGURE) runs
%   phase_python_dependencies.py --ensure once per PHASE version and Python
%   interpreter, so that updates applied by older updaters (which did not
%   install new Python packages) still end up with GeoTIFF support.
%
%   Inputs:
%     installRoot - Engine folder of a managed installation. Nothing is done
%                   when its parent folder has no install.json.
%     figure      - Hub uifigure used for progress and error dialogs; may be
%                   empty or hidden, in which case no dialog is shown.
%
%   The result is recorded in <prefix>/python-dependencies.json. A failure
%   is reported as a warning (and a dialog) but never stops the hub.
%   Quality screening repeats the check for its own interpreter, which can
%   differ between projects.
%
%   See also phase_preprocessing.resolvePython.
prefix=fileparts(installRoot);
if ~isfile(fullfile(prefix,'install.json')),return;end
progress=[];
showUI=~isempty(figure)&&isvalid(figure)&&strcmp(figure.Visible,'on');
try
    python=phase_preprocessing.resolvePython(getenv('PHASE_PYTHON'));
    version=phase_project.displayVersion(installRoot);
    marker=fullfile(prefix,'python-dependencies.json');
    if isfile(marker)
        try
            previous=jsondecode(fileread(marker));
            if isfield(previous,'python')&&isfield(previous,'version')&& ...
                    strcmp(previous.python,python)&&strcmp(previous.version,version)
                return;
            end
        catch
            % An interrupted marker write must not suppress the real check.
        end
    end
    if showUI
        progress=uiprogressdlg(figure,'Title','PHASE update', ...
            'Message','Checking Python GeoTIFF and ERA5 support; installing missing packages...', ...
            'Indeterminate','on');
        drawnow;
    end
    script=fullfile(installRoot,'python','snap2stamps','bin','phase_python_dependencies.py');
    [status,output]=system(sprintf('"%s" "%s" --ensure --era5 2>&1',python,script));
    if status~=0,error('PHASE:PythonDependencies','%s',strtrim(output));end
    % Record the successful check so it is not repeated at every launch.
    fid=fopen(marker,'w');
    if fid<0,error('PHASE:DependencyMarker','Cannot save dependency check: %s',marker);end
    cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
    fprintf(fid,'%s',jsonencode(struct('version',version,'python',python)));
catch ME
    warning('PHASE:PythonDependencies','Python dependency check failed: %s',ME.message);
    if ~isempty(progress)&&isvalid(progress),delete(progress);end
    if showUI
        uialert(figure,['Python GeoTIFF/ERA5 support could not be prepared. Check the internet connection ' ...
            'and Python permissions, then restart PHASE or retry the selected feature. ' ME.message], ...
            'Python dependencies unavailable');
    end
    return;
end
if ~isempty(progress)&&isvalid(progress),delete(progress);end
end
