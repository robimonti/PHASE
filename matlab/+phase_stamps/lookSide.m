function [side, source] = lookSide(workDir)
%LOOKSIDE Antenna look side ('right' or 'left') of a StaMPS dataset.
%   [SIDE, SOURCE] = phase_stamps.lookSide(WORKDIR) reads the SNAP
%   attribute antenna_pointing from the products of the dataset's stack
%   (phase_stamps.preprocessingFolder; other tracks' TRACK_ folders are
%   skipped). SIDE is 'right' when the metadata cannot be found: every
%   Sentinel-1 acquisition is right-looking; COSMO-SkyMed and NISAR can
%   look left. SOURCE names the file used, or says that the default was
%   applied.
%
%   See also phase_stamps.psGeometry, phase_project.losVector.
side = 'right';
source = 'default (no SNAP antenna_pointing found; right-looking assumed)';
try
    cfg = phase_stamps.loadConfig(workDir);
    stack = phase_stamps.preprocessingFolder(cfg);
catch
    return
end
if isempty(stack) || ~isfolder(stack), return; end
files = dir(fullfile(stack,'**','*.dim'));
files = files(~startsWith({files.folder},fullfile(stack,'TRACK_')));
pattern = '<MDATTR name="antenna_pointing"[^>]*>\s*([A-Za-z]+)\s*<';
for k = 1:numel(files)
    try
        token = regexp(fileread(fullfile(files(k).folder,files(k).name)),pattern,'tokens','once');
    catch
        continue
    end
    if ~isempty(token) && any(strcmpi(token{1},{'right','left'}))
        side = lower(token{1});
        source = ['SNAP ' files(k).name];
        return
    end
end
end
