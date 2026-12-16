function p = paths(projectRoot, track)
%PATHS Folder layout of a PHASE project.
%   P = phase_project.paths(PROJECTROOT) returns a struct with the canonical
%   root and every standard folder of the project:
%     root, manifest, layout, input, raw, aoi, processing, preprocessing,
%     stamps, results, exports, model, figures, gis, reports, logs, imports.
%
%   The layout is read from the manifest when one exists, so older projects
%   (v1 and v2) keep their original folder names. New projects and folders
%   without a manifest use the current v3 layout. Folders are not created.
%
%   A project covers one area and may hold several SAR tracks (orbits or
%   sensors), listed in the manifest. Each track has its own SNAP stack:
%   P.preprocessing is the folder of the active track, or of TRACK (its id)
%   with P = phase_project.paths(PROJECTROOT, TRACK). P.tracks lists the
%   tracks (id, name, folder), P.track is the id of the track used and
%   P.preprocessingRoot the folder holding every stack. A project without
%   tracks has one stack in P.preprocessingRoot. StaMPS datasets, exports
%   and models of every track share the project folders.
%
%   See also phase_project.addTrack, phase_project.selectTrack.
if nargin < 2, track = ''; end
track = char(string(track));

projectRoot = char(string(projectRoot));
if isempty(strtrim(projectRoot))
    error('PHASE:ProjectPathMissing','Provide a project folder.');
end
projectRoot = char(java.io.File(projectRoot).getCanonicalPath());
p = struct();
p.root = projectRoot;
p.manifest = fullfile(projectRoot,'phase-project.json');
layout = 'phase-project-v3';
manifest = struct();
if isfile(p.manifest)
    try
        manifest = jsondecode(fileread(p.manifest));
        layout = char(string(manifest.layout));
    catch
        manifest = struct();
        % open() will report the invalid manifest; keep path resolution safe.
    end
end
p.layout = layout;
if strcmp(layout,'phase-project-v1')
    % First PHASE 7 layout (lowercase folder names).
    % Never rename an existing project: its processing state stays usable.
    p.input = fullfile(projectRoot,'input');
    p.raw = fullfile(p.input,'raw');
    p.aoi = fullfile(p.input,'aoi');
    p.processing = fullfile(projectRoot,'processing');
    p.preprocessing = fullfile(p.processing,'preprocessing');
    p.stamps = fullfile(p.processing,'stamps');
    p.results = fullfile(projectRoot,'results');
    p.exports = fullfile(p.results,'exports');
    p.model = fullfile(p.results,'model');
    p.figures = fullfile(p.results,'figures');
    p.gis = fullfile(p.results,'gis');
    p.reports = fullfile(p.results,'reports');
    p.logs = fullfile(projectRoot,'logs');
    p.imports = fullfile(projectRoot,'imports');
elseif strcmp(layout,'phase-project-v2')
    % Intermediate PHASE 7 layout (00_/10_/20_ prefixes).
    p.input = fullfile(projectRoot,'00_INPUT');
    p.raw = fullfile(p.input,'SAR_ARCHIVE');
    p.aoi = fullfile(p.input,'AOI');
    p.processing = fullfile(projectRoot,'10_PROCESSING_INTERNAL');
    p.preprocessing = fullfile(p.processing,'PREPROCESSING');
    p.stamps = fullfile(p.processing,'STAMPS_PSI');
    p.results = fullfile(projectRoot,'20_RESULTS');
    p.exports = fullfile(p.results,'PSI_TIME_SERIES');
    p.model = fullfile(p.results,'DISPLACEMENT_MODELS');
    p.figures = fullfile(p.results,'FIGURES');
    p.gis = fullfile(p.results,'GIS');
    p.reports = fullfile(p.results,'REPORTS');
    p.logs = fullfile(projectRoot,'90_LOGS');
    p.imports = fullfile(projectRoot,'95_IMPORTED_RESULTS');
else
    % Current layout (phase-project-v3).
    p.input = fullfile(projectRoot,'01_INPUT');
    p.raw = fullfile(p.input,'SAR_ARCHIVE');
    p.aoi = fullfile(p.input,'AOI');
    p.processing = fullfile(projectRoot,'02_PROCESSING_INTERNAL');
    p.preprocessing = fullfile(p.processing,'PREPROCESSING');
    p.stamps = fullfile(p.processing,'STAMPS_PSI');
    p.results = fullfile(projectRoot,'03_RESULTS');
    p.exports = fullfile(p.results,'PSI_TIME_SERIES');
    p.model = fullfile(p.results,'DISPLACEMENT_MODELS');
    p.figures = fullfile(p.results,'FIGURES');
    p.gis = fullfile(p.results,'GIS');
    p.reports = fullfile(p.results,'REPORTS');
    p.logs = fullfile(projectRoot,'04_LOGS');
    % Legacy-import metadata is diagnostic state, not a fifth user folder.
    p.imports = p.logs;
end

p.preprocessingRoot = p.preprocessing;
p.tracks = phase_project.trackList(manifest);
p.track = '';
if ~isempty(p.tracks)
    if isempty(track) && isfield(manifest,'activeTrack')
        track = char(string(manifest.activeTrack));
        if ~any(strcmp({p.tracks.id},track)), track = p.tracks(1).id; end
    elseif isempty(track)
        track = p.tracks(1).id;
    end
    index = find(strcmp({p.tracks.id},track),1);
    if isempty(index)
        error('PHASE:TrackUnknown','The project has no track "%s".',track);
    end
    p.track = track;
    if ~isempty(p.tracks(index).folder)
        p.preprocessing = fullfile(p.preprocessingRoot,p.tracks(index).folder);
    end
elseif ~isempty(track)
    error('PHASE:TrackUnknown','The project has no track "%s".',track);
end
end
