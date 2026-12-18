function [config, message] = aoiGridFromProject(config, sourceRoot, targetRoot)
%AOIGRIDFROMPROJECT Use the AOI and the model grid of another PHASE project.
%   [CONFIG, MESSAGE] = phase_model.aoiGridFromProject(CONFIG, SOURCEROOT,
%   TARGETROOT) copies into CONFIG the area of interest, the project
%   dimension (1D/2D) and the grid and centerline resolutions saved in
%   SOURCEROOT/input_model.mat (Displacement Modeling of another project).
%
%   The 2D grid is meshgrid(min(AOI):resolution:max(AOI)) in the UTM zone
%   chosen from the AOI, and the 1D centerline depends only on the AOI
%   polygon and its resolution, so two projects with the same AOI and
%   resolutions produce the same nodes: their models can be combined node
%   by node (ascending and descending, or different sensors).
%
%   A drawn AOI is copied as a polygon. A shapefile AOI is copied, with its
%   companion files, into the AOI folder of the project at TARGETROOT (when
%   it is a PHASE project), so the configuration does not depend on the
%   other project's folder.
%
%   MESSAGE describes what was copied, for the log.
sourceRoot = char(string(sourceRoot));
if isfile(sourceRoot), sourceRoot = fileparts(sourceRoot); end
if strcmp(canonical(sourceRoot),canonical(targetRoot))
    message = 'AOI and grid are already shared by all tracks of this project.';
    return
end
[source,info] = phase_model.loadConfig(sourceRoot);
if ~info.exists
    error('PHASE_Model:aoiSourceMissing', ...
        'No Displacement Modeling configuration (input_model.mat) in %s.',sourceRoot);
end

if source.flag_AOIbb
    config.flag_AOIbb = true;
    config.aoi_polygon_lonlat = source.aoi_polygon_lonlat;
    for name = {'lonMinAOI','lonMaxAOI','latMinAOI','latMaxAOI'}
        config.(name{1}) = source.(name{1});
    end
    aoiText = 'drawn AOI';
else
    shapefile = char(string(source.filepathAOI));
    if isempty(strtrim(shapefile)) || ~isfile(shapefile)
        error('PHASE_Model:aoiSourceMissing', ...
            'The AOI shapefile of %s was not found: %s',sourceRoot,shapefile);
    end
    config.flag_AOIbb = false;
    config.filepathAOI = copyShapefile(shapefile,sourceRoot,targetRoot);
    aoiText = ['AOI shapefile ' config.filepathAOI];
end
config.projDim = source.projDim;
config.grid_resolution = source.grid_resolution;
config.cline_resolution = source.cline_resolution;
[~,sourceName] = fileparts(canonical(sourceRoot));
if strcmp(config.projDim,'1D')
    spacing = sprintf('centerline every %g m',config.cline_resolution);
else
    spacing = sprintf('grid %g m',config.grid_resolution);
end
message = sprintf(['AOI and grid taken from project %s: %s, %s, %s. ' ...
    'Check coverage against the selected track before modeling.'], ...
    sourceName,aoiText,config.projDim,spacing);
end

function destination = copyShapefile(shapefile,sourceRoot,targetRoot)
%COPYSHAPEFILE Copy a shapefile and its companions into the target AOI folder.
destination = shapefile;
try
    p = phase_project.paths(targetRoot);
catch
    return
end
if ~isfile(p.manifest), return; end
if ~isfolder(p.aoi), mkdir(p.aoi); end
[folder,base] = fileparts(shapefile);
[~,sourceName] = fileparts(canonical(sourceRoot));
newBase = matlab.lang.makeValidName(sprintf('%s_from_%s',base,sourceName));
for extension = {'.shp','.shx','.dbf','.prj','.cpg','.qmd'}
    file = fullfile(folder,[base extension{1}]);
    if isfile(file)
        copyfile(file,fullfile(p.aoi,[newBase extension{1}]),'f');
    end
end
destination = fullfile(p.aoi,[newBase '.shp']);
end

function value = canonical(pathValue)
%CANONICAL Canonical folder path, for comparisons.
value = char(java.io.File(char(string(pathValue))).getCanonicalPath());
end
