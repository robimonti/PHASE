function geometry = readSeriesGeometry(seriesPath, series)
%READSERIESGEOMETRY Line-of-sight geometry of the points of a PSI export.
%   GEOMETRY = phase_project.readSeriesGeometry(SERIESPATH, SERIES) returns
%   the incidence angle of each point of SERIES (as read by
%   phase_project.readSeriesExport from SERIESPATH) and the heading of the
%   acquisition geometry. The sources, in order:
%     1. <export>_geometry.csv next to the export (PHASE 7.6 and later);
%     2. the _geometry.csv of the export it was derived from (re-referenced
%        or unwrap-corrected exports, through sourceExport in _series.json);
%     3. the StaMPS processing folder of the dataset (EXPORT's parent, or
%        the dataset folder of a PHASE project), for older exports.
%   Points are matched by coordinates.
%
%   GEOMETRY has the fields available (true when at least one point has an
%   incidence), incidenceDeg (one per point, NaN if unknown), headingDeg,
%   orbit, lookSide, source ('file', 'stamps' or 'none') and message.
%   The look side comes from the geometry block of the export's
%   _series.json, else from the los_* columns of the _geometry.csv, else
%   from the StaMPS dataset (phase_stamps.lookSide); 'right' when unknown.
%
%   See also phase_stamps.writeSeriesGeometry, phase_project.pointGeometry.
n = numel(series.lon);
geometry = struct('available',false,'incidenceDeg',NaN(n,1),'headingDeg',NaN, ...
    'orbit','','lookSide','right','lookSideVerified',false,'lookSideSource','Unknown','source','none', ...
    'message','No line-of-sight geometry found for this export.');
[folder,name] = fileparts(char(string(seriesPath)));
lonlat = [double(series.lon(:)) double(series.lat(:))];

visited = {};
while ~isempty(name) && ~any(strcmp(visited,name))
    visited{end+1} = name; %#ok<AGROW>
    file = fullfile(folder,[name '_geometry.csv']);
    if isfile(file)
        try
            rows = readtable(file,'VariableNamingRule','preserve');
            [matched,index] = ismembertol(lonlat,[rows.lon rows.lat],1e-6,'ByRows',true,'DataScale',1);
            if any(matched)
                geometry.incidenceDeg(matched) = rows.incidence_deg(index(matched));
                geometry.headingDeg = rows.heading_deg(index(find(matched,1)));
                [geometry.lookSide,geometry.lookSideVerified,geometry.lookSideSource] = sideOf(folder,name,rows,index(find(matched,1)));
                geometry.source = 'file';
                geometry.message = sprintf('Geometry from %s (%d of %d points).', ...
                    [name '_geometry.csv'],nnz(matched),n);
                break
            end
        catch
            % An unreadable sidecar is treated as missing.
        end
    end
    name = sourceExport(folder,name);
end

if strcmp(geometry.source,'none')
    for workDir = stampsFolders(folder)
        try
            fromStamps = phase_stamps.psGeometry(workDir{1},lonlat(:,1),lonlat(:,2));
        catch
            continue
        end
        if any(fromStamps.matched)
            geometry.incidenceDeg = fromStamps.incidenceDeg;
            geometry.headingDeg = mod(fromStamps.headingDeg,360);
            geometry.lookSide = fromStamps.lookSide;
            geometry.lookSideSource = fromStamps.lookSideSource;
            geometry.lookSideVerified = startsWith(fromStamps.lookSideSource, 'SNAP ');
            geometry.source = 'stamps';
            geometry.message = sprintf('Geometry from the StaMPS folder %s (%d of %d points).', ...
                workDir{1},nnz(fromStamps.matched),n);
            break
        end
    end
end

geometry.available = any(isfinite(geometry.incidenceDeg)) && isfinite(geometry.headingDeg);
if geometry.available
    geometry.orbit = phase_project.orbitDirection(geometry.headingDeg);
end
end

function [side,verified,source] = sideOf(folder,name,rows,row)
%SIDEOF Look side recorded for the export NAME: its _series.json, else the
%   direction of the los_* vectors of ROWS(ROW) compared with both sides.
side = 'right';
verified = false;
source = 'Unknown (geometry vectors do not verify acquisition metadata)';
pathValue = fullfile(folder,[name '_series.json']);
if isfile(pathValue)
    try
        metadata = jsondecode(fileread(pathValue));
        if isfield(metadata,'geometry') && isfield(metadata.geometry,'lookSide')
            value = lower(char(string(metadata.geometry.lookSide)));
            if any(strcmp(value,{'right','left'}))
                side = value;
                if isfield(metadata.geometry, 'lookSideSource')
                    source = char(string(metadata.geometry.lookSideSource));
                    verified = startsWith(source, 'SNAP ');
                end
                return
            end
        end
    catch
        % Unreadable metadata: fall back to the vectors.
    end
end
names = rows.Properties.VariableNames;
if all(ismember({'los_east','los_north','los_up'},names))
    v = [rows.los_east(row) rows.los_north(row) rows.los_up(row)];
    left = phase_project.losVector(rows.incidence_deg(row),rows.heading_deg(row),'left');
    right = phase_project.losVector(rows.incidence_deg(row),rows.heading_deg(row),'right');
    if all(isfinite(v)) && norm(v - left) < norm(v - right), side = 'left'; end
end
end

function name = sourceExport(folder,name)
%SOURCEEXPORT Name of the export NAME was derived from, or ''.
pathValue = fullfile(folder,[name '_series.json']);
name = '';
if ~isfile(pathValue), return; end
try
    metadata = jsondecode(fileread(pathValue));
catch
    return
end
for field = fieldnames(metadata)'
    value = metadata.(field{1});
    if isstruct(value) && isfield(value,'sourceExport')
        name = char(string(value.sourceExport));
        return
    end
end
end

function folders = stampsFolders(folder)
%STAMPSFOLDERS StaMPS processing folders that may hold the export's PS.
folders = {};
[parent,leaf] = fileparts(folder);
if strcmpi(leaf,'EXPORT')
    folders{end+1} = parent;
end
try
    root = phase_project.findRoot(folder);
    if ~isempty(root)
        p = phase_project.paths(root);
        candidate = fullfile(p.stamps,leaf);
        if isfolder(candidate), folders{end+1} = candidate; end
    end
catch
    % Outside a PHASE project only the EXPORT parent is tried.
end
end
