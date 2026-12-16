function preview = aoiPreview(projectRoot, hubUiDir)
%AOIPREVIEW Area of interest of a project, ready for a hub thumbnail.
%   PREVIEW = phase_hub.aoiPreview(PROJECTROOT, HUBUIDIR) returns a struct
%     polygon - AOI vertices [lon lat] (N x 2), empty when unknown
%     zoom    - zoom level of the satellite tiles (0 when there are none)
%     tiles   - struct array with fields x, y, url (relative to HUBUIDIR)
%   The AOI is the one last used to search Sentinel-1 scenes
%   (downloadasf/last_download_request.json). The tiles are taken from the
%   basemap tiles that the module maps already cached in prefdir; none is
%   downloaded. They are copied to HUBUIDIR/map_tiles so the hub page can
%   load them. When no zoom level covers the AOI with cached tiles, TILES
%   is empty and the page draws the outline alone.

preview = struct('polygon',zeros(0,2),'zoom',0, ...
    'tiles',struct('x',{},'y',{},'url',{}));
request = fullfile(projectRoot,'downloadasf','last_download_request.json');
if ~isfile(request), return; end
try
    last = jsondecode(fileread(request));
catch
    return
end
if ~isfield(last,'aoi') || ~isstruct(last.aoi), return; end
polygon = zeros(0,2);
for name = {'coordinates','corners'}
    if isfield(last.aoi,name{1})
        polygon = asMatrix(last.aoi.(name{1}));
    end
end
valid = all(isfinite(polygon),2) & abs(polygon(:,1))<=180 & abs(polygon(:,2))<=85;
polygon = polygon(valid,:);
if size(polygon,1) < 3, return; end
preview.polygon = polygon;

% Bounding box with a margin, then the most detailed zoom whose tiles
% (at most 3 x 3) are all in a module cache.
lon = polygon(:,1); lat = polygon(:,2);
padLon = max((max(lon)-min(lon))*.25,.005); padLat = max((max(lat)-min(lat))*.25,.005);
box = [min(lon)-padLon max(lon)+padLon min(lat)-padLat max(lat)+padLat];
cacheRoot = fileparts(hubUiDir);
modules = {'preprocessing','stamps','model'};
for zoom = 15:-1:4
    [xs,ys] = tileRange(box,zoom);
    if numel(xs)*numel(ys) > 9, continue; end
    sources = cell(numel(xs),numel(ys));
    complete = true;
    for i = 1:numel(xs)
        for j = 1:numel(ys)
            sources{i,j} = cachedTile(cacheRoot,modules,zoom,xs(i),ys(j));
            if isempty(sources{i,j}), complete = false; break; end
        end
        if ~complete, break; end
    end
    if ~complete, continue; end
    for i = 1:numel(xs)
        for j = 1:numel(ys)
            relative = sprintf('map_tiles/imagery/%d/%d/%d.jpg',zoom,xs(i),ys(j));
            target = fullfile(hubUiDir,strrep(relative,'/',filesep));
            if ~isfile(target)
                if ~isfolder(fileparts(target)), mkdir(fileparts(target)); end
                copyfile(sources{i,j},target,'f');
            end
            preview.tiles(end+1) = struct('x',xs(i),'y',ys(j),'url',relative);
        end
    end
    preview.zoom = zoom;
    return
end
end

function [xs,ys] = tileRange(box,zoom)
%TILERANGE Web Mercator tile columns and rows covering BOX at ZOOM.
n = 2^zoom;
tx = @(lon) floor((lon+180)/360*n);
ty = @(lat) floor((1-log(tand(lat)+secd(lat))/pi)/2*n);
xs = max(0,tx(box(1))):min(n-1,tx(box(2)));
ys = max(0,ty(box(4))):min(n-1,ty(box(3)));
end

function source = cachedTile(cacheRoot,modules,zoom,x,y)
%CACHEDTILE Path of a cached imagery tile in any module, or ''.
source = '';
for k = 1:numel(modules)
    candidate = fullfile(cacheRoot,modules{k},'map_tiles','imagery', ...
        sprintf('%d',zoom),sprintf('%d',x),sprintf('%d.jpg',y));
    if isfile(candidate), source = candidate; return; end
end
end

function matrix = asMatrix(value)
%ASMATRIX Coordinates decoded from JSON as an N x 2 double matrix.
if iscell(value)
    value = cellfun(@(row) double(row(:)'),value,'UniformOutput',false);
    value = vertcat(value{:});
end
matrix = double(value);
if size(matrix,2) ~= 2 && size(matrix,1) == 2, matrix = matrix'; end
if size(matrix,2) ~= 2, matrix = zeros(0,2); end
end
