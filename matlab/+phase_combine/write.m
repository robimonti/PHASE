function outputFolder = write(result, parentFolder, baseName)
%WRITE Save a geometry combination.
%   OUTPUTFOLDER = phase_combine.write(RESULT, PARENTFOLDER) writes
%   phase_combine.combine's RESULT into PARENTFOLDER/combined_NNN (first
%   free number):
%     combined_<component>.csv/.xlsx   - series in the PSI export layout
%                                       (phase_project.readSeriesExport):
%                                       point, lon, lat, velocity (mm/year),
%                                       for the nodes resolved at every epoch
%                                       and displacement (mm) per epoch;
%                                       PHASE Model can model them again
%     combined_<component>_series.json - quantity, units, time origin and
%                                       the combination record
%     combined_<component>_std.csv     - the same layout with the standard
%                                       deviation of each epoch (mm); its
%                                       velocity column is the propagated
%                                       velocity standard deviation (mm/year)
%     combined_quality.csv             - per node: north leakage (2D, with
%                                       the weights of the last epoch) or
%                                       nothing more (3D)
%     combined_<component>.tif, _std.tif, _velocity.tif - for 2D grids
%     combination.json                 - sources, options, checks
%   with <component> east, up and, in 3D, north.
%
%   OUTPUTFOLDER = phase_combine.write(..., BASENAME) uses BASENAME
%   instead of 'combined' for the folder and file names.
if nargin < 3 || isempty(baseName), baseName = 'combined'; end
k = 1;
while isfolder(fullfile(parentFolder,sprintf('%s_%03d',baseName,k))), k = k + 1; end
outputFolder = fullfile(parentFolder,sprintf('%s_%03d',baseName,k));
mkdir(outputFolder);

timeDays = days(result.dates - result.dates(1));
quantities = struct('east','east-west displacement (positive east)', ...
    'north','north-south displacement (positive north)', ...
    'up','vertical displacement (positive up)');
record = struct('mode',result.mode,'components',{result.components}, ...
    'created',char(datetime('now','Format','yyyy-MM-dd''T''HH:mm:ss')), ...
    'sources',result.sources,'options',result.options, ...
    'messages',result.report.messages, ...
    'assumption',assumptionText(result), ...
    'uncertainty',fieldOr(result,'uncertainty',''), ...
    'formalStandardDeviation',phase_combine.formalUncertainty());
% Series files hold only the nodes the combination resolved, as PHASE
% Model reads every row as a point; the GeoTIFFs keep the whole grid.
resolved = all(isfinite(result.velocity),2) & ...
    all(all(isfinite(result.displacement),2),3);
for c = 1:numel(result.components)
    name = sprintf('%s_%s',baseName,result.components{c});
    series = struct('lon',result.lonlat(resolved,1),'lat',result.lonlat(resolved,2), ...
        'velocity',result.velocity(resolved,c),'timeDays',timeDays, ...
        'displacement',result.displacement(resolved,:,c),'pointId',result.pointId(resolved), ...
        'timeOrigin',result.dates(1));
    phase_stamps.writeSeriesExport(outputFolder,name,series);
    sigma = series;
    sigma.displacement = result.std(resolved,:,c);
    sigma.velocity = result.velocityStd(resolved,c);
    phase_stamps.writeSeriesExport(outputFolder,[name '_std'],sigma);
    phase_project.writeJson(fullfile(outputFolder,[name '_std_series.json']),struct( ...
        'quantity',['formal standard deviation of ' quantities.(result.components{c})], ...
        'displacementUnit','mm','velocityUnit','mm/year', ...
        'timeOrigin',char(result.dates(1),'yyyy-MM-dd'), ...
        'formalStandardDeviation',record.formalStandardDeviation, ...
        'combination',record));

    phase_project.writeJson(fullfile(outputFolder,[name '_series.json']),struct( ...
        'quantity',quantities.(result.components{c}), ...
        'displacementUnit','mm','velocityUnit','mm/year', ...
        'timeOrigin',char(result.dates(1),'yyyy-MM-dd'), ...
        'combination',record));
    writeRasters(result,c,outputFolder,name);
end

quality = table(result.pointId,result.lonlat(:,1),result.lonlat(:,2), ...
    result.xy(:,1),result.xy(:,2),'VariableNames',{'point','lon','lat','x','y'});
if ~isempty(result.northLeakage)
    quality.north_to_east = result.northLeakage(:,1);
    quality.north_to_up = result.northLeakage(:,2);
end
for component = 1:numel(result.components)
    field = [result.components{component} '_velocity_std_mm_year'];
    quality.(field) = result.velocityStd(:,component);
end
writetable(quality,fullfile(outputFolder,[baseName '_quality.csv']));
phase_project.writeJson(fullfile(outputFolder,'combination.json'),record);
end

function text = assumptionText(result)
%ASSUMPTIONTEXT The modelling assumption, in words, for the records.
if strcmp(result.mode,'3D')
    text = 'East, north and up estimated by weighted least squares.';
else
    leak = median(result.northLeakage,1,'omitnan');
    text = sprintf(['North motion assumed zero. 1 mm of real north motion appears as about ' ...
        '%.2f mm east and %.2f mm up (median over the nodes).'],leak(1),leak(2));
end
end

function writeRasters(result,c,folder,name)
%WRITERASTERS GeoTIFFs of one component for results on a 2D grid.
g = result.grid;
if ~strcmp(g.projDim,'2D') || any(~isfinite([g.gridResolution g.gridSize g.gridOrigin]))
    return
end
rows = round((result.xy(:,2) - g.gridOrigin(2))/g.gridResolution) + 1;
cols = round((result.xy(:,1) - g.gridOrigin(1))/g.gridResolution) + 1;
inside = rows >= 1 & rows <= g.gridSize(1) & cols >= 1 & cols <= g.gridSize(2);
index = sub2ind(g.gridSize,rows(inside),cols(inside));
xLimits = g.gridOrigin(1) + [-0.5, g.gridSize(2) - 0.5]*g.gridResolution;
yLimits = g.gridOrigin(2) + [-0.5, g.gridSize(1) - 0.5]*g.gridResolution;
R = maprefcells(xLimits,yLimits,g.gridSize,'ColumnsStartFrom','north');
nEpochs = size(result.displacement,2);
bands = NaN([g.gridSize nEpochs]); sigma = bands;
for e = 1:nEpochs
    slice = NaN(g.gridSize); slice(index) = result.displacement(inside,e,c); bands(:,:,e) = flip(slice,1);
    slice = NaN(g.gridSize); slice(index) = result.std(inside,e,c); sigma(:,:,e) = flip(slice,1);
end
velocity = NaN(g.gridSize); velocity(index) = result.velocity(inside,c);
geotiffwrite(fullfile(folder,[name '.tif']),bands,R,'CoordRefSysCode',g.epsgCode);
geotiffwrite(fullfile(folder,[name '_std.tif']),sigma,R,'CoordRefSysCode',g.epsgCode);
geotiffwrite(fullfile(folder,[name '_velocity.tif']),flip(velocity,1),R,'CoordRefSysCode',g.epsgCode);
velocityStd = NaN(g.gridSize);
velocityStd(index) = result.velocityStd(inside,c);
geotiffwrite(fullfile(folder,[name '_velocity_std.tif']),flip(velocityStd,1),R,'CoordRefSysCode',g.epsgCode);
end

function value = fieldOr(s,name,default)
%FIELDOR Field NAME of S, or DEFAULT when it is missing.
if isfield(s,name), value = s.(name); else, value = default; end
end
