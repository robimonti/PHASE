function seriesExportSelfTest()
%SERIESEXPORTSELFTEST Self-test of the PSI displacement export and its reader.
%   phase_stamps.seriesExportSelfTest() writes a synthetic export with
%   phase_stamps.writeSeriesExport, as PHASE StaMPS does, and checks that
%   phase_project.readSeriesExport - used by PHASE Model - reads the XLSX
%   and the CSV unchanged. It also reads the same series saved with ";"
%   and decimal commas (Excel, European locale) and checks that a file
%   without the PHASE layout is refused.
rng(5);
n = 40;
timeDays = 0:12:600;
lon = 12 + 0.01*rand(n,1); lat = 45 + 0.01*rand(n,1);
velocity = 4*randn(n,1);
displacement = velocity*(timeDays/365.25) + randn(n,numel(timeDays));
displacement(:,1) = 0;
series = struct('lon',lon,'lat',lat,'velocity',velocity,'timeDays',timeDays, ...
    'displacement',displacement,'pointId',(101:100+n)');

workDir = tempname; mkdir(workDir);
cleanup = onCleanup(@()rmdir(workDir,'s')); %#ok<NASGU>
paths = phase_stamps.writeSeriesExport(workDir,'synthetic',series);
semicolon = fullfile(workDir,'semicolon.csv');
writeSemicolonCsv(semicolon,series);

for source = {paths.xlsx, paths.csv, semicolon}
    loaded = phase_project.readSeriesExport(source{1});
    assert(isequal(loaded.pointId,series.pointId),'Point numbers changed in %s.',source{1});
    assert(max(abs([loaded.lon - lon; loaded.lat - lat])) < 1e-9,'Coordinates changed in %s.',source{1});
    assert(max(abs(loaded.velocity - velocity)) < 1e-9,'Velocities changed in %s.',source{1});
    assert(isequal(size(loaded.timeDays),size(timeDays)) && max(abs(loaded.timeDays - timeDays)) < 1e-9, ...
        'Epochs changed in %s.',source{1});
    assert(isequal(size(loaded.displacement),size(displacement)) && ...
        max(abs(loaded.displacement(:) - displacement(:))) < 1e-9, ...
        'Displacements changed in %s.',source{1});
end

dated = series;
dated.timeOrigin = datetime(2024,1,3);
dated.timeDays = timeDays + 2;
datedPaths = phase_stamps.writeSeriesExport(workDir,'dated',dated);
assert(phase_model.exportDate(datedPaths.xlsx)==dated.timeOrigin);
assert(phase_model.exportDate(datedPaths.csv)==dated.timeOrigin);
assert(isnat(phase_model.exportDate(semicolon)));

% A later, shorter export with the same name must not keep stale cells.
shorter = series; shorter.lon = lon(1:5); shorter.lat = lat(1:5);
shorter.velocity = velocity(1:5); shorter.pointId = series.pointId(1:5);
shorter.displacement = displacement(1:5,:);
paths = phase_stamps.writeSeriesExport(workDir,'synthetic',shorter);
assert(numel(phase_project.readSeriesExport(paths.xlsx).pointId) == 5,'Stale rows left in the XLSX.');
assert(numel(phase_project.readSeriesExport(paths.csv).pointId) == 5,'Stale rows left in the CSV.');

% A table without the epoch row is refused with a clear error.
plain = fullfile(workDir,'plain.csv');
writematrix([(1:3)' rand(3,6)],plain);
refused = false;
try
    phase_project.readSeriesExport(plain);
catch ME
    refused = strcmp(ME.identifier,'PHASE:SeriesExportLayout');
end
assert(refused,'A file without the epoch row must be refused.');

% A wrapped phase export has the same layout but is not a displacement.
phase_stamps.writeSeriesTable(fullfile(workDir,'synthetic_phW'),{'point','lon','lat'}, ...
    [series.pointId lon lat],series.timeDays,wrapToPi(displacement),datetime(2024,1,1));
phase_project.writeJson(fullfile(workDir,'renamed.json'),struct('quantity','wrapped interferometric phase'));
copyfile(fullfile(workDir,'synthetic_phW.csv'),fullfile(workDir,'renamed.csv'));
for name = {'synthetic_phW.csv','synthetic_phW.xlsx','renamed.csv'}
    refused = false;
    try
        phase_project.readSeriesExport(fullfile(workDir,name{1}));
    catch ME
        refused = strcmp(ME.identifier,'PHASE:SeriesExportWrapped');
    end
    assert(refused,'A wrapped phase export (%s) must be refused.',name{1});
end
verifyDemSeries();
end

function verifyDemSeries()
% v-d is exported for 'dem', and its master phase is subtracted only once.
assert(strcmp(phase_stamps.chooseExportValueType('dem',true,8,'unwrapped'),'v-d'));
folder = tempname; mkdir(folder);
cleanup = onCleanup(@()rmdir(folder,'s')); %#ok<NASGU>
lambda = 0.0555; ref_ps = 1:2; k = lambda*1000/(4*pi);
C_ps_uw = [0.1;0.3;-0.5;0.9]; signal = randn(4,6);
C = C_ps_uw - mean(C_ps_uw(ref_ps));
ph_mm = -(signal - 2*C)*k; %#ok<NASGU>
save(fullfile(folder,'scla2.mat'),'C_ps_uw');
save(fullfile(folder,'ps_plot_ts_v-d.mat'),'ph_mm','lambda','ref_ps');
source = ['case {''v-d''}' newline 'ph_uw=ph_uw-scla.C_ps_uw;' newline 'case {''v-o''}' newline ...
    'if ts_flag==1 % master AOE' newline];
assert(~phase_stamps.restoreMasterPhase(folder,'case {''v-d''} case {''v-o''}'));
assert(phase_stamps.restoreMasterPhase(folder,source));
assert(~phase_stamps.restoreMasterPhase(folder,source),'The correction was applied twice.');
fixed = load(fullfile(folder,'ps_plot_ts_v-d.mat'),'ph_mm');
assert(max(abs(fixed.ph_mm + (signal - C)*k),[],'all') < 1e-10);
end

function writeSemicolonCsv(pathValue,series)
% The layout of the PHASE CSV, with ";" and decimal commas.
handle = fopen(pathValue,'w');
closer = onCleanup(@()fclose(handle));
epochs = numel(series.timeDays);
fprintf(handle,'%s\n',strjoin([{'point','lon','lat','vel'}, ...
    compose('t%d',1:epochs)],';'));
fprintf(handle,'%s\n',strjoin([{'','','',''},number(series.timeDays)],';'));
for k = 1:numel(series.lon)
    fprintf(handle,'%s\n',strjoin(number([series.pointId(k) series.lon(k) ...
        series.lat(k) series.velocity(k) series.displacement(k,:)]),';'));
end
end

function text = number(values)
% Values with 15 significant digits and a decimal comma.
text = strrep(compose('%.15g',values),'.',',');
end
