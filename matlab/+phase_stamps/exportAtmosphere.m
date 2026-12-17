function destination = exportAtmosphere(workDir,report)
%EXPORTATMOSPHERE Save the atmospheric assessment in the EXPORT folder.
%   DESTINATION = phase_stamps.exportAtmosphere(WORKDIR, REPORT) writes, in
%   EXPORT/files/atmosphere:
%     comparison.mat              - the complete REPORT;
%     acquisition_metrics.csv     - REPORT.metrics per acquisition (date
%                                   yyyy-mm-dd), with the number of
%                                   evaluation PS;
%     deformation_sensitivity.csv - velocity and annual-amplitude change
%                                   per PS, numbered as in the displacement
%                                   export of the dataset;
%     assessment.json             - method, status, warnings and areas;
%     era5_provenance.json        - ERA5 runs only: data and settings used;
%   and EXPORT/figures/atmospheric_assessment.png/.fig (dispersion,
%   correlation and slope with height per acquisition), then publishes the
%   exports. Returns the files folder.
%
%   See also phase_stamps.assessAtmosphere, phase_stamps.publishExports.

destination = fullfile(workDir,'EXPORT','files','atmosphere');
if ~isfolder(destination), mkdir(destination); end
save(fullfile(destination,'comparison.mat'),'report','-v7.3');

% Tables. Column order follows phase_stamps.assessAtmosphere.
metrics = report.metrics;
table = array2table([metrics(:,2:end) report.evaluationCounts],'VariableNames', ...
    {'BeforeMADmm','AfterMADmm','BeforeHeightCorrelation', ...
    'AfterHeightCorrelation','RemovedRMSmm','EvaluationRMSChangeMm', ...
    'BeforeHeightSlopeMmPerKm','AfterHeightSlopeMmPerKm','EvaluationPS'});
dates = datetime(metrics(:,1),'ConvertFrom','datenum','Format','yyyy-MM-dd');
table = addvars(table,string(dates),'Before',1,'NewVariableNames','Date');
writetable(table,fullfile(destination,'acquisition_metrics.csv'));
coordinates = report.corrected.lonlat;
point = (1:size(coordinates,1))';
writetable(array2table([point coordinates report.changes],'VariableNames', ...
    {'Point','Longitude','Latitude','VelocityChangeMmYr','AnnualAmplitudeChangeMm'}), ...
    fullfile(destination,'deformation_sensitivity.csv'));

% Summary and provenance.
summary = struct('method',report.cfg.tropo_method,'comparisonKind',report.comparisonKind, ...
    'independentBranch',report.independentBranch,'status',report.status, ...
    'warnings',{report.warnings},'interpretation',report.interpretation, ...
    'estimationPolygon',report.cfg.atmosphere_estimation_polygon, ...
    'evaluationPolygon',report.cfg.atmosphere_validation_polygon, ...
    'referenceCenter',report.cfg.ref_centre_lonlat,'referenceRadiusM',report.cfg.ref_radius);
phase_project.writeJson(fullfile(destination,'assessment.json'),summary);
provenance = fullfile(workDir,'files','atmosphere','era5_provenance.json');
if strcmp(report.cfg.tropo_method,'a_era5') && isfile(provenance)
    copyfile(provenance,fullfile(destination,'era5_provenance.json'),'f');
end

% Figure: one panel per metric pair, before and after.
figures = fullfile(workDir,'EXPORT','figures');
if ~isfolder(figures), mkdir(figures); end
f = figure('Visible','off','Color','w');
cleanup = onCleanup(@()close(f)); %#ok<NASGU>
tiledlayout(f,3,1);
panels = {2:3,'Evaluation dispersion [mm]'; 4:5,'Correlation with height'; 8:9,'Slope with height [mm/km]'};
for k = 1:size(panels,1)
    nexttile;
    plot(report.days,metrics(:,panels{k,1}),'-o');
    datetick('x','yyyy-mm','keeplimits');
    ylabel(panels{k,2});
    legend('Before','After');
    grid on;
    if k == 1, title(report.comparisonKind,'Interpreter','none'); end
    if k == 2, ylim([-1 1]); end
end
exportgraphics(f,fullfile(figures,'atmospheric_assessment.png'),'Resolution',180);
savefig(f,fullfile(figures,'atmospheric_assessment.fig'));
phase_stamps.publishExports(workDir);
end
