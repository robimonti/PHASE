function destination = exportAtmosphere(workDir,report)
%EXPORTATMOSPHERE Save the atmospheric assessment in the EXPORT folder.
%   DESTINATION = phase_stamps.exportAtmosphere(WORKDIR, REPORT) writes, in
%   EXPORT/files/atmosphere:
%     comparison.mat              - the complete REPORT;
%     acquisition_metrics.csv     - REPORT.metrics per acquisition, with
%                                   the number of evaluation PS;
%     deformation_sensitivity.csv - velocity and annual-amplitude change
%                                   per PS;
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
table = array2table([metrics report.evaluationCounts],'VariableNames', ...
    {'MatlabDate','BeforeMADmm','AfterMADmm','BeforeHeightCorrelation', ...
    'AfterHeightCorrelation','RemovedRMSmm','EvaluationRMSChangeMm', ...
    'BeforeHeightSlopeMmPerKm','AfterHeightSlopeMmPerKm','EvaluationPS'});
writetable(table,fullfile(destination,'acquisition_metrics.csv'));
coordinates = report.corrected.lonlat;
writetable(array2table([coordinates report.changes],'VariableNames', ...
    {'Longitude','Latitude','VelocityChangeMmYr','AnnualAmplitudeChangeMm'}), ...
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
