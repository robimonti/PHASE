function destination=exportAtmosphere(workDir,report)
%EXPORTATMOSPHERE Save the complete comparison, metrics and editable figures.
destination=fullfile(workDir,'EXPORT','files','atmosphere');
if ~isfolder(destination),mkdir(destination);end
save(fullfile(destination,'comparison.mat'),'report','-v7.3');
metrics=report.metrics;
table=array2table([metrics report.evaluationCounts], 'VariableNames', ...
    {'MatlabDate','BeforeMADmm','AfterMADmm','BeforeHeightCorrelation', ...
    'AfterHeightCorrelation','RemovedRMSmm','EvaluationRMSChangeMm','EvaluationPS'});
writetable(table,fullfile(destination,'acquisition_metrics.csv'));
coordinates=report.corrected.lonlat;
writetable(array2table([coordinates report.changes], 'VariableNames', ...
    {'Longitude','Latitude','VelocityChangeMmYr','AnnualAmplitudeChangeMm'}), ...
    fullfile(destination,'deformation_sensitivity.csv'));
summary=struct('method',report.cfg.tropo_method,'comparisonKind',report.comparisonKind, ...
    'independentBranch',report.independentBranch,'status',report.status, ...
    'warnings',{report.warnings},'interpretation',report.interpretation, ...
    'estimationPolygon',report.cfg.atmosphere_estimation_polygon, ...
    'evaluationPolygon',report.cfg.atmosphere_validation_polygon, ...
    'referenceCenter',report.cfg.ref_centre_lonlat,'referenceRadiusM',report.cfg.ref_radius);
phase_project.writeJson(fullfile(destination,'assessment.json'),summary);
provenance=fullfile(workDir,'files','atmosphere','era5_provenance.json');
if strcmp(report.cfg.tropo_method,'a_era5')&&isfile(provenance)
    copyfile(provenance,fullfile(destination,'era5_provenance.json'),'f');
end
figures=fullfile(workDir,'EXPORT','figures');if ~isfolder(figures),mkdir(figures);end
f=figure('Visible','off','Color','w');cleanup=onCleanup(@()close(f)); %#ok<NASGU>
tiledlayout(f,2,1);nexttile;
plot(report.days,metrics(:,2:3),'-o');datetick('x','yyyy-mm','keeplimits');
ylabel('Evaluation dispersion [mm]');legend('Before','After');grid on;
title(report.comparisonKind,'Interpreter','none');nexttile;
plot(report.days,metrics(:,4:5),'-o');datetick('x','yyyy-mm','keeplimits');
ylabel('Correlation with height');legend('Before','After');grid on;ylim([-1 1]);
exportgraphics(f,fullfile(figures,'atmospheric_assessment.png'),'Resolution',180);
savefig(f,fullfile(figures,'atmospheric_assessment.fig'));
phase_stamps.publishExports(workDir);
end
