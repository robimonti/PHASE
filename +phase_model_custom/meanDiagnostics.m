function info=meanDiagnostics(c,r,ids,context,folder)
%MEANDIAGNOSTICS Check whether the custom-model residuals have zero mean.
%   INFO = phase_model_custom.meanDiagnostics(C, R, IDS, CONTEXT, FOLDER)
%   computes mean, RMS and second moments of the residuals R and writes to
%   FOLDER: custom_residual_mean_by_epoch.csv, custom_residual_mean_by_PS.csv
%   and custom_residual_mean.json.
%
%   A warning is raised when |mean| exceeds 10% of the RMS. The check is
%   descriptive and never triggers an automatic correction.
info=struct('mean',mean(r),'rms',sqrt(mean(r.^2)), ...
    'rawSecondMoment',mean(r.^2),'centeredSecondMoment',mean((r-mean(r)).^2), ...
    'interpretation','Finite-sample descriptive diagnostics; neither proof nor rejection of a zero-mean stochastic process.');
[times,~,groups]=unique(c(:,4));
means=accumarray(groups,r,[],@mean); counts=accumarray(groups,1);
writetable(table(times,means,counts,'VariableNames',{'Time_days','ResidualMean_mm','Count'}), ...
    fullfile(folder,'custom_residual_mean_by_epoch.csv'));
[point,~,groups]=unique(ids);means=accumarray(groups,r,[],@mean);
writetable(table(point,context.xy(point,1),context.xy(point,2),means, ...
    'VariableNames',{'PS_index','X_m','Y_m','ResidualMean_mm'}),fullfile(folder,'custom_residual_mean_by_PS.csv'));
info.warningRatio=0.1;
if abs(info.mean)>info.warningRatio*max(info.rms,eps)
    warning('PHASE:customResidualMean','Residual mean is %.4g mm (RMS %.4g mm). This descriptive warning does not trigger automatic detrending.',info.mean,info.rms);
end
phase_project.writeJson(fullfile(folder,'custom_residual_mean.json'),info);
end
