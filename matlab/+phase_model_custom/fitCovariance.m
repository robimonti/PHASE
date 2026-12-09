function settings=fitCovariance(c,r,config,context,pointIds)
%FITCOVARIANCE Fit the residual space-time covariance for a custom STC model.
%   SETTINGS = phase_model_custom.fitCovariance(C, R, CONFIG, CONTEXT, IDS)
%   arranges the residuals R (one per row of C, PS index in IDS) into a
%   PS x epoch matrix and fits the same empirical covariance functions as
%   the automatic STC engines (nativeCovariance1D or nativeCovariance).
%   The reference epoch and the chosen kernel names are added to SETTINGS.
[~,it]=ismember(c(:,4),context.times);
matrix=nan(size(context.xy,1),numel(context.times));
matrix(sub2ind(size(matrix),pointIds,it))=r;
if strcmp(config.projDim,'1D')
    settings=phase_model_custom.nativeCovariance1D(matrix,[context.s,zeros(size(context.s))],context.times,config);
else
    settings=phase_model_custom.nativeCovariance(matrix,context.xy,context.times,config);
end
settings.referenceDay=context.referenceDay;
settings.timeModel=config.(['tCovModel_STC' config.projDim]);
settings.spaceModel=config.(['sCovModel_STC' config.projDim]);
end
