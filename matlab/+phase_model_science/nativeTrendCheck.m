function [retry,protectedDegree,polyDegree]=nativeTrendCheck(times,residuals,options,protectedDegree,polyDegree,folder,name)
%NATIVETRENDCHECK Decide whether an automatic engine must refit with time terms.
%   [RETRY, PROTECTEDDEGREE, POLYDEGREE] = phase_model_science.nativeTrendCheck(
%   TIMES, RESIDUALS, OPTIONS, PROTECTEDDEGREE, POLYDEGREE, FOLDER, NAME)
%   inspects the residuals (PS x epochs, mm) of an automatic DET/STC fit with
%   phase_model_science.temporalDiagnostic and, if a temporal drift remains,
%   asks the engine to refit its polynomial once with temporal terms kept.
%
%   The requested degree follows OPTIONS.temporalTrend:
%     'auto'      - largest degree suggested for the AOI mean or single PS;
%     'linear'    - 1;   'quadratic' - 2;   'diagnose' - never refit.
%   A retry happens only on the first pass (PROTECTEDDEGREE == 0). The
%   returned PROTECTEDDEGREE is the degree whose time terms must survive
%   model reduction; POLYDEGREE is raised to at least that degree, and one
%   degree more in 'auto' mode when single PS drift differently.
%
%   Diagnostics are written to FOLDER/NAME.* when FOLDER is not empty.
%   This is model selection: observations and outlier mask are unchanged.
%
%   See also phase_model_science.polynomialMask,
%   phase_model_science.protectTemporalTerms.
info=phase_model_science.temporalDiagnostic(times,residuals,folder,name);
requested=0;
switch options.temporalTrend
    case 'auto',requested=max(info.suggestedDegree,info.suggestedPointDegree);
    case 'linear',requested=1;
    case 'quadratic',requested=2;
end
retry=protectedDegree==0 && requested>0;
if retry
    protectedDegree=requested;polyDegree=max(polyDegree,requested);
    if strcmp(options.temporalTrend,'auto') && info.suggestedPointDegree>0
        % Permit spatially varying slopes/curvatures using the native basis.
        polyDegree=max(polyDegree,min(3,requested+1));
    end
    fprintf('Residual temporal check: refitting native polynomial with degree %d temporal terms retained.\n',requested);
end
end
