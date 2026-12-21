function [covariance,whitenedDesign]=backgroundCovariance(influence,design,L)
%BACKGROUNDCOVARIANCE Propagate the background actually fitted by STC.
%   INFLUENCE is the map M captured by estimateBackgroundSigNui from its
%   retained signal/restricted-nuisance coefficients. L*L' is the final
%   collocation covariance. With beta=M*y, propagate M*(L*L')*M', rather than
%   assuming a new GLS fit under the final covariance. Settings and retained
%   terms are conditional. Reuse avoids refactorizing the preceding covariance.
influence=double(influence);design=double(design);
if isnumeric(L)
    parameterErrors = influence * L;
else
    parameterErrors = zeros(size(influence));
    for first = 1:L.width:L.size
        last = min(first+L.width-1,L.size);
        panel = phase_uncertainty.readFactorPanel(L,first);
        parameterErrors(:,first:last) = influence(:,first:end) * panel;
    end
end
covariance=parameterErrors*parameterErrors';
covariance=(covariance+covariance')/2;
whitenedDesign=phase_uncertainty.solveFactor(L,design);
end
