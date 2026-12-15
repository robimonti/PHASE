function [covariance,whitenedDesign]=backgroundCovariance(influence,design,L)
%BACKGROUNDCOVARIANCE Propagate the background actually fitted by STC.
%   INFLUENCE is the map M captured by estimateBackgroundSigNui from its
%   retained signal/restricted-nuisance coefficients. L*L' is the final
%   collocation covariance. With beta=M*y, propagate M*(L*L')*M', rather than
%   assuming a new GLS fit under the final covariance. Settings and retained
%   terms are conditional. Reuse avoids refactorizing the preceding covariance.
influence=double(influence);design=double(design);
parameterErrors=influence*L;
covariance=parameterErrors*parameterErrors';
covariance=(covariance+covariance')/2;
whitenedDesign=L\design;
end
