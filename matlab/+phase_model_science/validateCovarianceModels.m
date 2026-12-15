function validateCovarianceModels(dimension,timeModel,spaceModel)
%VALIDATECOVARIANCEMODELS Enforce native covariance families by dimension.
% Gaussian times cosine is valid on a line (time or 1D chainage), but is
% not generally a positive-semidefinite isotropic spatial covariance in 2D.
families={'gaussian','exponential','gaussian_cos','gaussian_cosine','gaussian+cosine'};
if ~ismember(timeModel,families)||~ismember(spaceModel,families)
    error('PHASE:covarianceModel','Select a supported temporal and spatial covariance model.');
end
if strcmp(dimension,'2D') && ~ismember(spaceModel,{'gaussian','exponential'})
    error('PHASE:spatialCovariance2D', ...
        ['Gaussian times cosine is available for time and 1D space only. ', ...
         'Select Gaussian or Exponential for the 2D spatial covariance.']);
end
end
