function K=kernel(a,b,settings)
%KERNEL Separable space-time signal covariance between two coordinate sets.
%   K = phase_model_custom.kernel(A, B, SETTINGS) returns the matrix
%   K(i,j) = Ct(|ti-tj|) * Cs(dij) / variance for rows of A and B given as
%   [x y s t]. The distance d is |si-sj| in 1D and the planar x/y distance
%   in 2D. Ct and Cs are SETTINGS.timeFunction and SETTINGS.spaceFunction;
%   dividing by the temporal variance keeps a single signal variance.
if strcmp(settings.dimension,'1D'), ds=abs(a(:,3)-b(:,3)');
else, ds=hypot(a(:,1)-b(:,1)',a(:,2)-b(:,2)'); end
dt=abs(a(:,4)-b(:,4)');
K=settings.timeFunction(settings.timeParameters,dt).* ...
    settings.spaceFunction(settings.spaceParameters,ds)/settings.timeParameters(1);
end
