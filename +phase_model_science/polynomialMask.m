function mask=polynomialMask(count,originalDegree,protectedDegree,dimension,design)
%POLYNOMIALMASK Select which STmodel polynomial terms enter a refit.
%   MASK = phase_model_science.polynomialMask(COUNT, ORIGINALDEGREE,
%   PROTECTEDDEGREE, DIMENSION) returns a logical mask over the COUNT
%   columns of the space-time polynomial basis used by STmodel.
%   MASK = phase_model_science.polynomialMask(..., DESIGN) also checks each
%   added column against the design matrix DESIGN.
%
%   With PROTECTEDDEGREE == 0 every term is kept. Otherwise the mask keeps
%   the complete polynomial of ORIGINALDEGREE and adds only the terms that
%   contain time (t, and t^2 when PROTECTEDDEGREE == 2). No extra purely
%   spatial term is introduced. The index lists below follow STmodel's
%   term ordering for 1D (s, t) and 2D (x, y, t) polynomials.
%
%   When DESIGN is given, an added term is skipped if it would make the
%   retained columns linearly dependent (sparse or degenerate geometries).
%
%   See also phase_model_science.nativeTrendCheck.
mask=true(count,1);
if protectedDegree==0,return;end
if strcmp(dimension,'1D')
    sizes=[1 3 6 10];linear=[3 6 9];quadratic=[5 10];
else
    sizes=[1 4 10 20];linear=[4 9 10 15 17 20];quadratic=[7 18 19];
end
original=min(count,sizes(originalDegree+1));
mask(:)=false;mask(1:original)=true;
extra=linear;if protectedDegree==2,extra=[extra quadratic];end
extra=sort(extra(extra<=count & extra>original));
% New interactions can be dependent for sparse/degenerate PS geometries.
% Keep the original basis untouched, admitting only independent additions.
for index=extra
    if nargin>=5
        A=design(:,[find(mask)' index]);
        A=A./max(vecnorm(A),eps);
        if rank(A,1e-9)<size(A,2),continue;end
    end
    mask(index)=true;
end
end
