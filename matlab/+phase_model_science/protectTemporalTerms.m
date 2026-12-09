function statistics=protectTemporalTerms(statistics,mask,degree,dimension)
%PROTECTTEMPORALTERMS Prevent model reduction from dropping requested time terms.
%   STATISTICS = phase_model_science.protectTemporalTerms(STATISTICS, MASK,
%   DEGREE, DIMENSION) sets to Inf the test statistic of the t (and t^2 when
%   DEGREE == 2) polynomial terms, so that STmodel's backward elimination
%   always keeps them. STATISTICS has one value per retained column, i.e.
%   per true entry of MASK. Indices follow STmodel's term ordering:
%   1D: t = 3, t^2 = 5;  2D: t = 4, t^2 = 7.
if degree==0,return;end
if strcmp(dimension,'1D'),indices=[3 5];else,indices=[4 7];end
protected=indices(1:degree);
statistics(ismember(find(mask),protected))=Inf;
end
