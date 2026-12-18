function [reason,same] = gridCompatibility(first,model,tolerance)
%GRIDCOMPATIBILITY Decide whether MODEL can be evaluated at FIRST's nodes.
reason = '';
same = false;
if ~strcmp(first.projDim,model.projDim)
    reason = 'The models mix 1D and 2D results.';
elseif first.epsgCode ~= model.epsgCode
    reason = sprintf('The models use different projections (EPSG %g and %g).', ...
        first.epsgCode,model.epsgCode);
else
    same = isequal(size(model.xy),size(first.xy)) && ...
        ~isempty(model.xy) && all(abs(model.xy-first.xy)<=tolerance,'all');
    if same, return; end
    if strcmp(first.projDim,'1D')
        reason = sprintf('%s has different centerline nodes. Use the same AOI and centerline resolution as %s.', ...
            model.label,first.label);
        return
    end
    if size(model.xy,1)<3 || rank(model.xy-model.xy(1,:))<2
        reason = sprintf('%s has too few 2D nodes for spatial interpolation.',model.label);
        return
    end
    boundary = convhull(model.xy);
    if ~any(inpolygon(first.xy(:,1),first.xy(:,2),model.xy(boundary,1),model.xy(boundary,2)))
        reason = sprintf('%s has no spatial coverage on the nodes of %s.',model.label,first.label);
    end
end
end
