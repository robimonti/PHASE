function checkMarginals(state,sigma)
%CHECKMARGINALS Verify every exported marginal of a small synthetic model.
%   Unit selectors also exercise the ordering of nodes and epochs.
for k = 1:numel(sigma)
    weights = sparse(1,k,1,1,numel(sigma));
    expected = sigma(k)^2;
    actual = phase_uncertainty.propagate(state,weights);
    assert(abs(expected-actual) <= 1e-8 * max(1,expected), ...
        '%s sample %d: propagated variance %.12g, model variance %.12g.', ...
        state.kind,k,actual,expected);
end
end
