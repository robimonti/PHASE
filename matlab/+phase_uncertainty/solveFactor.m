function value = solveFactor(factor,rhs)
%SOLVEFACTOR Apply L\RHS to a dense or temporary blocked Cholesky factor.
lower = struct('LT',true);
if isnumeric(factor)
    value = linsolve(factor,rhs,lower);
    return
end
value = rhs;
for first = 1:factor.width:factor.size
    last = min(first+factor.width-1,factor.size);
    panel = phase_uncertainty.readFactorPanel(factor,first);
    count = last-first+1;
    solved = linsolve(panel(1:count,:),value(first:last,:),lower);
    value(first:last,:) = solved;
    value(last+1:end,:) = value(last+1:end,:) - panel(count+1:end,:) * solved;
end
end
