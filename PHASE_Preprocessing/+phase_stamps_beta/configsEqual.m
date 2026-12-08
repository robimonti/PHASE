function equal = configsEqual(left, right)
%CONFIGSEQUAL True if two StaMPS configurations are identical.
%   EQUAL = phase_stamps_beta.configsEqual(LEFT, RIGHT) ignores the order
%   of the fields and treats NaN values as equal.

leftNames = sort(fieldnames(left));
rightNames = sort(fieldnames(right));
if ~isequal(leftNames, rightNames)
    equal = false;
    return
end
equal = true;
for k = 1:numel(leftNames)
    name = leftNames{k};
    if ~isequaln(left.(name), right.(name))
        equal = false;
        return
    end
end
end
