function result = configsEqual(left,right)
%CONFIGSEQUAL True if two Model configurations are identical.
%   RESULT = phase_model_beta.configsEqual(LEFT, RIGHT) ignores the order of
%   the fields and treats NaN values as equal (isequaln).

result = isequaln(orderfields(left),orderfields(right));
end
