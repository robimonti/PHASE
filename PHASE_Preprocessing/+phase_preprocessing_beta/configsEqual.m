function tf = configsEqual(left, right)
%CONFIGSEQUAL True if two preprocessing configurations are equivalent.
%   TF = phase_preprocessing_beta.configsEqual(LEFT, RIGHT) compares the
%   values as shown in the interface (configToUi), so differences in type
%   (e.g. string vs char, 1 vs true) are ignored. Empty input gives false.

if isempty(left) || isempty(right), tf = false; return; end
left = phase_preprocessing_beta.configToUi(left);
right = phase_preprocessing_beta.configToUi(right);
tf = isequaln(orderfields(left), orderfields(right));
end
