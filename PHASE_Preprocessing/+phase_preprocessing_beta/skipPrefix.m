function prefix = skipPrefix()
%SKIPPREFIX Prefix that comments out a line of a generated shell script.
%   PREFIX = phase_preprocessing_beta.skipPrefix() returns 'rem ' on
%   Windows and '# ' elsewhere. Used to skip the steps before the chosen
%   first step.

if ispc
    prefix = 'rem ';
else
    prefix = '# ';
end
end
