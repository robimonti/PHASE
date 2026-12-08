function root = projectRoot()
%PROJECTROOT PHASE installation folder (parent of this package).
%   ROOT = phase_model.projectRoot()

packageFolder = fileparts(mfilename('fullpath'));
root = fileparts(packageFolder);
end
