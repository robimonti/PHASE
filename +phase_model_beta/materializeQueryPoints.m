function config=materializeQueryPoints(config,rootDir)
%MATERIALIZEQUERYPOINTS Write query points entered in the interface to file.
%   CONFIG = phase_model_beta.materializeQueryPoints(CONFIG, ROOTDIR) does
%   nothing unless time-series extraction is enabled with manual points.
%   Otherwise it writes the points to ROOTDIR/query_points_gui.txt (the
%   same tab-separated format as a user query-point file, previous version
%   kept as .bak) and sets CONFIG.filepath_EXTR to that file.
%
%   See also phase_model_beta.parseQueryPoints.
if ~config.flag_tsExtr || ~strcmp(config.queryPointSource,'manual'),return;end
points=phase_model_beta.parseQueryPoints(config.queryPoints);
destination=fullfile(rootDir,'query_points_gui.txt');
temporary=[tempname(rootDir) '.txt'];
cleanup=onCleanup(@() removeTemporary(temporary)); %#ok<NASGU>
writetable(points,temporary,'Delimiter','\t','Encoding','UTF-8');
if isfile(destination),copyfile(destination,[destination '.bak'],'f');end
[ok,message]=movefile(temporary,destination,'f');
if ~ok,error('PHASE_Model_beta:queryPointsSave','Cannot save GUI query points: %s',message);end
config.filepath_EXTR=destination;
end
function removeTemporary(file)
%REMOVETEMPORARY Delete the temporary file if it still exists.
if isfile(file),delete(file);end
end
