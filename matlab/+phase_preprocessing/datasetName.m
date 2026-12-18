function name = datasetName(product,track,first,last)
%DATASETNAME Use SNAP's pass attribute and the active track's identifier.
%   PRODUCT comes from the active stack's immediate coreg directory.
%   Keep an ASC_/DSC_ prefix so existing dataset discovery still works.
token = regexpi(fileread(product), ...
    '<MDATTR\s+[^>]*name="PASS"[^>]*>\s*(ASCENDING|DESCENDING)\s*<','tokens','once');
orbit = 'UNKNOWN';
if ~isempty(token)
    if strcmpi(token{1},'ASCENDING'), orbit = 'ASC'; else, orbit = 'DSC'; end
end
prefix = orbit;
if ~isempty(track)
    % Keep the pass first, even for identifiers such as S1-DSC.
    pieces = strsplit(track.id,'-');
    aliases = {orbit};
    if strcmp(orbit,'ASC'), aliases = {'ASC','ascending'}; end
    if strcmp(orbit,'DSC'), aliases = {'DSC','DES','DESC','descending'}; end
    pieces = pieces(~ismember(lower(string(pieces)),lower(string(aliases))));
    if ~isempty(pieces), prefix = [orbit '_' strjoin(pieces,'-')]; end
end
name = strjoin({prefix,first,last},'_');
end
