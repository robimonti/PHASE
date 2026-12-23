function frames = checkSelection(products)
%CHECKSELECTION Check that ASF products can form one Sentinel-1 stack.
%   FRAMES = phase_preprocessing.checkSelection(PRODUCTS) returns the frame
%   numbers of the selection, or an error that says what to change.
%   PRODUCTS has fields date, time (HH:MM:SS), pathNumber, frameNumber and
%   direction. The products must share path and direction, with either one
%   frame, or two consecutive frames on every date: PHASE joins them before
%   the split.
if isempty(products), error('PHASE:NoASFSelection','Select at least one ASF result.'); end
paths = unique([products.pathNumber]); frames = unique([products.frameNumber]);
directions = unique(string({products.direction}));
if numel(paths)>1 || numel(directions)>1 || numel(frames)>2
    error('PHASE:IncompatibleASFSelection', ...
        ['Selected products must share one path and direction, with one frame or two consecutive ones. ' ...
        'Paths: %s; frames: %s; directions: %s.'], ...
        mat2str(paths),mat2str(frames),strjoin(directions,', '));
end
[dates,~,group] = unique({products.date}); count = accumarray(group(:),1);
if isscalar(frames)
    repeated = dates(count>1);
    if ~isempty(repeated)
        error('PHASE:IncompatibleASFSelection', ...
            'Select one image per date: frame %d has more than one on %s.',frames,strjoin(repeated,', '));
    end
    return
end
complete = false(size(count));
for k = 1:numel(count)
    pair = products(group==k);
    if numel(pair)~=2 || pair(1).frameNumber==pair(2).frameNumber, continue; end
    % A slice lasts about 25 s, so the next one starts about 25 s later.
    seconds = cellfun(@(t) sum(sscanf(t,'%d:%d:%d').*[3600;60;1]),{pair.time});
    if abs(diff(seconds)) > 40
        error('PHASE:IncompatibleASFSelection', ...
            'Frames %d and %d are not consecutive: PHASE can only join two adjacent frames.',frames(1),frames(2));
    end
    complete(k) = true;
end
if ~all(complete)
    error('PHASE:IncompatibleASFSelection', ...
        'With two frames, select both on every date. Check frames %d and %d on: %s.', ...
        frames(1),frames(2),strjoin(dates(~complete),', '));
end
end
