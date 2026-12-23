function [status, output] = runCommandLive(engine, command, phase, ...
        rangeStart, rangeEnd, firstStep, lastStep)
%RUNCOMMANDLIVE Run a generated step script and stream its output.
%   [STATUS, OUTPUT] = phase_preprocessing.runCommandLive(ENGINE,
%   COMMAND, PHASE, RANGESTART, RANGEEND, FIRSTSTEP, LASTSTEP) runs the
%   script file COMMAND (cmd.exe on Windows, bash elsewhere) without a
%   terminal. Each output line is sent to ENGINE.updateOutput. Progress is
%   reported between RANGESTART and RANGEEND percent: '### STEP n ###'
%   lines (FIRSTSTEP..LASTSTEP) and '[k] ...' item lines printed by the
%   snap2stamps scripts move it forward. The process is kept in
%   ENGINE.ActiveProcess so it can be force-stopped.
%
%   A stop request raises PHASE:ProcessingStopped; a non-zero exit code
%   raises PHASE:ExternalCommandFailed with the last output lines.

arguments
    engine
    command (1,:) char
    phase (1,:) char
    rangeStart (1,1) double = 0
    rangeEnd (1,1) double = 100
    firstStep (1,1) double = 1
    lastStep (1,1) double = 6
end

command = stripTrailingBackgroundOperator(command);
if ispc
    processArguments = {'cmd.exe','/d','/q','/s','/c', ...
        ['call "' command '"']};
else
    processArguments = {'/bin/bash',command};
end

builder = java.lang.ProcessBuilder(javaStrings(processArguments));
builder.redirectErrorStream(true);
environment = builder.environment();
environment.put(java.lang.String('PYTHONUNBUFFERED'),java.lang.String('1'));
environment.put(java.lang.String('PYTHONIOENCODING'),java.lang.String('utf-8'));

notifyProgress(engine,rangeStart,phase,false);
engine.updateOutput(['Running ' phase '…']);
started = tic;
lastNotice = tic;
outputLines = {};

try
    process = builder.start();
    engine.ActiveProcess = process;
    reader = java.io.BufferedReader(java.io.InputStreamReader( ...
        process.getInputStream(),java.lang.String('UTF-8')));
catch ME
    error('PHASE:LiveProcessStartFailed', ...
        'Could not start %s: %s',phase,ME.message);
end
processCleanup = onCleanup(@() clearActiveProcess(engine)); %#ok<NASGU>
readerCleanup = onCleanup(@() closeReader(reader)); %#ok<NASGU>

clock = [];
if isprop(engine,'Clock') && lastStep > 1, clock = engine.Clock; end
if ~isempty(clock), clock.beginCommand(firstStep,lastStep); end
currentProgress = rangeStart;
currentPhase = phase;
currentStep = [];
totalItems = 0;
while process.isAlive() || reader.ready()
    [lines,reader] = drainReadyLines(reader);
    for k = 1:numel(lines)
        line = lines{k};
        outputLines{end+1,1} = line; %#ok<AGROW>
        if ~isempty(strtrim(line))
            engine.updateOutput(line);
        end
        step = parseStep(line,firstStep,lastStep);
        if ~isempty(step)
            currentStep = step;
            totalItems = stageItemTotal(engine,step);
            if ~isempty(clock), clock.beginStep(step,stepLoad(engine,step,totalItems)); end
            stepCount = max(1,lastStep-firstStep+1);
            fraction = max(0,min(1,(step-firstStep)/stepCount));
            currentProgress = max(currentProgress, ...
                rangeStart + fraction*(rangeEnd-rangeStart));
            if lastStep == 1
                currentPhase = phase;
            else
                currentPhase = stageLabel(step,engine.constellation);
            end
            notifyProgress(engine,currentProgress,currentPhase,false);
        elseif ~isempty(currentStep) && lastStep > 1
            [itemIndex,itemName] = parseItem(line);
            if ~isempty(itemIndex)
                if ~isempty(clock), clock.beginItem(itemIndex); end
                totalItems = max(totalItems,itemIndex);
                stepCount = max(1,lastStep-firstStep+1);
                fraction = (currentStep-firstStep + ...
                    min(itemIndex/max(1,totalItems),0.99))/stepCount;
                currentProgress = max(currentProgress, ...
                    rangeStart + fraction*(rangeEnd-rangeStart));
                currentPhase = sprintf('%s · %s %d of %d', ...
                    stageLabel(currentStep,engine.constellation), ...
                    unitLabel(currentStep),itemIndex,totalItems);
                if ~isempty(itemName), currentPhase = [currentPhase ' · ' itemName]; end
                notifyProgress(engine,currentProgress,currentPhase,false);
            end
        end
    end

    if toc(lastNotice) >= 0.5
        notifyProgress(engine,currentProgress,currentPhase,false);
        lastNotice = tic;
    end
    drawnow limitrate
    pause(0.05);
end

% Drain the final bytes after process termination.
[lines,reader] = drainReadyLines(reader);
for k = 1:numel(lines)
    line = lines{k};
    outputLines{end+1,1} = line; %#ok<AGROW>
    if ~isempty(strtrim(line)), engine.updateOutput(line); end
end

status = double(process.waitFor());
output = strjoin(outputLines,newline);
elapsed = toc(started);
if engine.StopFlag
    notifyProgress(engine,currentProgress,[phase ' force-stopped'],false);
    error('PHASE:ProcessingStopped', ...
        '%s was force-stopped after %s.',phase,durationText(elapsed));
end
if status ~= 0
    notifyProgress(engine,currentProgress,[phase ' failed'],false);
    error('PHASE:ExternalCommandFailed', ...
        '%s failed with exit code %d after %s.%s%s', ...
        phase,status,durationText(elapsed),newline,lastUsefulOutput(outputLines));
end

if ~isempty(clock), clock.finish(); end
notifyProgress(engine,rangeEnd,[phase ' completed'],false);
engine.updateOutput(sprintf('%s completed in %s.',phase,durationText(elapsed)));
end

function array = javaStrings(values)
%JAVASTRINGS Convert a cell array of char to a java.lang.String[] array.
array = javaArray('java.lang.String',numel(values));
for k = 1:numel(values)
    array(k) = java.lang.String(values{k});
end
end

function command = stripTrailingBackgroundOperator(command)
%STRIPTRAILINGBACKGROUNDOPERATOR Remove a trailing '&' from COMMAND.
command = strtrim(command);
if endsWith(command,'&')
    command = strtrim(command(1:end-1));
end
end

function [lines,reader] = drainReadyLines(reader)
%DRAINREADYLINES Read the lines available without blocking.
lines = {};
while reader.ready()
    value = reader.readLine();
    if isempty(value), break; end
    lines{end+1,1} = char(value); %#ok<AGROW>
end
end

function step = parseStep(line,firstStep,lastStep)
%PARSESTEP Step number of a '### STEP n ###' line, or [].
step = [];
token = regexp(line, ...
    '#{3,}\s*STEP\s+([1-6])(?:\s*\([^)]*\))?\s*#{3,}', ...
    'tokens','once','ignorecase');
if isempty(token), return; end
candidate = str2double(token{1});
if isfinite(candidate) && candidate >= firstStep && candidate <= lastStep
    step = candidate;
end
end

function [index,name] = parseItem(line)
%PARSEITEM Item number and date of a '[k] Processing ...' line, or [].
index = []; name = '';
token = regexp(strtrim(line), ...
    '^\[(\d+)\]\s+(?:Folder|Processing Master|Processing slave file|Processing interferogram file|Exporting pair)\s*:?', ...
    'tokens','once','ignorecase');
if isempty(token), return; end
index = str2double(token{1});
dates = regexp(line,'(?<!\d)\d{8}(?!\d)','match');
if ~isempty(dates), name = dates{end}; end
end

function label = stageLabel(step,constellation)
%STAGELABEL Display name of a preprocessing step.
if strcmp(char(string(constellation)),'CSK')
    labels = {'Prepare acquisitions','Subset slave images', ...
        'Coregistration and interferograms','Export StaMPS inputs', ...
        'Average intensity','Terrain correction'};
else
    labels = {'Prepare acquisitions','Split slave images', ...
        'Coregistration and interferograms','Export StaMPS inputs', ...
        'Average intensity','Terrain correction'};
end
label = labels{step};
end

function label = unitLabel(step)
%UNITLABEL Name of the items processed by a step (slave, pair, ...).
if step == 4, label = 'pair';
elseif step == 6, label = 'interferogram';
else, label = 'slave'; end
end

function total = stageItemTotal(engine,step)
%STAGEITEMTOTAL Expected number of items of a step, from the data folders.
total = 0;
root = phase_preprocessing.dataFolder(engine.ProjectRoot);
switch step
    case 2
        folder = fullfile(root,'slaves');
        items = dir(folder);
        total = nnz([items.isdir] & ~ismember({items.name},{'.','..'}));
    case 3
        if strcmp(char(string(engine.constellation)),'CSK')
            items = dir(fullfile(root,'subset','*.dim'));
            total = numel(items);
        else
            items = dir(fullfile(root,'split'));
            total = nnz([items.isdir] & ~ismember({items.name},{'.','..'}));
        end
    case 4
        total = numel(dir(fullfile(root,'coreg','*.dim')));
    case 6
        total = numel(dir(fullfile(root,'ifg','*.dim')));
end
end

function load = stepLoad(engine,step,total)
%STEPLOAD Images that set the duration of a step (steps 1 and 5 print no count).
load = total;
if step == 5
    load = numel(dir(fullfile(phase_preprocessing.dataFolder(engine.ProjectRoot),'coreg','*.dim')));
end
end

function notifyProgress(engine,percentage,phase,indeterminate)
%NOTIFYPROGRESS Send progress to the engine callback, ignoring its errors.
if isempty(engine.ExternalProgressCallback), return; end
try
    engine.ExternalProgressCallback(struct( ...
        'percentage',max(0,min(100,double(percentage))), ...
        'phase',char(string(phase)), ...
        'indeterminate',logical(indeterminate)));
catch callbackError
    warning('PHASE:PreprocessingProgressCallback', ...
        'Could not forward processing progress: %s',callbackError.message);
end
end

function text = durationText(seconds)
%DURATIONTEXT Duration as '1h 02m 03s', '2m 03s' or '3s'.
seconds = max(0,round(seconds));
hours = floor(seconds/3600);
minutes = floor(mod(seconds,3600)/60);
remaining = mod(seconds,60);
if hours > 0
    text = sprintf('%dh %02dm %02ds',hours,minutes,remaining);
elseif minutes > 0
    text = sprintf('%dm %02ds',minutes,remaining);
else
    text = sprintf('%ds',remaining);
end
end

function text = lastUsefulOutput(lines)
%LASTUSEFULOUTPUT Last non-empty output lines (at most 8), for error messages.
useful = lines(~cellfun(@(line) isempty(strtrim(line)),lines));
if isempty(useful)
    text = 'No diagnostic output was produced.';
else
    useful = useful(max(1,end-7):end);
    text = strjoin(useful,newline);
end
end

function closeReader(reader)
%CLOSEREADER Close the output reader, ignoring errors.
try, reader.close(); catch, end
end

function clearActiveProcess(engine)
%CLEARACTIVEPROCESS Forget the process once the step is over.
try, engine.ActiveProcess = []; catch, end
end
