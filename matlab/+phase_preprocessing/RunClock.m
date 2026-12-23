classdef RunClock < handle
    %RUNCLOCK Remaining time of a preprocessing run, from measured durations.
    %   The six steps last very different times: one coregistration takes
    %   minutes, one StaMPS export seconds. The clock therefore measures the
    %   seconds per image (or pair) of each step and multiplies them by the
    %   images still to process. For a step not reached yet it uses, in order:
    %     1. earlier runs of the same project (logs/step_times.json);
    %     2. earlier runs on this computer (~/.phase/preprocessing_times.json);
    %     3. typical ratios between steps, once one step has been measured.
    %   The less direct the source, the wider the range that is returned.
    %   With no source at all the remaining time is unknown.
    %
    %   See also phase_preprocessing.runCommandLive.

    properties (SetAccess = private)
        FirstStep = 1              % First step of the run
        LastStep = 6               % Last step of the run
        Items = zeros(1,6)         % Images or pairs expected in each step
        Rate = NaN(1,6)            % Seconds per item measured in this run
        Current = 0                % Step being processed (0: before step 1)
    end
    properties (Access = private)
        Sensor = 'SEN'
        ProjectRate = NaN(1,6)
        ComputerRate = NaN(1,6)
        ProjectFile = ''
        ComputerFile = ''
        Samples = cell(1,6)
        StepStart = 0
        ItemStart = NaN
        Done = 0                   % Items completed in the current step
        Tail = 0                   % Images of the final average of a stack update
        Now                        % Function returning seconds
    end
    properties (Constant, Access = private)
        % Relative duration per image: split, coregistration, export,
        % average intensity, terrain correction (Sentinel-1 and COSMO).
        Typical = [NaN 1 5 0.35 0.07 0.35]
        Spread = struct('run',0.12,'project',0.30,'computer',0.55,'typical',0.70)
    end

    methods
        function clock = RunClock(sensor,firstStep,lastStep,items,projectFile,computerFile,timer)
            %RUNCLOCK Clock of a run of ITEMS images from FIRSTSTEP to LASTSTEP.
            clock.Sensor = char(string(sensor)); clock.FirstStep = max(1,double(firstStep));
            clock.LastStep = min(6,double(lastStep));
            clock.Items = [0 repmat(max(0,double(items)),1,5)];
            clock.ProjectFile = projectFile; clock.ComputerFile = computerFile;
            clock.ProjectRate = readRates(projectFile,clock.Sensor);
            clock.ComputerRate = readRates(computerFile,clock.Sensor);
            if nargin < 7, start = tic; timer = @() toc(start); end
            clock.Now = timer;
        end

        function addFinalAverage(clock,images)
            %ADDFINALAVERAGE A stack update ends with the average of all IMAGES.
            clock.Tail = images;
        end

        function beginCommand(clock,firstStep,lastStep)
            %BEGINCOMMAND A script running steps FIRSTSTEP to LASTSTEP starts.
            if firstStep == 5 && lastStep == 5, clock.Tail = 0; clock.LastStep = 5; end
        end

        function beginStep(clock,step,items)
            %BEGINSTEP Step STEP starts on ITEMS images (0: keep the forecast).
            clock.closeStep();
            clock.Current = step; clock.StepStart = clock.Now(); clock.ItemStart = NaN; clock.Done = 0;
            if nargin > 2 && items > 0
                later = step:6;
                clock.Items(later) = items;
            end
        end

        function beginItem(clock,index)
            %BEGINITEM Image INDEX of the current step starts.
            if clock.Current < 2, return; end
            clock.closeItem(); clock.ItemStart = clock.Now(); clock.Done = max(clock.Done,index-1);
            clock.Items(clock.Current) = max(clock.Items(clock.Current),index);
        end

        function finish(clock)
            %FINISH The pipeline is over: keep the last measures.
            clock.closeStep(); clock.Current = 7;
        end

        function limits = remaining(clock)
            %REMAINING [low high] seconds still needed, or [] when unknown.
            limits = [];
            steps = max([2 clock.FirstStep clock.Current]):clock.LastStep;
            steps = steps(clock.Items(steps) > 0);
            [rate,spread] = clock.forecast();
            if clock.Tail > 0, needed = [steps 5]; else, needed = steps; end
            if any(isnan(rate(needed))), return; end
            if clock.Current > 6 && clock.Tail == 0, limits = [0 60]; return; end
            if isempty(needed), return; end
            tail = clock.Tail*rate(5); if clock.Tail == 0, tail = 0; end
            low = 0; high = 0;
            if tail > 0
                low = tail/(1+spread(5)); high = tail*(1+spread(5));
            end
            for step = steps
                left = clock.Items(step);
                if step == clock.Current
                    left = left - clock.Done;
                    since = clock.ItemStart; if isnan(since), since = clock.StepStart; end
                    % An image that lasts longer than usual still needs a little.
                    span = 1; if step == 5, span = max(1,left); end
                    progress = (clock.Now()-since)/max(rate(step),eps);
                    left = left - min(progress,0.9*span);
                end
                seconds = max(0,left)*rate(step);
                low = low + seconds/(1+spread(step)); high = high + seconds*(1+spread(step));
            end
            limits = [low high+30];
        end
    end

    methods (Access = private)
        function [rate,spread] = forecast(clock)
            %FORECAST Seconds per item and relative uncertainty of each step.
            rate = clock.Rate; spread = NaN(1,6);
            count = cellfun(@numel,clock.Samples); known = ~isnan(rate);
            spread(known) = clock.Spread.run + 0.25./sqrt(max(1,count(known)));
            sources = {clock.ProjectRate,clock.Spread.project; ...
                clock.ComputerRate,clock.Spread.computer; clock.Typical,clock.Spread.typical};
            for k = 1:size(sources,1)
                reference = sources{k,1}; both = known & ~isnan(reference);
                scale = 1;
                if any(both), scale = median(clock.Rate(both)./reference(both));
                elseif k == 3, continue; end
                fill = isnan(rate) & ~isnan(reference);
                rate(fill) = scale*reference(fill); spread(fill) = sources{k,2};
            end
        end

        function closeItem(clock)
            %CLOSEITEM Record the duration of the image in progress.
            if isnan(clock.ItemStart) || clock.Current < 2 || clock.Current > 6, return; end
            k = clock.Current; clock.Samples{k}(end+1) = max(0.1,clock.Now()-clock.ItemStart);
            clock.Rate(k) = median(clock.Samples{k}); clock.ItemStart = NaN; clock.Done = clock.Done+1;
        end

        function closeStep(clock)
            %CLOSESTEP Record the current step and store its rate.
            k = clock.Current;
            if k < 2 || k > 6, return; end
            if k == 5 && clock.Items(k) > 0
                % The average intensity handles all the images in one operation.
                clock.Samples{k} = max(0.1,clock.Now()-clock.StepStart)/clock.Items(k);
                clock.Rate(k) = clock.Samples{k};
            else
                clock.closeItem();
            end
            writeRates(clock.ProjectFile,clock.Sensor,clock.Rate);
            writeRates(clock.ComputerFile,clock.Sensor,clock.Rate);
        end
    end
end

function rates = readRates(file,sensor)
%READRATES Seconds per item stored for SENSOR (NaN when unknown).
rates = NaN(1,6);
if isempty(file) || ~isfile(file), return; end
try
    data = jsondecode(fileread(file)); values = data.(sensor);
    if iscell(values), values = cellfun(@(v) emptyToNaN(v),values); end
    if numel(values) == 6, rates = reshape(double(values),1,6); end
    rates(rates <= 0) = NaN;
catch
    % Timing notes only help the forecast: a damaged file is ignored.
end
end

function writeRates(file,sensor,rates)
%WRITERATES Update the stored seconds per item of the measured steps.
if isempty(file), return; end
try
    data = struct(); if isfile(file), data = jsondecode(fileread(file)); end
    stored = readRates(file,sensor); measured = ~isnan(rates);
    stored(measured) = rates(measured); data.(sensor) = stored;
    if ~isfolder(fileparts(file)), mkdir(fileparts(file)); end
    phase_project.writeJson(file,data);
catch
end
end

function value = emptyToNaN(value)
if isempty(value), value = NaN; end
end
