function clock = startClock(projectDir,sensor,cfg,newDates)
%STARTCLOCK Clock of the run about to start, with the images it will process.
%   CLOCK = phase_preprocessing.startClock(PROJECTDIR, SENSOR, CFG,
%   NEWDATES) counts the dates in the data folder of the active track. In
%   update mode only NEWDATES are processed, plus the final average
%   intensity of the whole stack.
%
%   See also phase_preprocessing.RunClock.
root = phase_preprocessing.dataFolder(projectDir);
files = [dir(fullfile(root,'slaves','**','*.zip')); dir(fullfile(root,'slaves','**','*.h5'))];
dates = unique(string(regexp(strjoin([{files.name} {''}],' '),'(?<!\d)20\d{6}','match')));
done = phase_preprocessing.processedDates(root);
pairs = numel(done);
if cfg.first_step >= 4 && pairs > 0
    items = pairs;
elseif cfg.update_processed_data
    items = numel(newDates);
else
    items = numel(dates) - double(cfg.process_master);
end
home = char(java.lang.System.getProperty('user.home'));
lastStep = 6;
if ~(cfg.generate_coherence || cfg.generate_lia), lastStep = 5; end
clock = phase_preprocessing.RunClock(sensor,cfg.first_step,lastStep,items, ...
    fullfile(root,'logs','step_times.json'), ...
    fullfile(home,'.phase','preprocessing_times.json'));
if cfg.update_processed_data, clock.addFinalAverage(pairs+items); end
end
