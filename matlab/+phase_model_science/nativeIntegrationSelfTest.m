function result=nativeIntegrationSelfTest(trendMode,detrendMethod)
%NATIVEINTEGRATIONSELFTEST Run the four automatic engines with residual controls.
%   RESULT = phase_model_science.nativeIntegrationSelfTest() runs
%   STmodel_DET1D, STmodel_DET2D, STmodel_STC1D and STmodel_STC2D on a small
%   synthetic dataset (4 PS, 21 epochs) in a temporary folder.
%   RESULT = phase_model_science.nativeIntegrationSelfTest(TRENDMODE,
%   DETRENDMETHOD) selects the temporal-trend control ('quadratic' by
%   default; 'auto' adds a local curvature hidden in the AOI mean) and the
%   detrending method ('cleanObs' by default).
%
%   Each engine must return finite values, write residual diagnostics, and
%   give zero displacement and uncertainty at the first output epoch.
%   Requires MATLAB and the geoSplinter executables for this platform.
if nargin<1,trendMode='quadratic';end
if nargin<2,detrendMethod='cleanObs';end
root=phase_model.projectRoot(); old=pwd; cd(root);
pathCleanup=onCleanup(@() cd(old)); %#ok<NASGU>
addpath(fullfile(root,'matlab','science'));
folder=tempname; mkdir(folder); cleanup=onCleanup(@() rmdir(folder,'s')); %#ok<NASGU>
input=fullfile(folder,'input'); output=fullfile(folder,'output');
jobs=fullfile(folder,'jobs'); synthesis=fullfile(folder,'synthesis');
mkdir(input); mkdir(output); mkdir(jobs); mkdir(synthesis);
% Synthetic dataset: four PS on a 40 m square, referenced to epoch 8.
xy=[500000 4980000;500040 4980000;500000 4980040;500040 4980040];
times=0:30:600; dates=datetime(2020,1,1)+days(times);
raw=repmat(0.03*(times-times(8)),4,1)+0.1*sin((1:4)'*(times+10)/40);
if strcmp(trendMode,'auto')
    % Spatially varying curvature cancels in the AOI mean.
    raw=raw+.0001*[-1;1;-1;1]*(times-times(8)).^2;
end
raw=raw-raw(:,8); ids=(1:4)';
center=struct('projected_distances',[0;40;0;40], ...
    'xy_centerline',xy(1:2,:),'s',[0;40]);
[xg,yg]=meshgrid([500000 500040],[4980000 4980040]);
aoi=xy([1,2,4,3,1],:);
c=phase_model.defaultConfig(); c.deterministicModelMode='custom';
c.step_t_ST=30;c.temporalTrend='quadratic';
resultFolder=fullfile(folder,'files','customModel');
os=detectOS(); firstClean=[];
% Positional arguments of each engine, in their original order.
for dimension={'1D','2D'}
    c.projDim=dimension{1};
    for family={'DET','STC'}
        c.procType=['spatial' family{1}];
        switch [family{1} dimension{1}]
            case 'DET1D'
                args={raw,ids,dates,times,center,folder,6,input,output,jobs,synthesis, ...
                    os,'auto',NaN,'auto','MDL',NaN,NaN,'auto',NaN,'32 T',xy,30,detrendMethod,true,1,10,[]};
            case 'DET2D'
                args={raw,ids,dates,times,xg,yg,folder,6,input,output,jobs,os, ...
                    'auto',NaN,'auto','MDL',NaN,NaN,NaN,'auto',NaN,'32 T',xy,aoi,30,detrendMethod,true,1,10,[]};
            case 'STC1D'
                args={raw,ids,dates,times,center,folder,6,input,output,jobs,os, ...
                    NaN,NaN,'32 T',xy,30,detrendMethod,true,1,'gaussian','gaussian',10,[]};
            case 'STC2D'
                args={raw,ids,dates,times,xg,yg,true,folder,6,input,output,jobs,os, ...
                    NaN,NaN,'32 T',xy,aoi,30,detrendMethod,1,'gaussian','gaussian',10,[]};
        end
        args{end}=xy(1,:);
        figFolder=fullfile(folder,'figures');if ~isfolder(figFolder),mkdir(figFolder);end
        for k=1:numel(args),if ischar(args{k})&&strcmp(args{k},folder),args{k}=figFolder;end;end
        opts=phase_model_science.options(struct('temporalTrend',trendMode,'createAnimatedGif',false));
        [~,outDates,~,ps,model,stds,query,state]=feval(['STmodel_' family{1} dimension{1}],args{:},opts);
        assert(numel(outDates)==numel(dates) && size(ps,1)==4);
        assert(all(isfinite(model(:)))&&all(isfinite(stds(:)))&&all(isfinite(query(:))));
        % Exercise the exported factors against each actual engine's marginals.
        phase_uncertainty.checkMarginals(state,stds);
        assert(isfolder(fullfile(folder,'files','residualDiagnostics')));
        assert(all(abs(stds(:,1))<1e-9),'Uncertainty must be zero at the first output epoch.');
        assert(all(abs(model(:,1))<1e-9),'Displacement must be zero at the first output epoch.');
        fprintf('Automatic %s %s (%s) with %s residual controls passed.\n',family{1},dimension{1},detrendMethod,trendMode);
    end
end
result=struct('ok',true,'message','All four automatic entries completed with residual temporal controls.');
disp(result.message);
end
