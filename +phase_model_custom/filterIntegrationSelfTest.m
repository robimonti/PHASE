function result=filterIntegrationSelfTest(policy,restoreTrend)
%FILTERINTEGRATIONSELFTEST Run the four custom engines end to end.
%   RESULT = phase_model_custom.filterIntegrationSelfTest() runs
%   STmodel_DET1D_custom, STmodel_DET2D_custom, STmodel_STC1D_custom and
%   STmodel_STC2D_custom on a small synthetic dataset, including the native
%   geoSplinter outlier filter.
%   RESULT = phase_model_custom.filterIntegrationSelfTest(POLICY, RESTORE)
%   sets the temporal-trend policy ('quadratic' by default) and whether the
%   trend is restored in the outputs (true by default).
%
%   Checks finite outputs, query-point exports, the component breakdown,
%   covariance diagnostics for STC and that all four engines reject the
%   same outliers. Requires MATLAB and the geoSplinter executables.
if nargin<1,policy='quadratic';end
if nargin<2,restoreTrend=true;end
root=phase_model_beta.projectRoot(); old=pwd; cd(root);
pathCleanup=onCleanup(@() cd(old)); %#ok<NASGU>
addpath(fullfile(root,'MatlabFunctions'));
folder=tempname; mkdir(folder); cleanup=onCleanup(@() rmdir(folder,'s')); %#ok<NASGU>
input=fullfile(folder,'input'); output=fullfile(folder,'output');
jobs=fullfile(folder,'jobs'); synthesis=fullfile(folder,'synthesis');
mkdir(input); mkdir(output); mkdir(jobs); mkdir(synthesis);
% Synthetic dataset: four PS on a 40 m square, referenced to epoch 8.
xy=[500000 4980000;500040 4980000;500000 4980040;500040 4980040];
times=0:30:600; dates=datetime(2020,1,1)+days(times);
raw=repmat(0.03*(times-times(8)),4,1)+0.1*sin((1:4)'*(times+10)/40);
raw=raw-raw(:,8); ids=(1:4)';
center=struct('projected_distances',[0;40;0;40], ...
    'xy_centerline',xy(1:2,:),'s',[0;40]);
[xg,yg]=meshgrid([500000 500040],[4980000 4980040]);
aoi=xy([1,2,4,3,1],:);
c=phase_model_beta.defaultConfig(); c.deterministicModelMode='custom';
c.step_t_ST=30;c.temporalTrend=policy;c.customRestoreTrend=restoreTrend;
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
                    os,'auto',NaN,'auto','MDL',NaN,NaN,'auto',NaN,'32 T',xy,30,'cleanObs',true,1,10,[]};
            case 'DET2D'
                args={raw,ids,dates,times,xg,yg,folder,6,input,output,jobs,os, ...
                    'auto',NaN,'auto','MDL',NaN,NaN,NaN,'auto',NaN,'32 T',xy,aoi,30,'cleanObs',true,1,10,[]};
            case 'STC1D'
                args={raw,ids,dates,times,center,folder,6,input,output,jobs,os, ...
                    NaN,NaN,'32 T',xy,30,'cleanObs',true,1,'gaussian','gaussian',10,[]};
            case 'STC2D'
                args={raw,ids,dates,times,xg,yg,true,folder,6,input,output,jobs,os, ...
                    NaN,NaN,'32 T',xy,aoi,30,'cleanObs',1,'gaussian','gaussian',10,[]};
        end
        args{end}=xy(1,:);c.queryPointIds={'GNSS_TEST'};
        [~,outDates,~,ps,model,stds,query]=feval(['STmodel_' family{1} dimension{1} '_custom'],args{:},c,folder);
        assert(numel(outDates)==numel(dates) && size(ps,1)==4 && size(ps,2)==numel(dates));
        assert(all(isfinite(model(:))) && all(isfinite(stds(:))) && all(model(:,1)==0));
        assert(max(abs(query(1,:)-model(1,:)))<1e-8,'Point prediction differs from the same grid location.');
        queryFile=readtable(fullfile(resultFolder,'custom_query_timeseries.csv'),'TextType','string');
        assert(all(queryFile.ID=="GNSS_TEST")&&all(isfinite(queryFile.Std_mm)));
        assert(max(abs(queryFile.Total_mm-query(:)))<1e-8);
        assert(max(abs(queryFile.Total_mm-queryFile.CustomModel_mm-queryFile.RestoredTrend_mm-queryFile.Residual_mm))<1e-8);
        metadata=jsondecode(fileread(fullfile(resultFolder,'custom_model.json')));
        assert(logical(metadata.temporalTrend.restore)==restoreTrend);
        if ~restoreTrend,assert(all(queryFile.RestoredTrend_mm==0));end
        diagnostic=load(fullfile(resultFolder,'custom_model_results.mat'),'clean');
        assert(~isfile(fullfile(folder,'figures','custom_residual_mean.png')));
        assert(isfile(fullfile(resultFolder,'custom_residual_mean.json')));
        if strcmp(family{1},'STC')
            for direction={'time','space'}
                base=['custom_covariance_' direction{1}];
                assert(isfile(fullfile(folder,'figures',['STC_cov' dimension{1} '.png'])));
                assert(isfile(fullfile(folder,'figures',['STC_cov' dimension{1} '.fig'])));
                curves=readtable(fullfile(resultFolder,[base '.csv']));
                assert(all(curves.PairCount>0)&&all(isfinite(curves.FittedSignal_mm2)));
            end
        end
        if isempty(firstClean), firstClean=diagnostic.clean;
        else, assert(isequaln(firstClean,diagnostic.clean),'Outlier filtering differs across custom entries.'); end
    end
end
result=struct('ok',true,'message','All four custom entries passed the native outlier-filter integration test.');
disp(result.message);
end
