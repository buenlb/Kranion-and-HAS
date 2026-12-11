clear all; close all; clc;

pth = '/Users/twebb/Library/CloudStorage/Box-Box/Kranion/';
patients = {'Patient17.krx',...
            'Patient22.krx',...
            'Patient24.krx',...
            'Patient27.krx',...
            'Patient28.krx',...
            'Patient30.krx',...
            'Patient31.krx',...
            'Patient37.krx',...
            'Patient41.krx'};

sdr = {0.57,0.39,0.38,0.68,0.37,0.49,0.49,0.48,0.47};

% I took out patient39

patientResults = cell(size(patients));
errIdx = 1;
errs = {};

% sonicationOfInterest = [11    15     7    12     7     9     9     9     5     7];

h = figure;
%%
for ii = 4:length(patients)
    disp(['******** PATIENT ', num2str(ii) , ' ************'])
    
    if exist('sonicationOfInterest','var')
        [~,~,~,result] = FUSF_HAS_Prep(patients{ii},pth,sonicationOfInterest(ii));
    else
        [~,~,~,result] = FUSF_HAS_Prep(patients{ii},pth);
    end
    
    patientResults{ii} = result;
    result.maxP_prescaling

    %% Load MR for the same subject
    mrti = load([pth,patients{ii}(1:9),'/MRTIdata.mat']);
    tMR = nan(1,length(result));
    for jj = 1:length(result)
        curT = mrti.tempsAll{jj}(123:133,123:133,result(1).MRDynamic);
        tMR(jj) = max(curT(:))-37;
    end

    simT = nan(1,length(patientResults{ii}));
    for jj = 1:length(patientResults{ii})
        simT(jj) = patientResults{ii}(jj).simVsMriT;
    end    
    sp = subplot(3,3,ii);
    taylorPlotMRTI_v2(simT,tMR,sp, 'Title', sprintf('Patient %d', ii), 'SDR', sdr{ii});
    ax = gca;
    drawnow;
end