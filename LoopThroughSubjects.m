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

% I took out patient39

patientResults = cell(size(patients));
errIdx = 1;
errs = {};

% sonicationOfInterest = [11    15     7    12     7     9     9     9     5     7];

h = figure;
hImage = figure;
hMax = figure;

maxP = zeros(size(patients));
maxT = maxP;
%%
for ii = 4:7%length(patients)
    disp(['******** PATIENT ', num2str(ii) , ' ************'])
    try
        if exist('sonicationOfInterest','var')
            [~,~,~,result] = FUSF_HAS_Prep(patients{ii},pth,sonicationOfInterest(ii));
        else
            [~,~,~,result] = FUSF_HAS_Prep(patients{ii},pth);
        end
    catch err
        errs{errIdx} = err;
        errIdx = errIdx+1;
        keyboard
        continue
    end
    patientResults{ii} = result;
    result.maxP_prescaling

    % Plot
    % if ii == 9
    %     continue
    % end
    maxP(ii) = max([patientResults{ii}.maxP]);
    tmpMaxT = zeros(size([patientResults{ii}.maxP]));
    mrT = tmpMaxT;
    for jj = 1:length([patientResults{ii}.maxP])
        if isempty(max(patientResults{ii}(jj).maxT(:)))
            tmpMaxT(jj) = nan;
        else
            tmpMaxT(jj) = max(patientResults{ii}(jj).maxT(:));
        end
        mrT(jj) = patientResults{ii}(jj).simVsMriT;
    end    
    maxT(ii) = max(tmpMaxT);

    if ii == 1 && ~exist('sonicationOfInterest','var')
        tmpMaxT(4) = [];
    end
    % Plot simulated vs measured
    mrData = load([pth,patients{ii}(1:9),'/MRTIdata_ZachSegmented.mat']);
    if exist('sonicationOfInterest','var')
        if ii == 1
            mrData.all_deltaTemps = mrData.all_deltaTemps(sonicationOfInterest(ii)-1); % One of the sonications is missing in the MR so it ends up being 1 off for the first patient.
        else
            mrData.all_deltaTemps = mrData.all_deltaTemps(sonicationOfInterest(ii));
        end
    end
    if length(mrData.all_deltaTemps)~=length(tmpMaxT)
        disp([patients{ii}, ' has the wrong number of sonications'])
        continue
    end
    figure(h)
    if ii == 10
        sp = subplot(3,3,ii-1);
    else
        sp = subplot(3,3,ii);
    end
    % plot(tmpMaxT,mrData.all_deltaTemps,'o','LineWidth',2,'MarkerSize',8);
    % hold on
    % plot(0:40,0:40,'--');
    % axis([0,30,0,30]);
    % axis('image')
    % title([num2str(maxP(ii)/1e6,2), 'MPa'])
    % makeFigureBig(h);
    tmpMaxT(isempty(tmpMaxT))=nan;
    taylorPlotMRTI(tmpMaxT,mrData.all_deltaTemps,sp);

    if exist('sonicationOfInterest','var')
        figure(hImage)
        if ii == 10
            sp = subplot(3,3,ii-1);
        else
            sp = subplot(3,3,ii);
        end
        overlayImages2(squeeze(result.Vhas(:,:,result.foc(3))),squeeze(abs(result.pTot(:,:,result.foc(3)))),[],[],[],[],sp)

        figure(hMax)
        sp = subplot(3,3,ii);
        tmp = zeros(size(result.pTot));
        xcent = ceil(size(result.pTot,1)/2);
        ycent = ceil(size(result.pTot,2)/2);
        zcent = result.foc(3);
        tmp(xcent-10:xcent+10,ycent-10:ycent+10,zcent-15:zcent+15) = result.pTot(xcent-10:xcent+10,ycent-10:ycent+10,zcent-15:zcent+15);
        [~,idx] = max(tmp(:));
        [a,b,c] = ind2sub(size(result.pTot),idx);
        overlayImages2(squeeze(result.Vhas(:,:,c)),squeeze(abs(result.pTot(:,:,c))),[],[],[],[],sp)
        drawnow
        pause(0.5)
        drawnow
    end
end

%%
% 
% for ii = 1:length(patients)
%     if ii == 9
%         continue
%     end
%     maxP(ii) = max([patientResults{ii}.maxP]);
%     tmpMaxT = zeros(size([patientResults{ii}.maxP]));
%     for jj = 1:length([patientResults{ii}.maxP])
%         if isempty(max(patientResults{ii}(jj).maxT(:)))
%             tmpMaxT(jj) = nan;
%         else
%             tmpMaxT(jj) = max(patientResults{ii}(jj).maxT(:));
%         end
%     end    
%     maxT(ii) = max(tmpMaxT);
% 
%     if ii == 1
%         tmpMaxT(4) = [];
%     end
%     % Plot simulated vs measured
%     mrData = load([pth,patients{ii}(1:9),'/MRTIdata_ZachSegmented.mat']);
%     if length(mrData.all_deltaTemps)~=length(tmpMaxT)
%         disp([patients{ii}, ' has the wrong number of sonications'])
%         continue
%     end
%     if ii == 10
%         sp = subplot(3,3,ii-1);
%     else
%         sp = subplot(3,3,ii);
%     end
%     plot(tmpMaxT,mrData.all_deltaTemps,'o','LineWidth',2,'MarkerSize',8);
%     hold on
%     plot(0:40,0:40,'--');
%     axis([0,30,0,30]);
%     axis('image')
%     title([num2str(maxP(ii)/1e6,2), 'MPa'])
%     makeFigureBig(h);
% end