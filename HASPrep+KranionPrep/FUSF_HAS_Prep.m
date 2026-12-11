% FUSF_HAS_Prep
%
% A first-run function for a new user/site. This is currently designed
% for use with Insightec hardware / treatment exports, and does the
% following:
% - *Calls loadKranionScene() to load parsed Kranion export into memory
% - *Segments Insightec transducer into 7 sections for use with HAS
% - *Computes the Rayleigh-Sommerfeld integral for each segment
% - *Saves the "ERFA" planes and associated tilt angles required by HAS
%
% - *Generates the Modl file based on the CT volume
% - *Executes 7-segment HAS simulation
% - *Saves pressure and tempature field into Kranion-readable format
%
%
% @OUTPUTS
%   Q_rel: Q pressure pattern in Kranion coordinate space
%   pressar: Pressure in Kranion coordinate space
%   temps: Predicted tempature feild in Kranion coordinate space
%
%
%   Taylor Webb, Zach Johnson, Dennis Parker, and Matt Eames
%   June 19th, 2025

function [Q_rel,pressar,temps,sonResults] = FUSF_HAS_Prep(KRXfile, KRXpath, sonNo)
%% Load Kranion Scene
if ~exist('KRXfile','var')
    [KRXfile, KRXpath] = uigetfile('*.krx');
end
[loc, Vhas, NumSon, toKranion, RI, RS] = loadKranionScene(KRXfile, KRXpath);

fullfilepath=[KRXpath KRXfile(1:end-4)];
%ctinxd = Vhas;
ctinxd = Vhas*RS+RI;

%% Create tissue segmentation and 'phantom' model for HAS
[Vhas] = FUSF_Make_Modl(Vhas*RS+RI, fullfilepath);

%% ERFA Process, skip if saved already
if isfile([fullfilepath filesep 'ERFA8.mat'])
    disp('ERFA8.mat file found, skipping computations...')
    ERFA = load([fullfilepath filesep 'ERFA8.mat']);
    disp('ERFA8.mat file finished loading');
else
    Params = setInsightecERFA_Params();
    [Seg, TH_rotation, PHI_rotation] = segmentTransducerElements_taylor(loc);
    FUSF_ERFAMaker(Params,Seg,TH_rotation,PHI_rotation,loc,fullfilepath);
    ERFA = load(Params.sName);
end

[pHAS] = FUSF_LoadHASphantom(fullfilepath,Vhas);
pHAS.ctinxd = ctinxd;
load([fullfilepath filesep 'SonicationParameters1.mat']);
Vhas = cleanHASModel(Vhas,FocCTijk(3));
%Vhas = cleanHASModel(Vhas,115);
fname = [fullfilepath filesep 'Modl.mat'];
%save(fname,'Vhas');
maxTempsSimulation = {};
if exist('sonNo', 'var')
    firstSon = sonNo;
    NumSon = sonNo;
else
    firstSon = 1;
end
for i = firstSon:NumSon
    disp(['Simulating Sonication #',num2str(i)]);
    try
        load([fullfilepath filesep ['SonicationParameters',num2str(i),'.mat']]);
    catch
        disp(['no data for sonication', num2str(i)]);
        continue;
    end
    phase = Sonication.Phase;
    amplitude = Sonication.Amplitude;
    %%
    duration = Sonication.Duration;
    pHAS.SteeredFocus = [0, 0, 0];
    pHAS.xtilt = Sonication.XTilt;

    %% Create Phantom, run HAS, and compute tempature
    [pR] = matchPhaseToSections(ERFA.Seg, phase,amplitude);
    pR.wbr = 0; % Turn on/off wait bar
    pR.Foc_ijk = FocCTijk;
    Modlinxd = prepHAS_Model(Vhas,0,0,pR.Foc_ijk,pHAS.xtilt,pHAS);
    % loopThrougVolume(Modlinxd,3,[1,7])
    
    %% acoustic properties set here for ease of access
    labels =     {'Water', 'Blank',  'Fat',    'Not Used',  'Brain',  'Cortical', 'Medullary'};
    pHAS.rho =   [1000,     0,        911,      1109,        1046,     1908,       1178]; 
    pHAS.c =     [1500,     0,        1440.2,   1624,        1546.3,   3514.9,     2117.5,]; 
    pHAS.a =     [0,        0,        0.044,    0.21,        0.068,    0.5455,     2.136]/0.65;   
    pHAS.a_abs = [0,        0,        0.044,    0.21,        0.0395,   0.5455,     0.47]/0.65;

    % pHAS.rho =   [1000,     0,        911,      1109,    1046,     1908,       1178]; 
    % pHAS.c =     [1500,     0,        1440.2,   1624,    1546.3,   3514.9,     2117.5,]; 
    % pHAS.a =     [0,        0,        0.044,    0.21,    0.068,    0.5455,     2];   
    % pHAS.a_abs = [0,        0,        0.044,    0.21,    0.012,    0.5455,     0.47];

    %[Vhas, pHAS] = addCtModel([6,7],Vhas,ctinxd,pHAS);

    [Q_rel,pressar,phmat,AmpPhar,pHAS,pR] = runInsightecHAS_func2(fullfilepath, pHAS, Vhas, pR, ERFA);

    fname = ['son',num2str(i),'_var.mat'];
    try
        load(fname,'power_acou','timeDuration');
    catch
        keyboard
    end

    % timeDuration = linspace(0,Sonication.Duration,length(timeDuration));
    % power_acou = ones(size(power_acou))*Sonication.Power;

    [xdim,ydim,zdim] = size(Q_rel);
    xcent = round(xdim/2); 
    ycent = round(ydim/2);
    zcent = FocCTijk(3);
    P = sum(pressar,4);
    pTot = P;
    P = P(xcent-10:xcent+10,ycent-10:ycent+10,zcent-30:zcent+30);

    disp(['Pressure: ', num2str(sqrt(max(power_acou))*max(abs(P(:)))/1e6,2), ' MPa'])

    if sqrt(max(power_acou))*max(abs(P(:)))/1e6 > 5
        disp('')
    end

    % Note running pennes requires power_acou and timeDuration vectors to
    % be loaded from treatment export.
    disp('  ---------')
    disp(['           Time From Kranion:', num2str(Sonication.Duration)])
    disp(['           Time From Export:', num2str(max(timeDuration(power_acou>0)))])
    disp('  ---------')
    
    idx = find(diff(timeDuration)<0);
    if ~isempty(idx)
        power_acou = power_acou(1:idx(1));
        timeDuration = timeDuration(1:idx(1));
    end
    [temps,timevec] = runPennes_func(Q_rel(xcent-10:xcent+10,ycent-10:ycent+10,:),power_acou,timeDuration,pHAS);
    disp(['Temperature Rise: ', num2str(max(temps(:)),2), ' C'])

    save(['TaylorSonicationDataSep7',num2str(i),'.mat'], 'temps', 'timevec');
    maxTempsSimulation{i} = max(temps(:));
    drawnow

    mrDynamic = 3; % Dynamic 1 is the baseline.
    mrDt = 3.456;
    timeOfInterest = mrDynamic*mrDt-3*mrDt/2;
    [tDiff,tIdx] = min(abs(timevec-timeOfInterest));

    mrComparisonT = temps(:,:,:,tIdx);
    if isempty(max(mrComparisonT(:)))
        mrComparisonT = nan;
    end
    if tDiff>0.1
        mrComparisonT = nan;
    end
    if sum(timevec<0)
        mrComparisonT = nan;
    end
    if ~exist('sonNo','var')
        sonResults(i) = struct('maxP_prescaling',max(abs(P(:))),'maxP',max(abs(P(:))*sqrt(max(power_acou))),'maxT',temps,'simVsMriT',max(mrComparisonT(:)),'MRDynamic',mrDynamic);
    else
        sonResults = struct('maxP_prescaling',max(abs(P(:))),'maxP',max(abs(P(:))*sqrt(max(power_acou))),'maxT',temps,'pTot',pTot,'Vhas',Modlinxd,'foc',FocCTijk,'ct',ctinxd,'simVsMriT',max(mrComparisonT(:)));
    end

    figure4
    save(['SonicationData_TDW_PaperFinal',num2str(i),'.mat'],'temps', 'timevec');

%    plotFocusPanels(ctinxd, Vhas, pressar, power_acou, FocCTijk, pHAS);

    %% Run Pennes, convert to Kranion coordinate space, save outputs
    % pout = sum(pressar,4);
    % cd(fullfilepath)
    % load("CT_Volume.mat",'unTransform');
    % load("CT_Volume.mat",'Size');
    % pressureInKranion = SaveToKranion(pout,pR.Foc_ijk,pHAS.xtilt,unTransform,Size(3),KRXfile,toKranion, 'pressure');
    % Q_relInKranion = SaveToKranion(Q_rel,pR.Foc_ijk,pHAS.xtilt,unTransform,Size(3),KRXfile,toKranion, 'Q_rel');
    % [maxTempValue, index] = max(temps(:));
    % [~,~,~,t] = ind2sub(size(temps), index);
    % tempInKranion = SaveToKranion(temps(:,:,:,t),pR.Foc_ijk,pHAS.xtilt,unTransform,Size(3),KRXfile,toKranion, 'temp');
    %save(['SonicationData',num2str(i),'.mat'],'temps', 'timevec');
end
save('TaylorMaxTempsSonicationSep7','maxTempsSimulation','pHAS')
end


