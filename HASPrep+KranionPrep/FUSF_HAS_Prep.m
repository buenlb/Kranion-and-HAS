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
% @INPUTS (Optional, user will be prompted if no inputs are provided)
%   KRXfile: Name of Kranion export file to process
%   KRXpath: Location of Kranion Export
%
% @OUTPUTS
%   Q_rel: Q pressure pattern in Kranion coordinate space
%   pressar: Pressure in Kranion coordinate space
%   temps: Predicted tempature feild in Kranion coordinate space
%   sonResults: Array of structs (one for each sonication) with 3 fields:
%       maxP: Pressure at focus in MPa
%       simVsMriT: Simulated temperature at the 3rd MR dynamic (baseline
%        counts as the first so 2nd dynamic with temperature). You can
%        change which dynamic with the variable mrDynamic.
%       MRDynamic: The MR dynamic used to select the timepoint for the
%         temperature.
%
%
%   Taylor Webb, Zach Johnson, Dennis Parker, and Matt Eames
%   June 19th, 2025

function [Q_rel,pressar,temps,sonResults] = FUSF_HAS_Prep(KRXfile, KRXpath)

%% Load Kranion Scene
if ~exist('KRXfile','var')
    [KRXfile, KRXpath] = uigetfile('*.krx');
end
[loc, Vhas, NumSon, toKranion, RI, RS] = loadKranionScene(KRXfile, KRXpath);
fullfilepath=[KRXpath KRXfile(1:end-4)];

ctinxd = Vhas*RS+RI; % Rescale CT to HU

%% Create tissue segmentation and 'phantom' model for HAS.
% Settings for thresholds that determine tissue assignments, and the
% thermal and acoustic properties assigned to each tissue type are in this
% function. Note that this is not yet in its final position for simulation. 
% The function prepHAS_Model is called with the sonication-specific x-tilt 
% and geometric focus to align the model for each sonication. 
[Vhas,pHAS] = FUSF_Make_Modl(Vhas*RS+RI, fullfilepath);
pHAS.ctinxd = ctinxd; % Save the correctly scaled CT in the pHAS struct

%% ERFA Process: 
% Create ERFA Planes. If one doesn't exist for this specific export, create
% a new one based on the transducer properties within the export. If you
% know that each patient has the same transducer, this step can be modified
% to only run once for all patients.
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

%% Load properties of the model
% loadKranionScene writes mat files with information about sonications.
% Load the first of these files to get the location of the focus.
sn1 = load([fullfilepath filesep 'SonicationParameters1.mat']);
FocCTijk = sn1.FocCTijk;

%% Clean up the model 
% Attempt to ensure that no brain is outside the skull, remove CT holder,
% etc... Runs better if you filter the CT in Kranion before saving the
% export.
Vhas = cleanHASModel(Vhas,FocCTijk(3));

sonResults = struct('maxP',[],'simVsMriT',[],'MRDynamic',[]);
for i = 1:NumSon
    disp(['Simulating Sonication #',num2str(i)]);

    %% Load the properties of the current sonication
    cs = load([fullfilepath filesep ['SonicationParameters',num2str(i),'.mat']]);
    FocCTijk = cs.FocCTijk;
    
    phase = cs.Sonication.Phase;
    amplitude = cs.Sonication.Amplitude;
    duration = cs.Sonication.Duration;
    pHAS.SteeredFocus = [0, 0, 0]; % Use treatment phases
    pHAS.xtilt = cs.Sonication.XTilt;

    %% Setup phases for each element
    [pR] = matchPhaseToSections(ERFA.Seg, phase,amplitude);
    pR.wbr = 0; % Turn on/off wait bar
    pR.Foc_ijk = FocCTijk;

    %% Run the acoustic simulation
    [Q_rel,pressar,~,~,pHAS,~] = runInsightecHAS_func2(fullfilepath, pHAS, Vhas, pR, ERFA);

    %% The thermal simulation
    % A fully accurate thermal simulation requires detailed knowledge of
    % the power over time. This can be different from what was requested if
    % the sonication is terminated early or if the power is modulated due
    % to passive cavitation detection. These detailed power vectors must be
    % extracted from the treatment export-they are not in the Kranion
    % export.
    %
    % The code provides two options:
    %   Option 1: Load data extracted from a treatment export to provide a
    %     more precise simulation
    %   Option 2: Assume the transducer delivered the requested sonication
    powerOption = 1;
    if powerOption == 1
        fname = ['son',num2str(i),'_var.mat'];
        power = load(fname,'power_acou','timeDuration');
    else
        dt = 0.0793; % Matching the time resolution in treatment export
        t = 0:dt:duration;
        power = struct('power_acou',ones(size(t))*cs.Sonication.Power,'timeDuration',t);
    end
    power_acou = power.power_acou;
    timeDuration = power.timeDuration;
    
    idx = find(diff(timeDuration)<0);
    if ~isempty(idx)
        power_acou = power_acou(1:idx(1));
        timeDuration = timeDuration(1:idx(1));
    end

    % Limit the field of view of the thermal simulation for speed.
    [xdim,ydim,~] = size(Q_rel);
    xcent = round(xdim/2); 
    ycent = round(ydim/2);
    zcent = FocCTijk(3);

    %% Pennes
    [temps,timevec] = runPennes_func(Q_rel(xcent-10:xcent+10,ycent-10:ycent+10,:),power_acou,timeDuration,pHAS);
    
    %% Save outputs
    % Pressure at focus
    P = sum(pressar,4);
    P = P(xcent-10:xcent+10,ycent-10:ycent+10,zcent-30:zcent+30);
    focalP = max(P(:))*sqrt(max(power_acou))/1e6; % Focal pressure in MPa

    % Temperature for comparison to MRI
    mrDynamic = 3; % Desired MR time point for comparison. Dynamic 1 is the baseline.
    mrDt = 3.456; % Time for each MR dynamic at the U of Utah
    timeOfInterest = mrDynamic*mrDt-3*mrDt/2;
    [~,tIdx] = min(abs(timevec-timeOfInterest));

    mrComparisonT = temps(:,:,:,tIdx);
    sonResults(i) = struct('maxP',focalP,'simVsMriT',max(mrComparisonT(:)),'MRDynamic',mrDynamic);
end
end


