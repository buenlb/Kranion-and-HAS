% Based on CTtoHASmodl - from dcmCTtoXDbyA - reads in CT and MR volume images and uses the Insightec
% determined afine transformation to map CT to MR and to map CT and MR to
% the Insightec transducer coordinates
%
% @INPUTS
%   Vhas: CT from Kranion.
%   fullfilepath: Path to Kranion export file in use
% 
% @OUTPUTS
%   Modl: Segmented HAS model. 
%   pHAS: pHAS struct with threshold values.
% 
%   Zach Johnson and Matt Eames
%   June 19th, 2024 

function [Modl,pHAS] = FUSF_Make_Modl(Vhas,fullfilepath)
    %% Segment CT volume into bone, diploe, brain, fat, and water volumes
   
    % Assign tissue types to CT value ranges
    thrsh_bone = 1200; % Utah: 1000;
    thrsh_diploe = 200; % Utah: 200;
    thrsh_brain = -20; % Utah: -20;
    thrsh_fat = -200; % Utah: -200;
   
    % Threshold volume
    mskbone = Vhas >= thrsh_bone;
    mskdiploe = (thrsh_bone > Vhas) & (Vhas >= thrsh_diploe);
    mskbrain = (thrsh_diploe > Vhas) & (Vhas >= thrsh_brain);
    mskfat = (thrsh_brain > Vhas) & (Vhas >= thrsh_fat);
    mskwater = Vhas < thrsh_fat;       %for Insightec, air is replaced by water
    
    % Assign segment flag/ID
    ctbone = mskbone .* 6;
    ctdiploe = mskdiploe .* 7;
    ctbrain = mskbrain .*5;
    ctfat = mskfat .* 3;
    ctwater = mskwater .* 1;
    
    % Combine segments into unified Modl variable
    Modl = ctwater + ctfat + ctbrain + ctdiploe + ctbone;

    %% Refine the Modl - Remove partial volume voxels.
    new_Modl = Modl;


    %% Update Modl and save
    Modl = new_Modl;

    %% Create pHAS struct.
    % Sets tissue properties and other parameters used by HAS.
    pHAS = FUSF_LoadHASphantom(fullfilepath,Vhas);
    
    pHAS.thrsh_bone = thrsh_bone; % Utah: 1000;
    pHAS.thrsh_diploe = thrsh_diploe; % Utah: 200;
    pHAS.thrsh_brain = thrsh_brain; % Utah: -20;
    pHAS.thrsh_fat = thrsh_fat; % Utah: -200;

end

