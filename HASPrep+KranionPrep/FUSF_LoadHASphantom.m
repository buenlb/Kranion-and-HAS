%% Set's parameters used by HAS simulation. Some are legacy.
% @INPUTS: 
%   fullfilepath: path to the unzipped krx file created by FUSF_HAS_PREP
%   Vhas: Segmented model
%
%   @OUTPUTS:
%

function pHAS = FUSF_LoadHASphantom(fullfilepath,Vhas)
%% Tissue Properties
pHAS.TissueLabels = {'Water', 'Blank',  'Fat',    'Not Used',  'Brain',  'Cortical', 'Medullary'};
pHAS.rho =           [1000,     0,        911,      1109,        1046,     1908,       1178]; 
pHAS.c =             [1500,     0,        1440.2,   1624,        1546.3,   3514.9,     2117.5,]; 
pHAS.a =             [0,        0,        0.044,    0.21,        0.068,    0.5455,     2.136]/0.65;   
pHAS.a_abs =         [0,        0,        0.044,    0.21,        0.0395,   0.5455,     0.47]/0.65;

%% Thermal properties for Pennes
pHAS.k_mm = 0.55*10^-3; % Thermal conductivity W/mm/°C
pHAS.rho_mm = 1045*10^-9; % Density kg/mm3
pHAS.sp_h = 3400; % Specific heat   J/kg/°C
pHAS.W = 0; % Pennes perfusion parameter 9.3 x 10^-9 kg/mm3/s  *** Henrik 15 x 10^-9 kg/m3/s

%% Model geometry.
pHAS.Dx = 1.0;
pHAS.Dy = 1.0;
pHAS.Dz = 1.0;
pHAS.zfocus = 0;
pHAS.geom = [0, 0, 0];

% Model size values 
[xdnx,xdny,xdnz] = size(Vhas);
pHAS.modlName = [fullfilepath filesep 'Modl.mat'];
pHAS.xdnx = xdnx;
pHAS.xdny = xdny;
pHAS.xdnz = xdnz;

% 150 - back of transducer. 84 - top of modl in z direction  
dmm = 150 - ceil(xdnx); 

% Indices of tissue types
pHAS.indwater = 1;pHAS.indCSF = 2; pHAS.indfat = 3; pHAS.indskin = 4; pHAS.indbrain = 5; pHAS.indbone = 6; pHAS.inddiploe = 7; pHAS.indgray = 8; pHAS.indwhite = 9; pHAS.indtarget = 10;
pR.addDQA = 1;

%% Additional Parameters
pHAS.randvc = zeros(1,length(pHAS.a));
pHAS.hmm = 0;
pHAS.vmm = 0;
pHAS.zmm = 0;
pHAS.dmm = dmm;
if (pR.addDQA == 0)
    pHAS.CSF_vals = CSF_vals;
    pHAS.Brain_vals = Brain_vals;
end
pHAS.usePhaseCorrection = false;  % phases are defined by Kranion with this package
pHAS.usePhaseTimeRev = false;  % true/false
pHAS.useRayTracing = false;  % true/false
pHAS.numrefl = 1;
pHAS.offsetxmm = 0; % initial values of offset of xducer axis to model axis in mm.
pHAS.offsetymm = 0;
pHAS.c0 = 1500;
pHAS.rho0 = 1000;
pHAS.Qzstart = 151;
pHAS.Qzend = 450;
pHAS.Qdmm = pHAS.dmm + (pHAS.Qzstart - 1) * pHAS.Dz;
pHAS.relgeomfocus = [0, 0, 0];
pHAS.padsize = 100;
pHAS.checkPhaseFileValidity = 0;


end