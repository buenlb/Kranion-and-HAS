function cTable = generateTableExport(patientResults,patients)

pth = '/Users/twebb/Library/CloudStorage/Box-Box/Kranion/';

cTable = nan(length(patientResults)*5,15);

for ii = 1:length(patientResults)
    disp(['Patient', num2str(ii), ' of ', num2str(length(patients))])
    mrData = load([pth,patients{ii}(1:9),'/MRTIdata_ZachSegmented.mat']);

    p = [patientResults{ii}.maxP];
    tSim = [patientResults{ii}.simVsMriT];
    tMri = mrData.all_deltaTemps;
    
    duration = zeros(size(p));
    power = zeros(size(p));
    for jj = 1:length(p)
        try
        sParams = load([pth,patients{ii}(1:end-4),'/SonicationParameters',num2str(jj),'.mat']);
        catch
            keyboard
        end
        duration(jj) = sParams.Sonication.Duration;
        power(jj) = sParams.Sonication.Power;
    end

    if ii == 1 && ~exist('sonicationOfInterest','var')
        tSim(4) = [];
        p(4) = [];
        duration(4) = [];
        power(4) = [];
    end
    
    cTable((ii-1)*5+1,1:length(p)) = power;
    cTable((ii-1)*5+2,1:length(p)) = duration;
    cTable((ii-1)*5+3,1:length(p)) = p;
    cTable((ii-1)*5+4,1:length(p)) = tSim;
    cTable((ii-1)*5+5,1:length(p)) = tMri;
end