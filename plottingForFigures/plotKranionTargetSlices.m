% Plots the axial CT slice at the target for a list of Kranion exports and
% returns the full rescaled (HU) CT volume of each patient.
%
% @OUTPUTS
%   ctScans: Nx1 cell array; ctScans{i} is the full CT volume (single, HU) in
%            HAS orientation (y,x,z) for krxFiles{i}.
%   focIJK:  Nx3 matrix; FocCTijk ([x y z] voxel indices) for each patient.
%
% @INPUTS
%   krxFiles: Kranion export name(s), e.g. {'Patient17','Patient22.krx'}.
%             Char, string, or cell array. The '.krx' extension is optional.
%   krxPath:  Folder containing the exports (e.g. '/path/to/Kranion/').
%
% @OPTIONS (name-value)
%   SonicationNumber: Which SonicationParameters<N>.mat supplies the target.
%                     Default 1.
%   Window:           [min max] HU display window. Default [-100 1500].
%
% Requires loadKranionScene.m (HASPrep+KranionPrep) on the MATLAB path.
% loadKranionScene unzips each .krx into <krxPath>/<name>/ and (re)writes
% SonicationParameters<N>.mat there, so each export is re-parsed on every call.

function [ctScans, focIJK] = plotKranionTargetSlices(krxFiles, krxPath, opts)
    arguments
        krxFiles {mustBeText}
        krxPath {mustBeText}
        opts.SonicationNumber (1,1) double {mustBePositive, mustBeInteger} = 1
        opts.Window (1,2) double = [-100 1500]
    end

    krxFiles = cellstr(krxFiles);
    for i = 1:numel(krxFiles)
        if ~endsWith(krxFiles{i}, '.krx', 'IgnoreCase', true)
            krxFiles{i} = [krxFiles{i} '.krx'];
        end
    end

    krxPath = char(krxPath);
    if ~endsWith(krxPath, filesep)
        krxPath = [krxPath filesep];
    end

    nPat = numel(krxFiles);
    ctScans = cell(nPat, 1);
    focIJK = nan(nPat, 3);

    % loadKranionScene changes the working directory; restore it on exit.
    startDir = pwd;
    restoreDir = onCleanup(@() cd(startDir));

    nRows = ceil(sqrt(nPat));
    nCols = ceil(nPat / nRows);
    figure;
    tl = tiledlayout(nRows, nCols, 'TileSpacing', 'compact', 'Padding', 'compact');

    for i = 1:nPat
        name = krxFiles{i}(1:end-4);

        [~, Vhas, ~, ~, RescaleIntercept, RescaleSlope] = loadKranionScene(krxFiles{i}, krxPath);
        ct = single(Vhas) * single(RescaleSlope) + single(RescaleIntercept);
        clear Vhas

        sonFile = fullfile(krxPath, name, sprintf('SonicationParameters%d.mat', opts.SonicationNumber));
        if ~isfile(sonFile)
            error('plotKranionTargetSlices:missingSonication', ...
                'No %s found for %s.', sonFile, name);
        end
        S = load(sonFile, 'FocCTijk');
        foc = S.FocCTijk(:)';

        if foc(3) < 1 || foc(3) > size(ct, 3)
            error('plotKranionTargetSlices:focusOutsideVolume', ...
                'Target slice %d for %s is outside the CT volume (%d slices).', ...
                foc(3), name, size(ct, 3));
        end

        ctScans{i} = ct;
        focIJK(i, :) = foc;

        nexttile;
        imagesc(ct(:, :, foc(3)), opts.Window);
        axis image; colormap(gray); hold on;
        % FocCTijk is [x y z]; x indexes columns and y indexes rows of the slice.
        plot(foc(1), foc(2), 'r+', 'MarkerSize', 12, 'LineWidth', 1.5);
        title(name, 'Interpreter', 'none');
        set(gca, 'XTick', [], 'YTick', []);
    end

    cb = colorbar;
    cb.Layout.Tile = 'east';
    cb.Label.String = 'HU';
    title(tl, sprintf('Axial CT at target (sonication %d)', opts.SonicationNumber));
end
