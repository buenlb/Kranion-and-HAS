% Plots three axial panels at the focus for a simulated sonication:
%   1. Raw CT.
%   2. Segmented HAS model (water is black).
%   3. Estimated pressure field (MPa) overlaid on the CT.
%
% Intended to be called from FUSF_HAS_Prep after runInsightecHAS_func2 and
% after power_acou has been loaded, e.g.
%   plotFocusPanels(ctinxd, Vhas, pressar, power_acou, FocCTijk, pHAS);
%
% All three panels are shown in the frame the HAS pressure lives in: the
% volume tilted by -pHAS.xtilt about the focus and recentered on it, exactly as
% runInsightecHAS_func2 builds Modl_Q (including its 20-voxel padding), so the
% overlay lines up with the model.
%
% @INPUTS
%   ctinxd:    CT in HU on the Vhas grid (Vhas*RS+RI in FUSF_HAS_Prep).
%   Vhas:      Segmented model on the same grid (as passed to runInsightecHAS_func2).
%   pressar:   4-D pressure from runInsightecHAS_func2 (before power scaling).
%   power_acou: Acoustic power vector for the sonication; pressure is scaled by
%              sqrt(max(power_acou)) and shown in MPa.
%   FocCTijk:  [x y z] focus indices in the CT/Vhas grid.
%   pHAS:      HAS parameter struct (uses xtilt, and Dx/Dy if present).
%
% @OPTIONS (name-value)
%   Crop:          'auto' (default) fits the view to everything that isn't water in
%                  the model slice plus a 5 mm margin; 'none' shows the full slice;
%                  a number shows that half-width (mm) around the focus.
%   CTWindow:      [min max] HU display window. Default [-100 1500].
%   PressureFloor: Pressure below this fraction of the maximum (within the
%                  displayed tissue) is left transparent in panel 3. Default 0.1.
%   PressureLabels: Tissue labels in which pressure is displayed in panel 3.
%                  Default 5 (brain). Use 1:7 to show pressure everywhere.
%   Visible:       'on' (default) or 'off'.
%   SaveDir:       Folder in which to save each panel as its own vector PDF
%                  (<SaveName>_CT.pdf, _model.pdf, _pressure.pdf). Default '' (no saving).
%   SaveName:      File name prefix for the saved panels. Default 'focusPanel'.
%
% @OUTPUTS
%   fig: Figure handle.
%   out: Struct with ct, model (volumes in the HAS frame), pressureMPa (3-D),
%        slice (the axial slice index shown), and savedFiles (paths written).

function [fig, out] = plotFocusPanels(ctinxd, Vhas, pressar, power_acou, FocCTijk, pHAS, opts)
    arguments
        ctinxd
        Vhas
        pressar
        power_acou
        FocCTijk (1,3) double
        pHAS (1,1) struct
        opts.Crop = 'auto'
        opts.CTWindow (1,2) double = [-100 1500]
        opts.PressureFloor (1,1) double = 0.1
        opts.PressureLabels (1,:) double = 5
        opts.Visible {mustBeMember(opts.Visible, {'on','off'})} = 'on'
        opts.SaveDir {mustBeText} = ''
        opts.SaveName {mustBeText} = 'focusPanel'
    end

    if ~isequal(size(ctinxd), size(Vhas)) || ~isequal(size(pressar, 1:3), size(Vhas))
        error('plotFocusPanels:sizeMismatch', ...
            'ctinxd, Vhas and pressar must share the same grid (got %s, %s, %s).', ...
            mat2str(size(ctinxd)), mat2str(size(Vhas)), mat2str(size(pressar, 1:3)));
    end

    padVal = 20;
    xtilt = -pHAS.xtilt;
    foc = FocCTijk + padVal;
    sliceIdx = FocCTijk(3);
    tissueNames = {'Water', 'Blank', 'Fat', 'Skin', 'Brain', 'Cortical', 'Medullary'};

    % Segmented model in the pressure frame (same call as Modl_Q in runInsightecHAS_func2).
    model = prepHAS_Model(padarray(Vhas, [padVal padVal padVal], 1), 0, 0, foc, xtilt, pHAS);
    model = model(padVal+1:end-padVal, padVal+1:end-padVal, padVal+1:end-padVal);

    % CT in the same frame, linearly interpolated (prepHAS_Model's per-label
    % rotation is only meant for integer tissue volumes).
    ctPad = padarray(single(ctinxd), [padVal padVal padVal], min(ctinxd(:)));
    ctPad = rotRecenterLinear(ctPad, foc, xtilt, min(ctinxd(:)));
    ctPad = rotRecenterLinear(ctPad, [ceil(size(ctPad,1)/2), ceil(size(ctPad,2)/2), foc(3)], 0, min(ctinxd(:)));
    ctPad = ctPad(end:-1:1, end:-1:1, :);
    ct = ctPad(padVal+1:end-padVal, padVal+1:end-padVal, padVal+1:end-padVal);

    pressureMPa = abs(sum(pressar, 4)) * sqrt(max(power_acou(:))) / 1e6;

    % Slices, rotated 180 degrees to match the orientation used in kranionPaperFigures.
    ctSlice = rot90(ct(:, :, sliceIdx), 2);
    modelSlice = rot90(model(:, :, sliceIdx), 2);
    pSlice = rot90(pressureMPa(:, :, sliceIdx), 2);

    [ny, nx] = size(ctSlice);
    dx = getfieldOr(pHAS, 'Dx', 1);
    dy = getfieldOr(pHAS, 'Dy', 1);
    xCoords = ((1:nx) - (nx/2 + 0.5)) * dx;
    yCoords = ((1:ny) - (ny/2 + 0.5)) * dy;
    xFull = [min(xCoords) - dx/2, max(xCoords) + dx/2];
    yFull = [min(yCoords) - dy/2, max(yCoords) + dy/2];
    if isnumeric(opts.Crop)
        xlims = [-1 1] * min(opts.Crop, max(abs(xFull)));
        ylims = [-1 1] * min(opts.Crop, max(abs(yFull)));
    elseif strcmpi(opts.Crop, 'none')
        xlims = xFull;
        ylims = yFull;
    else
        marginMM = 5;
        nonWater = modelSlice ~= 1;
        cols = find(any(nonWater, 1));
        rows = find(any(nonWater, 2));
        if isempty(cols)
            xlims = xFull;
            ylims = yFull;
        else
            xlims = [max(xFull(1), xCoords(cols(1)) - marginMM), min(xFull(2), xCoords(cols(end)) + marginMM)];
            ylims = [max(yFull(1), yCoords(rows(1)) - marginMM), min(yFull(2), yCoords(rows(end)) + marginMM)];
        end
    end

    tissueColors = [0.00 0.00 0.00;   % Water
                    0.50 0.50 0.50;   % Blank
                    1.00 0.85 0.20;   % Fat
                    0.95 0.55 0.50;   % Skin
                    0.40 0.70 0.90;   % Brain
                    0.95 0.95 0.90;   % Cortical
                    0.90 0.50 0.10];  % Medullary
    showMask = ismember(modelSlice, opts.PressureLabels);
    pMax = max(pSlice(showMask));
    if isempty(pMax)
        pMax = 0;
    end

    panels = {@drawCT, @drawModel, @drawPressure};
    panelNames = {'CT', 'model', 'pressure'};

    fig = figure('Visible', opts.Visible, 'Units', 'normalized', 'Position', [0.05 0.2 0.9 0.5]);
    tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    for k = 1:3
        panels{k}(nexttile(tl));
    end

    % Optionally save each panel as its own vector PDF.
    savedFiles = {};
    if ~isempty(char(opts.SaveDir))
        saveDir = char(opts.SaveDir);
        if ~isfolder(saveDir)
            error('plotFocusPanels:badSaveDir', 'SaveDir does not exist: %s', saveDir);
        end
        for k = 1:3
            fPanel = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [3 3 10 8]);
            panels{k}(axes(fPanel));
            savedFiles{k} = fullfile(saveDir, sprintf('%s_%s.pdf', char(opts.SaveName), panelNames{k})); %#ok<AGROW>
            exportgraphics(fPanel, savedFiles{k}, 'ContentType', 'vector', 'Padding', 'tight');
            close(fPanel);
        end
    end

    out = struct('ct', ct, 'model', model, 'pressureMPa', pressureMPa, 'slice', sliceIdx, ...
                 'savedFiles', {savedFiles});

    % Panel 1: raw CT.
    function drawCT(ax)
        imagesc(ax, xCoords, yCoords, ctSlice, opts.CTWindow);
        colormap(ax, gray);
        cb = colorbar(ax);
        cb.Label.String = 'HU';
        formatPanel(ax, 'CT', xlims, ylims);
        addScaleBar(ax, 10, '1 cm');
    end

    % Panel 2: segmented model, water black.
    function drawModel(ax)
        imagesc(ax, xCoords, yCoords, modelSlice, [0.5 7.5]);
        colormap(ax, tissueColors);
        present = unique(modelSlice(:))';
        present = present(present >= 1 & present <= 7);
        cb = colorbar(ax);
        cb.Ticks = present;
        cb.TickLabels = tissueNames(present);
        formatPanel(ax, 'Segmented model', xlims, ylims);
    end

    % Panel 3: pressure over the CT.
    function drawPressure(ax)
        ctRgb = repmat(mat2gray(ctSlice, opts.CTWindow), [1 1 3]);
        image(ax, xCoords, yCoords, ctRgb);
        hold(ax, 'on');
        hP = imagesc(ax, xCoords, yCoords, pSlice, [0 max(pMax, eps)]);
        hP.AlphaData = 0.7 * (showMask & pSlice > opts.PressureFloor * pMax);
        colormap(ax, parula);
        cb = colorbar(ax);
        cb.Label.String = 'Pressure (MPa)';
        formatPanel(ax, 'Estimated pressure on CT', xlims, ylims);
    end
end

function formatPanel(ax, panelTitle, xlims, ylims)
    axis(ax, 'image');
    xlim(ax, xlims);
    ylim(ax, ylims);
    set(ax, 'YDir', 'reverse');
    xlabel(ax, 'R/L (mm)');
    ylabel(ax, 'P/A (mm)');
    title(ax, panelTitle);
end

% White horizontal scale bar of lengthMM (axes units are mm) in the bottom-right
% corner of the current axes limits, labeled above the bar.
function addScaleBar(ax, lengthMM, labelText)
    xl = xlim(ax);
    yl = ylim(ax);
    xEnd = xl(2) - 0.04 * diff(xl);
    yBar = yl(2) - 0.05 * diff(yl);   % YDir is reverse, so larger y is lower on screen
    line(ax, [xEnd - lengthMM, xEnd], [yBar yBar], 'Color', 'w', 'LineWidth', 3);
    text(ax, xEnd - lengthMM/2, yBar - 0.015 * diff(yl), labelText, ...
        'Color', 'w', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
        'FontSize', 10, 'FontWeight', 'bold');
end

function v = getfieldOr(s, name, default)
    if isfield(s, name)
        v = s.(name);
    else
        v = default;
    end
end

% Same geometry as rotvolpivrecenterOrig (tilt about x at the pivot, then recenter
% the pivot in x,y) but with linear interpolation of a continuous volume.
function newVol = rotRecenterLinear(vol, pivind, thetaDeg, fillValue)
    Rdefault = imref3d(size(vol));
    xRotation = [1 0 0 0;
                 0 cosd(thetaDeg) sind(thetaDeg) 0;
                 0 -sind(thetaDeg) cosd(thetaDeg) 0;
                 0 0 0 1];
    toOrigin = [1 0 0 0; 0 1 0 0; 0 0 1 0; -pivind(1) -pivind(2) -pivind(3) 1];
    sz = size(vol);
    centerPt = [round(sz(2)/2), round(sz(1)/2)];
    backToCenter = [1 0 0 0; 0 1 0 0; 0 0 1 0; centerPt(1) centerPt(2) pivind(3) 1];
    tform = affine3d(toOrigin * xRotation * backToCenter);
    newVol = imwarp(vol, Rdefault, tform, 'linear', 'OutputView', Rdefault, 'FillValues', double(fillValue));
end
