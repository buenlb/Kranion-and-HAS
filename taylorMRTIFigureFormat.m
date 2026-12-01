% Finishes a multi-panel figure made with taylorPlotMRTI_v2: sizes the figure
% to the paper-figure proportions (27 cm wide, height/width = 1.2), adds one
% shared discrete colorbar labeled 'Sonication Number', and optionally saves a
% vector PDF cropped tightly to the content (no extra margins).
%
% Layout assumes a 3x3 subplot grid in MATLAB's default subplot positions.
%
% @INPUTS
%   fig: (optional) figure handle. Default gcf.
%
% @OPTIONS (name-value)
%   SaveAs: File name (without extension) for a vector PDF export.

function taylorMRTIFigureFormat(fig, opts)
    arguments
        fig = gcf
        opts.SaveAs {mustBeText} = ''
    end

    picturewidth = 27;
    hw_ratio = 1.2;
    set(fig, 'Units', 'centimeters', 'Position', [3 3 picturewidth hw_ratio*picturewidth]);
    pos = get(fig, 'Position');
    set(fig, 'PaperPositionMode', 'auto', 'PaperUnits', 'centimeters', 'PaperSize', [pos(3) pos(4)]);

    % Invisible full-figure axes that only carries the colormap for the shared colorbar.
    cax = axes(fig, 'Position', [0 0 1 1], 'Visible', 'off', 'HitTest', 'off', 'PickableParts', 'none');
    colormap(cax, parula(15));
    clim(cax, [0.5 15.5]);
    cb = colorbar(cax, 'Position', [0.922 0.107 0.019 0.803]);
    cb.Ticks = 1:15;
    cb.TickLabels = string(1:15);
    cb.Label.String = 'Sonication Number';
    cb.Label.FontSize = 14;
    uistack(cax, 'bottom');

    saveAs = char(opts.SaveAs);
    if ~isempty(saveAs)
        if ~endsWith(saveAs, '.pdf', 'IgnoreCase', true)
            saveAs = [saveAs '.pdf'];
        end
        exportgraphics(fig, saveAs, 'ContentType', 'vector', 'Padding', 'tight');
    end
end
