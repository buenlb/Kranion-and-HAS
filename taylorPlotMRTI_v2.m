% Plots one patient's simulated vs. MR-measured temperature rise in the style
% of measuredVsSimulatedTempatureRise.pdf. Drop-in replacement for
% taylorPlotMRTI(x, y, ax). Use taylorMRTIFigureFormat afterwards to add the
% shared colorbar and size the figure.
%
% @INPUTS
%   x:  Simulated temperature rise (degC), one value per sonication.
%   y:  MR-measured temperature rise (degC), same length as x.
%   ax: (optional) axes to plot into. A new figure is created if omitted.
%
% @OPTIONS (name-value)
%   Title:             Panel title, e.g. 'Patient 1'.
%   SDR:               Value printed as 'SDR = 0.57' in the top-left corner.
%   SonicationNumbers: Sonication number of each point (sets its color, 1-15).
%                      Default 1:numel(x).

function taylorPlotMRTI_v2(x, y, ax, opts)
    arguments
        x (:,1) double
        y (:,1) double
        ax = []
        opts.Title {mustBeText} = ''
        opts.SDR (1,1) double = NaN
        opts.SonicationNumbers (:,1) double = []
    end

    if numel(x) ~= numel(y)
        error('taylorPlotMRTI_v2:sizeMismatch', 'x and y must contain the same number of values.');
    end

    sonNums = opts.SonicationNumbers;
    if isempty(sonNums)
        sonNums = (1:numel(x))';
    end
    if numel(sonNums) ~= numel(x)
        error('taylorPlotMRTI_v2:sizeMismatch', 'SonicationNumbers must have one entry per point.');
    end
    if any(sonNums < 1 | sonNums > 15 | sonNums ~= round(sonNums))
        error('taylorPlotMRTI_v2:badSonicationNumber', 'Sonication numbers must be integers from 1 to 15.');
    end

    if isempty(ax)
        figure;
        ax = axes;
    end

    colors = parula(15);
    lims = [0 35];

    hold(ax, 'on');
    plot(ax, lims, lims, 'k-', 'LineWidth', 1);
    for k = 1:numel(x)
        plot(ax, x(k), y(k), 'o', ...
            'MarkerSize', 8, ...
            'LineWidth', 2, ...
            'MarkerEdgeColor', colors(sonNums(k), :));
    end
    hold(ax, 'off');

    axis(ax, 'image');
    xlim(ax, lims);
    ylim(ax, lims);
    ax.XTick = 0:10:40;
    ax.YTick = 0:10:40;
    grid(ax, 'on');
    ax.Box = 'off';
    ax.FontSize = 11;
    ax.TickLabelInterpreter = 'latex';

    xlabel(ax, {'Simulation', 'Temperature Rise ($^\circ$C)'}, 'Interpreter', 'latex');
    ylabel(ax, {'MR Thermometry', 'Temperature Rise ($^\circ$C)'}, 'Interpreter', 'latex');

    if ~isempty(char(opts.Title))
        title(ax, char(opts.Title), 'Interpreter', 'latex', 'FontSize', 17, 'FontWeight', 'normal');
    end
    if ~isnan(opts.SDR)
        text(ax, 1, 32.5, sprintf('SDR = %.2f', opts.SDR), 'Interpreter', 'latex', 'FontSize', 13);
    end
end
