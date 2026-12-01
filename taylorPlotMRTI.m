function plotMRTI(x, y, ax)
% plotMRTI  Plot MRTI values against simulation values.
%
% Colors correspond to point indices on a fixed 1–15 discrete
% blue-to-yellow color scale.
if ~exist('ax','var')
    h = figure;
    ax = gca;
else
    axes(ax);
    h = gcf;
end
    x = x(:);
    y = y(:);

    if numel(x) ~= numel(y)
        error('x and y must contain the same number of values.');
    end

    if numel(x) > 15
        error('The number of points cannot exceed 15.');
    end

    colors = parula(15);

    axesHandle = ax;
    hold(axesHandle, 'on');

    for index = 1:numel(x)
        plot(axesHandle, x(index), y(index), 'o', ...
            'MarkerSize', 8, ...
            'LineWidth', 2, ...
            'MarkerEdgeColor', colors(index, :));
    end

    plot([0,40],[0,40],'k--')

    xlabel(axesHandle, 'Simulation');
    ylabel(axesHandle, 'MRTI');

    grid(axesHandle, 'on');
    box(axesHandle, 'on');

    % Create a discrete colorbar spanning indices 1–15
    colormap(axesHandle, colors);
    clim(axesHandle, [0.5, 15.5]);

    colorbarHandle = colorbar(axesHandle);
    colorbarHandle.Ticks = 1:15;
    colorbarHandle.TickLabels = string(1:15);
    colorbarHandle.Label.String = 'Index';

    hold(axesHandle, 'off');
    axis('image');

end