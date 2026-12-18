% plotReachComparison - Script to plot 2D projections of the initial set,
%    model-based reachable sets, and enabled data-driven reachable sets from
%    workspace variables (X0, X_model, X_data_methods, methods, plot_opts).
%
%------------- BEGIN CODE --------------

if ~exist('projectedDims', 'var') || isempty(projectedDims)
    projectedDims = {[1 2], [3 4], [4 5]};
end

num_methods   = length(methods);
numberofplots = size(X_model, 1);

for plotRun = 1:length(projectedDims)
    plotRun
    figure('Renderer', 'painters', 'Position', [10 10 700 900])

    % Plot initial set
    handleX0 = plot(X0, projectedDims{plotRun}, 'k-', 'LineWidth', 2);
    hold on;

    % Plot reachable sets from model
    for iSet = 2:numberofplots
        handleModel = plot(X_model{iSet}, projectedDims{plotRun}, 'k', 'Filled', true, ...
            'FaceColor', [.8 .8 .8], 'EdgeColor', 'k');
    end

    % Plot reachable sets for each enabled data-driven approach
    handleMethods = gobjects(1, num_methods);
    for j = 1:num_methods
        for iSet = 2:numberofplots
            if isa(X_data_methods{iSet, j}, 'conPolyZono')
                handleMethods(j) = plotCPZ2D_outer(X_data_methods{iSet, j}, projectedDims{plotRun}, plot_opts{j}{:});
            else
                handleMethods(j) = plot(X_data_methods{iSet, j}, projectedDims{plotRun}, plot_opts{j}{:});
            end
        end
    end

    xlabel(['x_{', num2str(projectedDims{plotRun}(1)), '}']);
    ylabel(['x_{', num2str(projectedDims{plotRun}(2)), '}']);

    warOrig = warning; warning('off', 'all');
    legendHandles = [handleX0, handleModel, handleMethods];
    legendLabels  = [{'Initial set $\mathcal{X}_0$', 'Set from model'}, methods];
    lgd = legend(legendHandles, legendLabels, 'Interpreter', 'latex', 'Location', 'best');
    warning(warOrig);

    ax = gca;
    ax.FontSize = 20;
    lgd.FontSize = 12;
    outerpos = ax.OuterPosition;
    ti = ax.TightInset;
    left = outerpos(1) + ti(1);
    bottom = outerpos(2) + ti(2);
    ax_width = outerpos(3) - ti(1) - ti(3) - 0.01;
    ax_height = outerpos(4) - ti(2) - ti(4);
    ax.Position = [left bottom ax_width ax_height];
    break;
end

%------------- END OF CODE --------------
