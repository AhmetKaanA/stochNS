classdef ResultFigures
%RESULTFIGURES Paper-style figures generated from one solver result.
%   Public plotting methods:
%     plotTimeSteps(params, options)
%       Input: time-step metadata and display options.
%       Output: figure containing individual and accumulated time steps.
%
%     plotSolutionMoments(fem, params, dof, sol, options)
%       Input: FEM/result structures and the selected time step.
%       Output: struct containing three-panel mean and variance figures.
%
%     plotPointPdf(fem, params, dof, sol, options)
%       Input: solution data, configured QoI index, and params.sXi samples.
%       Output: one PDF comparison figure for the selected point and time.
%
%     plotOuterResiduals(sol, options)
%       Input: SGFEM residual histories and display options.
%       Output: outer-GMRES residual curves for every Picard iteration.
%
%     plotInnerIterationHeatmap(sol, options)
%       Input: SGFEM residual histories and display options.
%       Output: heatmap figure and residual-derived inner-iteration counts.
%
%     plotRanks(sol, options)
%       Input: SGFEM TT-rank histories and display options.
%       Output: two-panel last-GMRES and last-Picard rank figure.

methods (Static)
    function figureHandle = plotTimeSteps(params, options)
        options = ResultFigures.applyDefaults(options);
        fieldName = options.timeStepField;
        timeSteps = params.(fieldName)(:);

        figureHandle = ResultFigures.newFigure(options, [80 80 900 420]);
        axesHandle = axes(figureHandle);
        stepIndex = (1:numel(timeSteps))';

        yyaxis(axesHandle, 'left');
        plot(axesHandle, stepIndex, timeSteps, '-o', ...
            'LineWidth', 1.8, 'MarkerSize', 5, ...
            'DisplayName', 'Time Steps');
        ylabel(axesHandle, 'Time Step Size');

        yyaxis(axesHandle, 'right');
        plot(axesHandle, stepIndex, cumsum(timeSteps), '-s', ...
            'LineWidth', 1.8, 'MarkerSize', 5, ...
            'MarkerFaceColor', [0.8500 0.3250 0.0980], ...
            'DisplayName', 'Cumulative Time');
        ylabel(axesHandle, 'Cumulative Time');

        xlabel(axesHandle, 'Step Index');
        title(axesHandle, 'Time Steps');
        xlim(axesHandle, [1 numel(timeSteps)]);
        legend(axesHandle, 'Location', 'northwest');
        ResultFigures.styleAxes(axesHandle, options);
    end

    function figures = plotSolutionMoments(fem, params, dof, sol, options)
        options = ResultFigures.applyDefaults(options);
        coefficients = sol.(options.solutionField);
        timeStep = options.timeStep;
        if isempty(timeStep)
            timeStep = dof.nt;
        end
        times = cumsum(params.time_steps(:));

        [meanVector, varianceVector] = ...
            ResultFigures.coefficientMoments(coefficients, fem);
        meanFields = ResultFigures.reconstructFields( ...
            meanVector, fem, dof, timeStep, true);
        varianceFields = ResultFigures.reconstructFields( ...
            varianceVector, fem, dof, timeStep, false);

        figures.mean = ResultFigures.plotFieldSet( ...
            meanFields, 'Mean', times(timeStep), options);
        figures.variance = ResultFigures.plotFieldSet( ...
            varianceFields, 'Variance of', times(timeStep), options);
    end

    function figureHandle = plotPointPdf(fem, params, dof, sol, options)
        options = ResultFigures.applyDefaults(options);
        qoiIndex = options.pdfQoiIndex;
        solutionRow = params.QoI_dofs(qoiIndex);
        [fieldName, point, timeStep] = ...
            ResultFigures.qoiDescription(solutionRow, fem, dof);
        times = cumsum(params.time_steps(:));
        samples = ResultFigures.pdfSamples(sol, params, fem, solutionRow, qoiIndex);

        figureHandle = ResultFigures.newFigure(options, [100 100 760 500]);
        axesHandle = axes(figureHandle);
        hold(axesHandle, 'on');

        methodNames = {'MC', 'SC', 'SGFEM'};
        colors = {[0 0.4470 0.7410], [0.8500 0.3250 0.0980], [0 0.5 0]};
        markers = {'*', 'o', '+'};
        plotted = gobjects(numel(methodNames),1);
        labels = cell(numel(methodNames),1);
        plottedCount = 0;
        for method = 1:numel(methodNames)
            name = methodNames{method};
            if ~isfield(samples, name)
                continue
            end
            values = samples.(name);

            [density, support] = ksdensity(values);
            % The original figure marked every tenth KDE sample, beginning
            % at sample five.  Keep that construction while retaining one
            % graphics object per method for a clean legend.
            markerIndices = 5:10:numel(support);
            if isempty(markerIndices)
                markerIndices = 1:numel(support);
            end
            plottedCount = plottedCount + 1;
            plotted(plottedCount) = plot(axesHandle, support, density, ...
                'Color', colors{method}, 'LineWidth', 1.2, ...
                'Marker', markers{method}, 'MarkerIndices', markerIndices, ...
                'MarkerSize', 10);
            labels{plottedCount} = name;
        end

        plotted = plotted(1:plottedCount);
        labels = labels(1:plottedCount);

        xlabel(axesHandle, fieldName);
        ylabel(axesHandle, 'Probability Density');
        title(axesHandle, sprintf('PDF of %s at (%.4g, %.4g), t = %.4g', ...
            fieldName, point(1), point(2), times(timeStep)));
        legend(axesHandle, plotted, labels, 'Location', 'best');
        ResultFigures.styleAxes(axesHandle, options);
        hold(axesHandle, 'off');
    end

    function figureHandle = plotOuterResiduals(sol, options)
        options = ResultFigures.applyDefaults(options);
        residualCells = ResultFigures.picardCells(sol, 'rel_residuals_SGtt');

        figureHandle = ResultFigures.newFigure(options, [100 100 760 500]);
        axesHandle = axes(figureHandle);
        hold(axesHandle, 'on');
        markers = {'o','s','d','^','v','>','<','p','h'};
        lineStyles = {'-','--','-.',':'};

        maximumIteration = 0;
        for picard = 1:numel(residualCells)
            matrix = residualCells{picard};
            history = matrix(:,1);
            history = history(history > 0);
            if isempty(history)
                continue
            end
            iterations = (0:numel(history))';
            plotHistory = [1; history];
            maximumIteration = max(maximumIteration, iterations(end));
            semilogy(axesHandle, iterations, plotHistory, ...
                'LineStyle', lineStyles{mod(picard-1,numel(lineStyles))+1}, ...
                'Marker', markers{mod(picard-1,numel(markers))+1}, ...
                'LineWidth', 1.7, 'MarkerSize', 6, ...
                'DisplayName', sprintf('Picard %d', picard));
        end

        xlabel(axesHandle, 'GMRES Iteration');
        ylabel(axesHandle, 'Relative Residual');
        title(axesHandle, 'Residuals of GMRES Iterations');
        set(axesHandle, 'YScale', 'log');
        xlim(axesHandle, [0 max(1, maximumIteration)]);
        xticks(axesHandle, 0:max(1,ceil(maximumIteration/6)):maximumIteration);
        legend(axesHandle, 'Location', 'best');
        ResultFigures.styleAxes(axesHandle, options);
        grid(axesHandle, 'minor');
        hold(axesHandle, 'off');
    end

    function [figureHandle, iterationCounts] = ...
            plotInnerIterationHeatmap(sol, options)
        options = ResultFigures.applyDefaults(options);
        residualCells = ResultFigures.picardCells(sol, 'rel_residuals_SGtt');
        outerCounts = zeros(numel(residualCells),1);
        countRows = cell(numel(residualCells),1);

        for picard = 1:numel(residualCells)
            matrix = residualCells{picard};
            activeRows = matrix(:,1) > 0;
            innerResiduals = matrix(activeRows,2:end);
            countRows{picard} = sum(innerResiduals > 0, 2)';
            outerCounts(picard) = numel(countRows{picard});
        end

        maximumOuter = max(outerCounts);
        iterationCounts = NaN(numel(residualCells), maximumOuter);
        for picard = 1:numel(residualCells)
            iterationCounts(picard,1:outerCounts(picard)) = countRows{picard};
        end

        figureHandle = ResultFigures.newFigure(options, [100 100 850 430]);
        axesHandle = axes(figureHandle);
        axesHandle.Color = [0.75 0.75 0.75];
        imageHandle = imagesc(axesHandle, iterationCounts);
        imageHandle.AlphaData = ~isnan(iterationCounts);
        colormap(axesHandle, parula(256));
        set(axesHandle, 'YDir', 'reverse');
        xticks(axesHandle, 1:maximumOuter);
        yticks(axesHandle, 1:numel(residualCells));
        xlabel(axesHandle, 'Outer GMRES Iteration');
        ylabel(axesHandle, 'Picard Iteration');
        title(axesHandle, 'Inner GMRES Iterations');

        if isempty(options.innerColorLimits)
            values = iterationCounts(~isnan(iterationCounts));
            lowerLimit = min(values);
            upperLimit = max(values);
            if lowerLimit == upperLimit
                % Keep a constant-valued heatmap visible without implying
                % an artificial zero-to-40 range.
                padding = max(0.5, 0.05*max(1,abs(lowerLimit)));
                clim(axesHandle, [lowerLimit-padding upperLimit+padding]);
            else
                clim(axesHandle, [lowerLimit upperLimit]);
            end
        else
            clim(axesHandle, options.innerColorLimits);
        end
        colorbarHandle = colorbar(axesHandle);
        colorbarHandle.Label.String = 'Inner GMRES Iterations';

        hold(axesHandle, 'on');
        for boundary = 0.5:1:maximumOuter + 0.5
            xline(axesHandle, boundary, '-', 'Color', [0.25 0.25 0.25], ...
                'LineWidth', 0.4, 'HandleVisibility', 'off');
        end
        for boundary = 0.5:1:numel(residualCells) + 0.5
            yline(axesHandle, boundary, '-', 'Color', [0.25 0.25 0.25], ...
                'LineWidth', 0.4, 'HandleVisibility', 'off');
        end
        hold(axesHandle, 'off');
        ResultFigures.styleAxes(axesHandle, options);
    end

    function figureHandle = plotRanks(sol, options)
        options = ResultFigures.applyDefaults(options);
        rankCells = ResultFigures.picardCells(sol, 'rel_ranks_SGtt');
        numberOfPicards = numel(rankCells);
        lastRanks = zeros(numberOfPicards,4);
        for picard = 1:numberOfPicards
            ranks = rankCells{picard};
            ranks = ranks(any(ranks ~= 0,2),1:4);
            rankCells{picard} = ranks(:,1:4);
            lastRanks(picard,:) = ranks(end,1:4);
        end
        lastPicardRanks = rankCells{end};

        figureHandle = ResultFigures.newFigure(options, [60 100 1250 480]);
        layout = tiledlayout(figureHandle, 1, 2, ...
            'TileSpacing', 'compact', 'Padding', 'compact');
        names = {'Velocity Rank 1','Velocity Rank 2', ...
            'Pressure Rank 1','Pressure Rank 2'};
        markers = {'o','s','^','d'};

        leftAxes = nexttile(layout);
        ResultFigures.plotRankSeries(leftAxes, (1:numberOfPicards)', ...
            lastRanks, names, markers);
        xlabel(leftAxes, 'Picard Iteration');
        ylabel(leftAxes, 'Rank');
        title(leftAxes, 'Ranks at the Last GMRES Iteration');
        xticks(leftAxes, 1:numberOfPicards);

        rightAxes = nexttile(layout);
        ResultFigures.plotRankSeries(rightAxes, ...
            (1:size(lastPicardRanks,1))', lastPicardRanks, names, markers);
        xlabel(rightAxes, 'GMRES Iteration');
        ylabel(rightAxes, 'Rank');
        title(rightAxes, 'Ranks at the Last Picard Iteration');
        xticks(rightAxes, 1:size(lastPicardRanks,1));

        maximumRank = max([lastRanks(:);lastPicardRanks(:)]);
        upperLimit = max(50, 50*ceil(maximumRank/50));
        ylim(leftAxes, [0 upperLimit]);
        ylim(rightAxes, [0 upperLimit]);
        ResultFigures.styleAxes(leftAxes, options);
        ResultFigures.styleAxes(rightAxes, options);
    end
end

methods (Static, Access = private)
    function options = applyDefaults(options)
        if nargin == 0 || isempty(options)
            options = struct();
        end
        defaults = struct( ...
            'visible', 'on', ...
            'fontSize', 13, ...
            'titleFontSize', 16, ...
            'timeStepField', 'time_steps', ...
            'timeStep', [], ...
            'solutionField', 'usol_SGtt', ...
            'pdfQoiIndex', 1, ...
            'innerColorLimits', []);
        names = fieldnames(defaults);
        for index = 1:numel(names)
            if ~isfield(options, names{index})
                options.(names{index}) = defaults.(names{index});
            end
        end
    end

    function figureHandle = newFigure(options, position)
        figureHandle = figure('Color', 'w', 'Visible', options.visible, ...
            'Units', 'pixels', 'Position', position);
    end

    function styleAxes(axesHandle, options)
        grid(axesHandle, 'on');
        box(axesHandle, 'on');
        set(axesHandle, 'FontSize', options.fontSize, 'LineWidth', 0.8);
        axesHandle.Title.FontSize = options.titleFontSize;
        axesHandle.Title.FontWeight = 'bold';
        axesHandle.XLabel.FontWeight = 'bold';
        axesHandle.YLabel.FontWeight = 'bold';
    end

    function [meanVector, varianceVector] = ...
            coefficientMoments(coefficients, fem)
        meanVector = coefficients(:,1);
        numberOfModes = size(coefficients,2);
        if numberOfModes == 1
            varianceVector = zeros(size(meanVector));
            return
        end

        basisNorms = reshape(fem.cii(2:numberOfModes),1,[]);
        varianceVector = real(sum(abs(coefficients(:,2:end)).^2.*basisNorms,2));
    end

    function fields = reconstructFields(vector, fem, dof, timeStep, includeBoundary)
        velocityRows = (timeStep - 1)*dof.nv + (1:dof.nv);
        pressureRows = dof.nt*dof.nv + ...
            (timeStep - 1)*dof.np + (1:dof.np);

        fullVelocity = zeros(dof.nv_b,1);
        fullVelocity(fem.interior) = vector(velocityRows);
        if includeBoundary && ~isempty(fem.bound_xy)
            fullVelocity(fem.bound_xy) = fem.t_bndVec(timeStep)*fem.bc;
        end

        velocityNodes = dof.nv_b/2;
        [fields(1).X, fields(1).Y, fields(1).values] = ...
            ResultFigures.gridValues(fem.xy, fullVelocity(1:velocityNodes));
        fields(1).name = 'Horizontal Velocity';

        [fields(2).X, fields(2).Y, fields(2).values] = ...
            ResultFigures.gridValues(fem.xy, fullVelocity(velocityNodes+1:end));
        fields(2).name = 'Vertical Velocity';

        [fields(3).X, fields(3).Y, fields(3).values] = ...
            ResultFigures.gridValues(fem.xyp, vector(pressureRows));
        fields(3).name = 'Pressure';
    end

    function [X, Y, grid] = gridValues(coordinates, values)
        xCoordinates = unique(coordinates(:,1), 'sorted');
        yCoordinates = unique(coordinates(:,2), 'sorted');
        [X,Y] = meshgrid(xCoordinates, yCoordinates);
        grid = NaN(size(X));
        [~,xIndex] = ismember(coordinates(:,1), xCoordinates);
        [~,yIndex] = ismember(coordinates(:,2), yCoordinates);
        linearIndex = sub2ind(size(grid), yIndex, xIndex);
        grid(linearIndex) = values;
    end

    function figureHandle = plotFieldSet(fields, statisticName, time, options)
        figureHandle = ResultFigures.newFigure(options, [60 40 1050 900]);
        layout = tiledlayout(figureHandle, 3, 1, ...
            'TileSpacing', 'compact', 'Padding', 'compact');
        for fieldIndex = 1:3
            axesHandle = nexttile(layout);
            contourf(axesHandle, fields(fieldIndex).X, fields(fieldIndex).Y, ...
                fields(fieldIndex).values, 40, 'LineColor', 'none');
            colormap(axesHandle, jet(256));
            colorbar(axesHandle);
            axis(axesHandle, 'equal');
            axis(axesHandle, 'tight');
            title(axesHandle, sprintf('%s %s at t = %.4g', ...
                statisticName, fields(fieldIndex).name, time));
            xlabel(axesHandle, 'x');
            ylabel(axesHandle, 'y');
            ResultFigures.expandConstantColorLimits(axesHandle, ...
                fields(fieldIndex).values);
            ResultFigures.styleAxes(axesHandle, options);
        end
    end

    function expandConstantColorLimits(axesHandle, values)
        lowerLimit = min(values(:));
        upperLimit = max(values(:));
        if lowerLimit == upperLimit
            padding = max(1e-12, 0.05*max(1,abs(lowerLimit)));
            clim(axesHandle, [lowerLimit-padding upperLimit+padding]);
        end
    end

    function samples = pdfSamples(sol, params, fem, solutionRow, qoiIndex)
        samples = struct();
        if isfield(sol, 'sQoI_u_MC')
            samples.MC = sol.sQoI_u_MC(qoiIndex,:);
        end

        sXi = params.sXi;
        if isfield(sol, 'usol_SC')
            samples.SC = ResultFigures.sampleExpansion( ...
                sol.usol_SC(solutionRow,:), params, fem, sXi);
        end
        if isfield(sol, 'usol_SGtt')
            samples.SGFEM = ResultFigures.sampleExpansion( ...
                sol.usol_SGtt(solutionRow,:), params, fem, sXi);
        elseif isfield(sol, 'usol_SG')
            samples.SGFEM = ResultFigures.sampleExpansion( ...
                sol.usol_SG(solutionRow,:), params, fem, sXi);
        end
    end

    function values = sampleExpansion(coefficients, params, fem, sXi)
        sampleCount = size(sXi,2);
        values = sample_gPC_expansion(params.normalize_cijk, ...
            coefficients, sampleCount, fem.KL, fem.NP, ...
            sXi, fem.gPCtype);
    end

    function [fieldName, point, timeStep] = ...
            qoiDescription(solutionRow, fem, dof)
        velocityRowCount = dof.nt*dof.nv;
        if solutionRow <= velocityRowCount
            timeStep = floor((solutionRow - 1)/dof.nv) ;
            localIndex = mod(solutionRow - 1,dof.nv) ;
            fullIndex = fem.interior(localIndex);
            velocityNodes = dof.nv_b/2;
            if fullIndex <= velocityNodes
                fieldName = 'Horizontal Velocity';
                coordinateIndex = fullIndex;
            else
                fieldName = 'Vertical Velocity';
                coordinateIndex = fullIndex - velocityNodes;
            end
            point = fem.xy(coordinateIndex,:);
        else
            pressureOffset = solutionRow - velocityRowCount - 1;
            timeStep = floor(pressureOffset/dof.np) + 1;
            pressureIndex = mod(pressureOffset,dof.np) + 1;
            fieldName = 'Pressure';
            point = fem.xyp(pressureIndex,:);
        end
    end

    function cells = picardCells(sol, fieldName)
        allCells = sol.(fieldName);
        cells = allCells(~cellfun(@isempty, allCells));
        cells = cells(2:end);
    end

    function plotRankSeries(axesHandle, xValues, ranks, names, markers)
        hold(axesHandle, 'on');
        for rankIndex = 1:4
            plot(axesHandle, xValues, ranks(:,rankIndex), ...
                'LineWidth', 1.8, 'Marker', markers{rankIndex}, ...
                'MarkerSize', 6, 'DisplayName', names{rankIndex});
        end
        legend(axesHandle, 'Location', 'northwest');
        hold(axesHandle, 'off');
    end
end
end
