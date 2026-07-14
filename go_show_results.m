% GO_SHOW_RESULTS Generate the paper-style stochastic flow figures.
%
% The solver writes one combined MAT file containing fem, params, dof, and
% sol. Edit the settings below, then run this script. An empty resultsFile
% selects the newest *_results.mat file in the local results folder.

clear variables
close all

rootFolder = fileparts(mfilename('fullpath'));
addpath(genpath(rootFolder));

%% User settings
settings.resultsFile = '';             % Explicit MAT file, or '' for newest result.
settings.timeStep = [];                % [] selects the final time step for contours.
settings.solutionField = 'usol_SGtt';  % gPC coefficients used for mean/variance.
settings.pdfQoiIndex = 1;              % One configured point/time combination.
% PDF sampling always uses the saved params.sXi matrix from the result.
settings.timeStepField = 'time_steps'; % Use 'time_steps_det' for the base grid.
settings.innerColorLimits = [];         % [] uses the observed inner-count range.
settings.visible = 'on';

settings.makeTimeSteps = true;
settings.makeFlowMoments = true;
settings.makePdf = true;
settings.makeOuterResiduals = true;
settings.makeInnerHeatmap = true;
settings.makeRanks = true;

settings.saveFigures = false;
settings.outputFolder = fullfile(rootFolder, 'results', 'figures');
settings.exportFormats = {'png','pdf'};

%% Load one combined solver result
resultsFile = resolve_results_file(settings.resultsFile, rootFolder);
result = load(resultsFile, 'fem', 'params', 'dof', 'sol');
requiredVariables = {'fem','params','dof','sol'};
for variable = 1:numel(requiredVariables)
    if ~isfield(result, requiredVariables{variable})
        error('go_show_results:MissingVariable', ...
            '%s does not contain %s.', resultsFile, requiredVariables{variable});
    end
end

fem = result.fem;
params = result.params;
dof = result.dof;
sol = result.sol;
fprintf('Generating figures from %s\n', resultsFile);

plotOptions = struct( ...
    'visible', settings.visible, ...
    'timeStep', settings.timeStep, ...
    'solutionField', settings.solutionField, ...
    'pdfQoiIndex', settings.pdfQoiIndex, ...
    'timeStepField', settings.timeStepField, ...
    'innerColorLimits', settings.innerColorLimits);

generatedFigures = struct();

%% Figure 3: individual and accumulated time steps
if settings.makeTimeSteps
    generatedFigures.timeSteps = ResultFigures.plotTimeSteps(params, plotOptions);
    save_result_figure(generatedFigures.timeSteps, 'figure03_time_steps', settings);
end

%% Figures 4 and 5: mean and variance of ux, uy, and pressure
if settings.makeFlowMoments
    generatedFigures.flowMoments = ResultFigures.plotSolutionMoments( ...
        fem, params, dof, sol, plotOptions);
    save_result_figure(generatedFigures.flowMoments.mean, ...
        'figure04_mean_fields', settings);
    save_result_figure(generatedFigures.flowMoments.variance, ...
        'figure05_variance_fields', settings);
end

%% Figure 7: one configured point/time PDF
if settings.makePdf
    generatedFigures.pdf = ResultFigures.plotPointPdf( ...
        fem, params, dof, sol, plotOptions);
    save_result_figure(generatedFigures.pdf, 'figure07_pdf', settings);
end

%% Figure 8 (right): outer GMRES residuals by Picard iteration
if settings.makeOuterResiduals
    if isfield(sol, 'rel_residuals_SGtt')
        generatedFigures.outerResiduals = ...
            ResultFigures.plotOuterResiduals(sol, plotOptions);
        save_result_figure(generatedFigures.outerResiduals, ...
            'figure08_outer_gmres', settings);
    else
        warning('go_show_results:MissingResiduals', ...
            'Skipping outer residuals: sol.rel_residuals_SGtt is unavailable.');
    end
end

%% Figure 9: inner iterations derived from stored inner residual histories
if settings.makeInnerHeatmap
    if isfield(sol, 'rel_residuals_SGtt')
        [generatedFigures.innerHeatmap, innerIterationCounts] = ...
            ResultFigures.plotInnerIterationHeatmap(sol, plotOptions);
        save_result_figure(generatedFigures.innerHeatmap, ...
            'figure09_inner_iterations', settings);
    else
        warning('go_show_results:MissingResiduals', ...
            'Skipping the heatmap: sol.rel_residuals_SGtt is unavailable.');
    end
end

%% Figure 10: ranks at the final GMRES and final Picard iterations
if settings.makeRanks
    if isfield(sol, 'rel_ranks_SGtt')
        generatedFigures.ranks = ResultFigures.plotRanks(sol, plotOptions);
        save_result_figure(generatedFigures.ranks, 'figure10_tt_ranks', settings);
    else
        warning('go_show_results:MissingRanks', ...
            'Skipping ranks: sol.rel_ranks_SGtt is unavailable.');
    end
end

fprintf('Figure generation complete.\n');

function resultsFile = resolve_results_file(requestedFile, rootFolder)
if ~isempty(requestedFile)
    resultsFile = requestedFile;
    if exist(resultsFile, 'file') ~= 2
        resultsFile = fullfile(rootFolder, requestedFile);
    end
    if exist(resultsFile, 'file') ~= 2
        error('go_show_results:MissingResultsFile', ...
            'Results file not found: %s', requestedFile);
    end
    return
end

candidates = dir(fullfile(rootFolder, 'results', '*_results.mat'));
if isempty(candidates)
    error('go_show_results:NoResults', ...
        ['No *_results.mat file exists in %s. Run go_solver_main first ', ...
         'or set settings.resultsFile explicitly.'], fullfile(rootFolder, 'results'));
end
[~, newest] = max([candidates.datenum]);
resultsFile = fullfile(candidates(newest).folder, candidates(newest).name);
end

function save_result_figure(figureHandle, fileStem, settings)
if ~settings.saveFigures
    return
end
if exist(settings.outputFolder, 'dir') ~= 7
    mkdir(settings.outputFolder);
end
for formatIndex = 1:numel(settings.exportFormats)
    format = settings.exportFormats{formatIndex};
    outputFile = fullfile(settings.outputFolder, [fileStem, '.', format]);
    if strcmpi(format, 'pdf')
        exportgraphics(figureHandle, outputFile, 'ContentType', 'vector');
    else
        exportgraphics(figureHandle, outputFile, 'Resolution', 300);
    end
end
end
