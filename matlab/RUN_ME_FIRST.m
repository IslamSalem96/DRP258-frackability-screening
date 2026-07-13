% RUN_ME_FIRST.m
% Stronger publication iteration for DRP-258.
%
% This package first runs the calibrated frackability workflow, then adds:
%   1) EFS2 domain-adaptation learning curve
%   2) spatial-block bootstrap confidence intervals
%   3) Monte Carlo FSS sensitivity and uncertainty ranges
%   4) manual ROI audit panels and CSV template
%   5) true-3D dataset importer template (optional)
%   6) journal-oriented manuscript skeleton outputs
%
% Scientific claim boundary:
% This is a Mineralogy-Based Frackability Screening workflow. It is not a
% direct hydraulic-fracture propagation predictor.

clear; clc;

fprintf('\n============================================================\n');
fprintf('DRP-258 stronger publication workflow\n');
fprintf('============================================================\n');

rootDir = uigetdir(pwd, 'Select the unzipped DRP-258 folder');
if isequal(rootDir, 0)
    error('No DRP-258 folder selected.');
end

externalDir = uigetdir(pwd, 'Select the external_data folder');
if isequal(externalDir, 0)
    error('No external_data folder selected. Select the folder named external_data, not this code package folder.');
end

% Guard against accidentally selecting the code package folder. The external_data
% folder should contain the fetched USGS/Springer/SMART files, usually under raw/.
xlsxFiles = dir(fullfile(externalDir, '**', '*.xlsx'));
pdfFiles  = dir(fullfile(externalDir, '**', '*.pdf'));
if isempty(xlsxFiles) && isempty(pdfFiles)
    error(['The selected external_data folder does not contain Excel/PDF calibration files.\n' ...
           'You probably selected the code package folder by mistake. Select the downloaded external_data folder.']);
end

choice = questdlg('Do you have a true 3D dataset folder now?', ...
    'Optional 3D dataset', 'Yes, select folder', 'No, skip', 'No, skip');
if strcmp(choice, 'Yes, select folder')
    true3DDir = uigetdir(pwd, 'Select true 3D dataset folder');
    if isequal(true3DDir, 0); true3DDir = ''; end
else
    true3DDir = '';
end

opts = struct();
opts.outputFolderName = 'DRP258_stronger_publication_outputs';
opts.coreSubfolder = '00_calibrated_core';
opts.rerunCalibratedCore = true;
opts.rerunBaseValidation = true;

% Accuracy/rigor settings. Increase repeats/bootstrap for final-grade runs.
opts.domainAdaptationFractions = [0 0.01 0.05 0.10 0.25];
opts.domainAdaptationRepeats = 4;
opts.domainAdaptationBlockGrid = [10 10];
opts.domainAdaptationNumTrees = 250;
opts.maxTrainingPerClass = 90000;
opts.maxCalPixelsPerClass = 35000;
opts.bootstrapIterations = 400;
opts.monteCarloIterations = 3000;
opts.manualROIsPerSample = 14;
opts.roiHalfWindow = 40;
opts.randomSeed = 519;

% Visualization settings.
opts.figureDPI = 450;
opts.makePDFReports = true;
opts.makeVTK = true;
opts.makeCompressedReviewFigures = true;

reviewZipPath = drp258_stronger_publication_pipeline(rootDir, externalDir, true3DDir, opts);

fprintf('\nDONE. Upload this file back to ChatGPT:\n%s\n', reviewZipPath);
