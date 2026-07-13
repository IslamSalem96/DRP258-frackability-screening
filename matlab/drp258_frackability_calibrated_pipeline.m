function reviewZipPath = drp258_frackability_calibrated_pipeline(rootDir, externalDir, opts)
%DRP258_FRACKABILITY_CALIBRATED_PIPELINE
% Calibrated mineralogy-based frackability screening workflow for DRP-258.
%
% This wrapper reuses drp258_pubqual_pipeline.m for validated ML mineral
% segmentation, then adds:
%   - external Eagle Ford geochemical/mineralogical calibration,
%   - calibrated BI_star,
%   - brittle-group validation,
%   - brittle fabric connectivity,
%   - uncertainty-aware frackability zones,
%   - calibrated Frackability Screening Score,
%   - publication-quality figures,
%   - PDF reports,
%   - ParaView VTK exports,
%   - a compact review ZIP.
%
% Scientific framing:
%   This is a Mineralogy-Based Frackability Screening Report. It is not a
%   hydraulic-fracture propagation simulator and does not replace direct
%   geomechanical testing.

if nargin < 1 || isempty(rootDir)
    rootDir = uigetdir(pwd, 'Select the unzipped DRP-258 folder');
end
if isequal(rootDir, 0); error('No DRP-258 folder selected.'); end
if nargin < 2; externalDir = ''; end
if nargin < 3 || isempty(opts); opts = struct(); end
opts = fillCalibratedOptions(opts);
rng(opts.randomSeed);

if ~exist(rootDir, 'dir')
    error('DRP-258 root folder does not exist: %s', rootDir);
end
if ~isempty(externalDir) && ~exist(externalDir, 'dir')
    warning('External data folder does not exist. Fallback calibration will be used: %s', externalDir);
    externalDir = '';
end

outDir = fullfile(rootDir, opts.outputFolderName);
logDir = fullfile(outDir, '00_run_logs');
extCalDir = fullfile(outDir, '01_external_calibration');
valDir = fullfile(outDir, '02_validation_tables');
fracDir = fullfile(outDir, '03_frackability_tables');
figDir = fullfile(outDir, '04_publication_figures');
reportDir = fullfile(outDir, '05_frackability_reports');
vtkDir = fullfile(outDir, '06_paraview_exports');
reviewDir = fullfile(outDir, '07_review_bundle');
allDirs = {outDir, logDir, extCalDir, valDir, fracDir, figDir, reportDir, vtkDir, reviewDir};
for i = 1:numel(allDirs); makeDir(allDirs{i}); end

logPath = fullfile(logDir, 'calibrated_frackability_run_log.txt');
if exist(logPath, 'file'); delete(logPath); end
diary(logPath);
cleanupObj = onCleanup(@() diary('off'));

fprintf('\n============================================================\n');
fprintf('DRP-258 calibrated frackability screening pipeline\n');
fprintf('============================================================\n');
fprintf('Root folder:      %s\n', rootDir);
fprintf('External folder:  %s\n', charOrNone(externalDir));
fprintf('Output folder:    %s\n', outDir);
fprintf('MATLAB:           %s\n', version);
fprintf('Started:          %s\n', datestr(now));

%% 1. Run or reuse the base validation pipeline
baseOutDir = fullfile(outDir, opts.baseValidationSubfolder);
baseMatPath = fullfile(baseOutDir, 'mat_results', 'publication_quality_results_bundle.mat');

if opts.rerunBaseValidation || ~exist(baseMatPath, 'file')
    fprintf('\nRunning base publication-quality validation engine...\n');
    baseOpts = opts;
    baseOpts.outputFolderName = fullfile(opts.outputFolderName, opts.baseValidationSubfolder);
    baseOpts.makeVTK = false;
    baseOpts = removeFrackabilityOnlyOptions(baseOpts);
    drp258_pubqual_pipeline(rootDir, baseOpts);
else
    fprintf('\nReusing existing base validation bundle:\n%s\n', baseMatPath);
end

if ~exist(baseMatPath, 'file')
    error('Base validation MAT bundle not found after running pipeline: %s', baseMatPath);
end

fprintf('\nLoading base validation bundle...\n');
B = load(baseMatPath, 'S1', 'S2', 'cvEFS1', 'transfer', 'segmentationMetrics', ...
    'overallMetrics', 'phaseFractionErrors', 'biValidationMetrics', ...
    'geochemicalConsistency', 'classInfo', 'opts');
S1 = B.S1; S2 = B.S2; cvEFS1 = B.cvEFS1; transfer = B.transfer;
classInfo = B.classInfo;

%% 2. External calibration
fprintf('\nParsing external Eagle Ford calibration data...\n');
cal = buildExternalCalibration(externalDir, extCalDir, opts);
writeJsonFile(fullfile(extCalDir, 'calibrated_BI_parameters.json'), cal.parameters);

%% 3. Brittle group validation and calibrated BI validation
fprintf('\nComputing brittle-group and calibrated BI_star validation...\n');

methodList = makeMethodList(S1, S2, cvEFS1, transfer);

brittleGroupMetrics = table();
calibratedBIMetrics = table();
uncertaintyErrorBins = table();

for i = 1:numel(methodList)
    M = methodList(i);
    bg = computeBrittleGroupMetrics(M.S, M.R, M.sampleName, M.scope, M.methodName, opts);
    cb = computeCalibratedBITable(M.S, M.R, cal, M.sampleName, M.scope, M.methodName);
    ub = computeUncertaintyErrorBins(M.S, M.R, M.sampleName, M.scope, M.methodName);
    brittleGroupMetrics = appendTable(brittleGroupMetrics, bg);
    calibratedBIMetrics = appendTable(calibratedBIMetrics, cb);
    uncertaintyErrorBins = appendTable(uncertaintyErrorBins, ub);
end

writetable(B.segmentationMetrics, fullfile(valDir, 'mineral_level_validation_metrics.csv'));
writetable(brittleGroupMetrics, fullfile(valDir, 'brittle_group_validation_metrics.csv'));
writetable(B.phaseFractionErrors, fullfile(valDir, 'phase_fraction_errors.csv'));
writetable(B.biValidationMetrics, fullfile(valDir, 'BI_validation_metrics_uncalibrated.csv'));
writetable(calibratedBIMetrics, fullfile(valDir, 'calibrated_BI_validation_metrics.csv'));
writetable(B.overallMetrics, fullfile(valDir, 'overall_validation_metrics.csv'));
writetable(uncertaintyErrorBins, fullfile(valDir, 'uncertainty_error_bins.csv'));
writetable(buildConfusionTable(S1, cvEFS1.ml, 'EFS1', 'spatial_block_cv', 'ML_bagged_trees', classInfo), fullfile(valDir, 'confusion_matrix_EFS1_ML.csv'));
writetable(buildConfusionTable(S2, transfer.ml, 'EFS2', 'external_transfer_EFS1_to_EFS2', 'ML_bagged_trees', classInfo), fullfile(valDir, 'confusion_matrix_EFS2_ML.csv'));

%% 4. Frackability analysis for final ML outputs
fprintf('\nComputing calibrated frackability screening outputs...\n');
F1 = analyzeFrackability(S1, cvEFS1.ml, cal, opts, 'EFS1', 'spatial_block_cv_ML');
F2 = analyzeFrackability(S2, transfer.ml, cal, opts, 'EFS2', 'external_transfer_ML');

frackabilityScreeningScore = appendTable(F1.scoreTable, F2.scoreTable);
frackabilityZoneSummary = appendTable(F1.zoneSummary, F2.zoneSummary);
brittleConnectivityMetrics = appendTable(F1.connectivityTable, F2.connectivityTable);
biStarDistributionMetrics = appendTable(F1.biDistributionTable, F2.biDistributionTable);
uncertaintySummary = appendTable(F1.uncertaintyTable, F2.uncertaintyTable);
sampleLevelFrackabilitySummary = appendTable(F1.sampleSummaryTable, F2.sampleSummaryTable);

writetable(frackabilityScreeningScore, fullfile(fracDir, 'calibrated_frackability_score.csv'));
writetable(frackabilityZoneSummary, fullfile(fracDir, 'frackability_zone_summary.csv'));
writetable(brittleConnectivityMetrics, fullfile(fracDir, 'brittle_connectivity_metrics.csv'));
writetable(biStarDistributionMetrics, fullfile(fracDir, 'calibrated_BI_distribution_metrics.csv'));
writetable(uncertaintySummary, fullfile(fracDir, 'uncertainty_summary.csv'));
writetable(sampleLevelFrackabilitySummary, fullfile(fracDir, 'sample_level_frackability_summary.csv'));

%% 5. Publication-quality figures
fprintf('\nCreating publication-quality figures...\n');
plotWorkflowCorrected(fullfile(figDir, 'FIG1_workflow_corrected.png'), opts);
plotExternalCalibrationSummary(cal, fullfile(figDir, 'FIG2_external_calibration_summary.png'), opts);
plotBaseValidationFigure(S1, cvEFS1.baseline, cvEFS1.ml, classInfo, fullfile(figDir, 'FIG3_EFS1_segmentation_validation.png'), opts, 'EFS1 spatial block validation');
plotBaseValidationFigure(S2, transfer.baseline, transfer.ml, classInfo, fullfile(figDir, 'FIG4_EFS2_transfer_validation.png'), opts, 'EFS2 external transfer validation');
plotBrittleGroupValidation(brittleGroupMetrics, fullfile(figDir, 'FIG5_brittle_group_validation.png'), opts);
plotBIComparison(F1, F2, fullfile(figDir, 'FIG6_BI_vs_calibrated_BI.png'), opts);
plotUncertaintyErrorRelationship(uncertaintyErrorBins, fullfile(figDir, 'FIG7_uncertainty_error_relationship.png'), opts);
plotConnectivityMaps(F1, F2, fullfile(figDir, 'FIG8_brittle_connectivity_maps.png'), opts);
plotFrackabilityZoneMaps(F1, F2, fullfile(figDir, 'FIG9_frackability_zone_maps.png'), opts);
plotFrackabilityScoreSummary(frackabilityScreeningScore, fullfile(figDir, 'FIG10_frackability_score_summary.png'), opts);
plotThreeDVisualizationPreview(F1, F2, fullfile(figDir, 'FIG11_3D_visualization_preview.png'), opts);

%% 6. PDF reports
if opts.makePDFReports
    fprintf('\nCreating PDF frackability reports...\n');
    createSampleReportPDF(F1, cal, reportDir, opts);
    createSampleReportPDF(F2, cal, reportDir, opts);
    createCombinedReportPDF(F1, F2, cal, reportDir, opts);
end

%% 7. ParaView exports
if opts.makeVTK
    fprintf('\nCreating ParaView VTK exports...\n');
    exportParaViewProducts(F1, vtkDir, opts);
    exportParaViewProducts(F2, vtkDir, opts);
end

%% 8. Save lightweight MAT summary and review package
fprintf('\nSaving compact calibrated results bundle...\n');
save(fullfile(fracDir, 'calibrated_frackability_review_bundle.mat'), ...
    'cal', 'brittleGroupMetrics', 'calibratedBIMetrics', 'uncertaintyErrorBins', ...
    'frackabilityScreeningScore', 'frackabilityZoneSummary', ...
    'brittleConnectivityMetrics', 'biStarDistributionMetrics', ...
    'uncertaintySummary', 'sampleLevelFrackabilitySummary', '-v7');

manifest = buildCalibratedManifest(rootDir, externalDir, outDir, cal, opts);
writeJsonFile(fullfile(outDir, 'calibrated_review_manifest.json'), manifest);
writeCalibratedReviewSummary(fullfile(outDir, 'calibrated_review_summary.txt'), F1, F2, cal, opts);
reviewZipPath = makeCalibratedReviewPackage(outDir, reviewDir, opts);

fprintf('\n============================================================\n');
fprintf('Finished calibrated frackability workflow: %s\n', datestr(now));
fprintf('Main output folder:\n%s\n', outDir);
fprintf('Upload this review package back to ChatGPT:\n%s\n', reviewZipPath);
fprintf('============================================================\n');

end

%% ------------------------------------------------------------------------
% Options and utilities
%% ------------------------------------------------------------------------
function opts = fillCalibratedOptions(opts)
    opts = setDefault(opts, 'randomSeed', 519);
    opts = setDefault(opts, 'outputFolderName', 'DRP258_frackability_calibrated_outputs');
    opts = setDefault(opts, 'baseValidationSubfolder', '00_base_validation');
    opts = setDefault(opts, 'rerunBaseValidation', true);
    opts = setDefault(opts, 'numFolds', 4);
    opts = setDefault(opts, 'blockGrid', [6 6]);
    opts = setDefault(opts, 'numTrees', 200);
    opts = setDefault(opts, 'maxNumSplits', 128);
    opts = setDefault(opts, 'maxTrainingPerClass', 70000);
    opts = setDefault(opts, 'useTextureFeatures', true);
    opts = setDefault(opts, 'textureRadius', 2);
    opts = setDefault(opts, 'makeVTK', true);
    opts = setDefault(opts, 'makePDFReports', true);
    opts = setDefault(opts, 'figureDPI', 300);
    opts = setDefault(opts, 'confidenceThreshold', 0.65);
    opts = setDefault(opts, 'brittleProbThreshold', 0.65);
    opts = setDefault(opts, 'highBIPercentile', 75);
    opts = setDefault(opts, 'lowBIPercentile', 25);
    opts = setDefault(opts, 'highKPercentile', 75);
    opts = setDefault(opts, 'omPenaltyMultiplier', 1.0);
    opts = setDefault(opts, 'kProxyCap', 2.5);
    opts = setDefault(opts, 'toughnessClayPenalty', 0.35);
    opts = setDefault(opts, 'toughnessOMPenalty', 0.20);
    opts = setDefault(opts, 'toughnessUncertaintyPenalty', 0.10);
    opts = setDefault(opts, 'minToughnessFactor', 0.45);
    opts = setDefault(opts, 'maxToughnessFactor', 1.0);
    opts = setDefault(opts, 'vtkMaxDim', 350);
end

function opts = setDefault(opts, name, value)
    if ~isfield(opts, name) || isempty(opts.(name))
        opts.(name) = value;
    end
end

function s = removeFrackabilityOnlyOptions(s)
    fields = {'baseValidationSubfolder','rerunBaseValidation','confidenceThreshold', ...
        'brittleProbThreshold','highBIPercentile','lowBIPercentile','highKPercentile', ...
        'omPenaltyMultiplier','kProxyCap','toughnessClayPenalty','toughnessOMPenalty', ...
        'toughnessUncertaintyPenalty','minToughnessFactor','maxToughnessFactor', ...
        'makePDFReports','vtkMaxDim','figureDPI'};
    for i = 1:numel(fields)
        if isfield(s, fields{i}); s = rmfield(s, fields{i}); end
    end
end

function makeDir(p)
    if ~exist(p, 'dir'); mkdir(p); end
end

function s = charOrNone(x)
    if isempty(x); s = '<none>'; else; s = char(x); end
end

function T = appendTable(T, addT)
    if isempty(T)
        T = addT;
    else
        T = [T; addT]; %#ok<AGROW>
    end
end

function out = clamp(x, lo, hi)
    out = min(max(x, lo), hi);
end

function y = safeDiv(a, b)
    if abs(b) < eps; y = NaN; else; y = a ./ b; end
end

function c = safeCorr(a, b)
    a = a(:); b = b(:);
    valid = isfinite(a) & isfinite(b);
    if nnz(valid) < 3
        c = NaN;
    else
        C = corrcoef(a(valid), b(valid));
        c = C(1,2);
    end
end

function r = rootMeanSquaredError(a, b)
    d = a(:) - b(:);
    d = d(isfinite(d));
    if isempty(d); r = NaN; else; r = sqrt(mean(d.^2)); end
end

function row = oneRowTable(names, values)
    row = cell2table(values, 'VariableNames', names);
end

%% ------------------------------------------------------------------------
% External calibration
%% ------------------------------------------------------------------------
function cal = buildExternalCalibration(externalDir, outDir, opts)
    invT = buildSourceInventory(externalDir);
    writetable(invT, fullfile(outDir, 'source_data_inventory.csv'));

    statT = table();
    if ~isempty(externalDir) && exist(externalDir, 'dir')
        xlsxFiles = dir(fullfile(externalDir, '**', '*.xlsx'));
        xlsxFiles = xlsxFiles(~startsWith({xlsxFiles.name}, '._'));
        for i = 1:numel(xlsxFiles)
            fp = fullfile(xlsxFiles(i).folder, xlsxFiles(i).name);
            fprintf('  Parsing workbook: %s\n', fp);
            try
                statT = appendTable(statT, extractWorkbookStats(fp));
            catch ME
                warning('Could not parse workbook %s: %s', fp, ME.message);
            end
        end
    end

    if isempty(statT)
        statT = fallbackExternalStats();
    end
    writetable(statT, fullfile(outDir, 'external_calibration_summary.csv'));

    formationT = summarizeFormationMineralogy(statT);
    tocT = summarizeTOCKerogen(statT);
    clayT = summarizeClayCalibration(statT);
    mechT = mechanicalCalibrationFactors();

    writetable(formationT, fullfile(outDir, 'formation_scale_mineralogy_summary.csv'));
    writetable(tocT, fullfile(outDir, 'TOC_kerogen_summary.csv'));
    writetable(clayT, fullfile(outDir, 'clay_calibration_parameters.csv'));
    writetable(mechT, fullfile(outDir, 'mechanical_calibration_factors.csv'));

    params = deriveCalibrationParameters(statT, opts);

    cal = struct();
    cal.inventory = invT;
    cal.externalStats = statT;
    cal.formationMineralogy = formationT;
    cal.tocKerogenSummary = tocT;
    cal.clayCalibration = clayT;
    cal.mechanicalFactors = mechT;
    cal.parameters = params;
end

function invT = buildSourceInventory(externalDir)
    names = strings(0,1); paths = strings(0,1); types = strings(0,1); notes = strings(0,1);
    if ~isempty(externalDir) && exist(externalDir, 'dir')
        ff = dir(fullfile(externalDir, '**', '*'));
        ff = ff(~[ff.isdir]);
        ff = ff(~startsWith({ff.name}, '._'));
        for i = 1:numel(ff)
            [~,~,ext] = fileparts(ff(i).name);
            if ismember(lower(ext), {'.xlsx','.pdf','.json','.csv','.xml','.txt'})
                names(end+1,1) = string(ff(i).name); %#ok<AGROW>
                paths(end+1,1) = string(fullfile(ff(i).folder, ff(i).name)); %#ok<AGROW>
                types(end+1,1) = string(lower(ext)); %#ok<AGROW>
                notes(end+1,1) = "external calibration input"; %#ok<AGROW>
            end
        end
    end
    if isempty(names)
        names = "fallback_literature_values";
        paths = "not provided";
        types = "manual";
        notes = "Used because no external_data folder was available.";
    end
    invT = table(names, types, paths, notes, 'VariableNames', {'FileName','FileType','Path','Note'});
end

function statT = extractWorkbookStats(xlsxPath)
    statT = table();
    sh = sheetnames(xlsxPath);
    for si = 1:numel(sh)
        sheet = string(sh(si));
        sLower = lower(sheet);
        if contains(sLower, 'description') || contains(sLower, 'metadata') || contains(sLower, 'change')
            continue;
        end
        try
            T = readtable(xlsxPath, 'Sheet', sheet, 'VariableNamingRule', 'preserve');
        catch
            continue;
        end
        if width(T) < 2 || height(T) < 2
            continue;
        end
        vnames = string(T.Properties.VariableNames);
        for vi = 1:numel(vnames)
            vname = vnames(vi);
            group = classifyCalibrationVariable(vname);
            if group == "Ignore"
                continue;
            end
            vals = toNumericVector(T{:,vi});
            vals = vals(isfinite(vals));
            if numel(vals) < 3
                continue;
            end
            source = sourceLabelFromFile(xlsxPath);
            row = table(string(source), string(sheet), string(vname), string(group), numel(vals), ...
                mean(vals), median(vals), min(vals), max(vals), std(vals), ...
                'VariableNames', {'Source','Sheet','VariableName','Group','N','Mean','Median','Min','Max','Std'});
            statT = appendTable(statT, row);
        end
    end
end

function group = classifyCalibrationVariable(vname)
    % Strict variable grouping for external calibration.
    % v1 deliberately searched broadly, but that caused non-TOC variables
    % such as HI (mg HC/g TOC), OI (mg CO2/g TOC), and g EOM/g TOC to be
    % included in the TOC mean.  This v2 logic only uses true wt-% TOC
    % variables for OM calibration and keeps pyrolysis indices separate.
    s = lower(strtrim(string(vname)));
    group = "Ignore";

    if contains(s, 'total clay')
        group = "TotalClay";
    elseif contains(s, 'illite')
        group = "Illite";
    elseif contains(s, 'kaolinite')
        group = "Kaolinite";
    elseif contains(s, 'clay') && containsAny(s, ["wt", "%"]) && ~contains(s, 'non')
        group = "Clay";
    elseif contains(s, 'total carbonate') || contains(s, 'carbonate_leco')
        group = "Carbonate";
    elseif contains(s, 'calcite') && containsAny(s, ["wt", "%"])
        group = "Calcite";
    elseif contains(s, 'dolomite') && containsAny(s, ["wt", "%"])
        group = "Dolomite";
    elseif contains(s, 'quartz') && containsAny(s, ["wt", "%"])
        group = "Quartz";
    elseif contains(s, 'pyrite') && containsAny(s, ["wt", "%"]) && ~contains(s,'stdev')
        group = "Pyrite";
    elseif contains(s, 'fe-py') && contains(s, 'wt') && ~contains(s, 'stdev') && ~contains(s, '/fehr')
        group = "PyriteFe";
    elseif isActualTOCVariable(s)
        group = "TOC";
    elseif startsWith(s, 'hi ') || contains(s, 'hi (mg') || contains(s, 'hi ext')
        group = "PyrolysisHI";
    elseif startsWith(s, 'oi ') || contains(s, 'oi (mg') || contains(s, 'oi ext')
        group = "PyrolysisOI";
    elseif contains(s, 'eom')
        group = "ExtractableOM";
    elseif contains(s, 'kerogen h/c')
        group = "KerogenHC";
    elseif contains(s, 'kerogen c')
        group = "KerogenC";
    elseif contains(s, 'kerogen h')
        group = "KerogenH";
    elseif contains(s, 'kerogen s') || contains(s, 'sorg')
        group = "KerogenS";
    elseif isActualVRoVariable(s)
        group = "VRo";
    end
end

function tf = containsAny(s, terms)
    tf = false;
    terms = string(terms);
    for ii = 1:numel(terms)
        tf = tf || contains(s, terms(ii));
    end
end

function tf = isActualTOCVariable(s)
    % True TOC variables are wt-% / percent carbon measurements. Exclude
    % ratios and Rock-Eval terms that contain "TOC" only in a denominator.
    hasTOC = contains(s, 'toc');
    hasWtUnit = containsAny(s, ["%", "wt", "leco"]);
    isRatioOrIndex = containsAny(s, ["mg hc/g toc", "mg co2/g toc", "g eom/g toc", "hi ", "oi ", "s1", "s2", "tmax"]);
    tf = hasTOC && hasWtUnit && ~isRatioOrIndex;
end

function tf = isActualVRoVariable(s)
    % Use actual vitrinite reflectance only, not standard deviation or count n.
    tf = (contains(s, 'vro') || contains(s, 'vitrinite')) && ~containsAny(s, ["stdev", "std", " n", "count"]);
end

function vals = toNumericVector(x)
    if isnumeric(x)
        vals = double(x(:));
    elseif iscell(x)
        vals = nan(numel(x),1);
        for i = 1:numel(x)
            vals(i) = parseNumeric(x{i});
        end
    else
        sx = string(x(:));
        vals = nan(numel(sx),1);
        for i = 1:numel(sx)
            vals(i) = parseNumeric(sx(i));
        end
    end
end

function v = parseNumeric(x)
    if isnumeric(x)
        if isempty(x); v = NaN; else; v = double(x); end
        return;
    end
    if ismissing(string(x)) || strlength(string(x)) == 0
        v = NaN; return;
    end
    s = strtrim(string(x));
    s = erase(s, ["<", ">", "%", ","]);
    v = str2double(s);
end

function label = sourceLabelFromFile(fp)
    [~, name, ~] = fileparts(fp);
    nameLower = lower(name);
    if contains(nameLower, 'gc3 si')
        label = "USGS_GC3_2024";
    elseif contains(nameLower, 'oil mtn') || contains(nameLower, '060225')
        label = "USGS_GC3_2025_PETRO";
    elseif contains(nameLower, 'ms_tables') || contains(nameLower, 'nov2018')
        label = "USGS_WEST_WOODWAY_2019";
    else
        label = string(name);
    end
end

function statT = fallbackExternalStats()
    % Conservative fallback values derived from public abstracts/summaries.
    Source = ["fallback";"fallback";"fallback";"fallback";"fallback";"fallback"];
    Sheet = repmat("literature_fallback", 6, 1);
    VariableName = ["Carbonate or calcite wt pct";"Quartz wt pct";"Total clay wt pct";"TOC wt pct";"Pyrite wt pct";"VRo pct"];
    Group = ["Carbonate";"Quartz";"TotalClay";"TOC";"Pyrite";"VRo"];
    N = [1;1;1;1;1;1];
    Mean = [60;12;30;3;2;0.55];
    Median = Mean; Min = Mean; Max = Mean; Std = zeros(6,1);
    statT = table(Source, Sheet, VariableName, Group, N, Mean, Median, Min, Max, Std);
end

function T = summarizeFormationMineralogy(statT)
    groups = ["Quartz";"Carbonate";"Calcite";"Dolomite";"TotalClay";"Illite";"Kaolinite";"Pyrite";"PyriteFe";"TOC"];
    rows = table();
    for i = 1:numel(groups)
        g = groups(i);
        idx = statT.Group == g;
        if any(idx)
            nWeighted = sum(statT.N(idx));
            meanWeighted = weightedMean(statT.Mean(idx), statT.N(idx));
            medMean = median(statT.Median(idx), 'omitnan');
            minVal = min(statT.Min(idx));
            maxVal = max(statT.Max(idx));
            row = table(g, nWeighted, meanWeighted, medMean, minVal, maxVal, ...
                'VariableNames', {'Parameter','N_total','WeightedMean','MedianOfMedians','Min','Max'});
            rows = appendTable(rows, row);
        end
    end
    T = rows;
end

function T = summarizeTOCKerogen(statT)
    groups = ["TOC";"PyrolysisHI";"PyrolysisOI";"ExtractableOM";"KerogenC";"KerogenH";"KerogenS";"KerogenHC";"VRo"];
    rows = table();
    for i = 1:numel(groups)
        g = groups(i);
        idx = statT.Group == g;
        if any(idx)
            row = table(g, sum(statT.N(idx)), weightedMean(statT.Mean(idx), statT.N(idx)), ...
                median(statT.Median(idx), 'omitnan'), min(statT.Min(idx)), max(statT.Max(idx)), ...
                'VariableNames', {'Parameter','N_total','WeightedMean','MedianOfMedians','Min','Max'});
            rows = appendTable(rows, row);
        end
    end
    T = rows;
end

function T = summarizeClayCalibration(statT)
    totalClay = getClayMeanForCalibration(statT, 30);
    illite = getCalibrationMean(statT, "Illite", NaN);
    kaolinite = getCalibrationMean(statT, "Kaolinite", NaN);
    qz = getCalibrationMean(statT, "Quartz", 12);
    carbonate = getCalibrationMean(statT, ["Carbonate","Calcite"], 60);
    T = table(totalClay, illite, kaolinite, qz, carbonate, ...
        'VariableNames', {'ExternalClayMean_wt_pct','IlliteMean_wt_pct','KaoliniteMean_wt_pct','QuartzMean_wt_pct','CarbonateMean_wt_pct'});
end

function clay = getClayMeanForCalibration(statT, fallback)
    % Prefer total-clay measurements when available. Do not average total clay
    % with mineral subclasses; that dilutes the clay prior. If no total-clay
    % row exists, approximate from illite + kaolinite and cap to a reasonable
    % shale range.
    if any(statT.Group == "TotalClay")
        clay = getCalibrationMean(statT, "TotalClay", fallback);
    elseif any(statT.Group == "Clay")
        clay = getCalibrationMean(statT, "Clay", fallback);
    else
        ill = getCalibrationMean(statT, "Illite", NaN);
        kao = getCalibrationMean(statT, "Kaolinite", NaN);
        vals = [ill kao];
        vals = vals(isfinite(vals));
        if ~isempty(vals)
            clay = min(80, sum(vals));
        else
            clay = fallback;
        end
    end
end

function T = mechanicalCalibrationFactors()
    Parameter = ["Eagle Ford cores";"Calcite_mean_wt_pct";"Quartz_mean_wt_pct";"Porosity_min_pct";"Porosity_max_pct";"Permeability_min_microD";"Permeability_max_microD";"Pwave_max_m_per_s";"Swave_max_m_per_s";"Fracture_toughness_screening_min_MPa_sqrt_m";"Fracture_toughness_screening_max_MPa_sqrt_m"];
    Value = [24;81.44;11.68;5.3;9.79;0.006;12;6206;3285;0.6;4.1];
    Source = [repmat("Altawati_Emadi_Khalil_2021_Eagle_Ford_dynamic_elastic_properties",9,1); repmat("BGS_Nash_Point_shale_fracture_toughness_screening_range",2,1)];
    Note = [repmat("Used as mechanical context, not pixel-scale calibration",9,1); repmat("Generic shale toughness penalty range, not Eagle Ford sample-specific",2,1)];
    T = table(Parameter, Value, Source, Note);
end

function wm = weightedMean(mu, n)
    valid = isfinite(mu) & isfinite(n) & n > 0;
    if ~any(valid); wm = NaN; else; wm = sum(mu(valid).*n(valid)) / sum(n(valid)); end
end

function meanVal = getCalibrationMean(statT, groups, fallback)
    groups = string(groups);
    idx = false(height(statT), 1);
    for i = 1:numel(groups)
        idx = idx | statT.Group == groups(i);
    end
    if any(idx)
        meanVal = weightedMean(statT.Mean(idx), statT.N(idx));
    else
        meanVal = fallback;
    end
end

function params = deriveCalibrationParameters(statT, opts)
    quartz = getCalibrationMean(statT, "Quartz", 12);
    carbonate = getCalibrationMean(statT, ["Carbonate","Calcite"], 60);
    clay = getClayMeanForCalibration(statT, 30);
    toc = getCalibrationMean(statT, "TOC", 3);
    pyrite = getCalibrationMean(statT, "Pyrite", NaN);
    if ~isfinite(pyrite)
        pyrite = getCalibrationMean(statT, "PyriteFe", 2);
    end
    vro = getCalibrationMean(statT, "VRo", 0.55);

    params = struct();
    params.method = "Calibrated mineralogy-based BI_star and frackability screening";
    params.external_quartz_mean_wt_pct = quartz;
    params.external_carbonate_mean_wt_pct = carbonate;
    params.external_clay_mean_wt_pct = clay;
    params.external_TOC_mean_wt_pct = toc;
    params.external_pyrite_mean_wt_pct = pyrite;
    params.external_VRo_mean_pct = vro;
    params.clay_fraction_mean = clamp(clay / 100, 0.01, 0.95);
    params.om_fraction_mean = clamp((toc / 100) * opts.omPenaltyMultiplier, 0.0, 0.20);
    params.quartz_fraction_mean = clamp(quartz / 100, 0.0, 0.95);
    params.carbonate_fraction_mean = clamp(carbonate / 100, 0.0, 0.98);
    params.pyrite_fraction_mean = clamp(pyrite / 100, 0.0, 0.30);
    params.k_proxy_cap = opts.kProxyCap;
    params.BI_cal_formula = "(P_quartz + P_calcite) / (P_quartz + P_calcite + Clay_cal + OM_cal)";
    params.Clay_cal_formula = "external_clay_fraction_mean * capped(K_proxy / mean(K_proxy))";
    params.OM_cal_formula = "external_TOC_fraction_mean * omPenaltyMultiplier, spatially uniform; HI/OI ratios excluded";
    params.FSS_cal_formula = "100 * mean(BI_cal) * brittle_connectivity_index * mean_confidence * toughness_factor";
    params.toughness_factor_formula = "clamped(1 - clayPenalty*meanClay - omPenalty*meanOM - uncertaintyPenalty*meanUncertainty)";
    params.toughness_clay_penalty = opts.toughnessClayPenalty;
    params.toughness_om_penalty = opts.toughnessOMPenalty;
    params.toughness_uncertainty_penalty = opts.toughnessUncertaintyPenalty;
    params.min_toughness_factor = opts.minToughnessFactor;
    params.max_toughness_factor = opts.maxToughnessFactor;
    params.claim_boundary = "Screening indicator only; not a direct hydraulic fracture propagation prediction.";
    params.calibration_note = "v2 strict parser: true TOC wt-percent only; Rock-Eval HI/OI/g EOM denominators excluded from TOC mean.";
end

function list = makeMethodList(S1, S2, cvEFS1, transfer)
    list = struct([]);
    list(1).S = S1; list(1).R = cvEFS1.baseline; list(1).sampleName = 'EFS1'; list(1).scope = 'spatial_block_cv'; list(1).methodName = 'threshold_baseline';
    list(2).S = S1; list(2).R = cvEFS1.ml; list(2).sampleName = 'EFS1'; list(2).scope = 'spatial_block_cv'; list(2).methodName = string(cvEFS1.ml.methodName);
    list(3).S = S2; list(3).R = transfer.baseline; list(3).sampleName = 'EFS2'; list(3).scope = 'external_transfer_EFS1_to_EFS2'; list(3).methodName = 'threshold_baseline';
    list(4).S = S2; list(4).R = transfer.ml; list(4).sampleName = 'EFS2'; list(4).scope = 'external_transfer_EFS1_to_EFS2'; list(4).methodName = string(transfer.ml.methodName);
end

function T = computeBrittleGroupMetrics(S, R, sampleName, scope, methodName, opts)
    ref = (S.refP(:,1) + S.refP(:,2)) >= 0.5;
    pred = (R.P(:,1) + R.P(:,2)) >= opts.brittleProbThreshold;
    valid = isfinite(S.refLabel) & isfinite(R.predLabel(:));
    m = binaryMetrics(ref(valid), pred(valid));
    T = table(string(sampleName), string(scope), string(methodName), m.Accuracy, m.Precision, m.Recall, m.F1, m.Dice, m.IoU, ...
        mean(ref(valid)), mean(pred(valid)), abs(mean(ref(valid)) - mean(pred(valid))), ...
        'VariableNames', {'Sample','Scope','Method','Accuracy','Precision','Recall','F1','Dice','IoU','ReferenceBrittleFraction','PredictedBrittleFraction','BrittleFractionAbsError'});
end

function m = binaryMetrics(ref, pred)
    ref = logical(ref(:)); pred = logical(pred(:));
    tp = nnz(ref & pred); tn = nnz(~ref & ~pred); fp = nnz(~ref & pred); fn = nnz(ref & ~pred);
    m.Accuracy = safeDiv(tp + tn, tp + tn + fp + fn);
    m.Precision = safeDiv(tp, tp + fp);
    m.Recall = safeDiv(tp, tp + fn);
    m.F1 = safeDiv(2*m.Precision*m.Recall, m.Precision + m.Recall);
    m.Dice = safeDiv(2*tp, 2*tp + fp + fn);
    m.IoU = safeDiv(tp, tp + fp + fn);
end

function T = computeCalibratedBITable(S, R, cal, sampleName, scope, methodName)
    [refBIcal, ~, ~, ~] = computeCalibratedBI(S.refP, S.Kproxy, cal);
    [predBIcal, ~, ~, ~] = computeCalibratedBI(R.P, S.Kproxy, cal);
    valid = isfinite(refBIcal) & isfinite(predBIcal);
    d = predBIcal(valid) - refBIcal(valid);
    T = table(string(sampleName), string(scope), string(methodName), mean(refBIcal(valid)), mean(predBIcal(valid)), ...
        mean(abs(d)), rootMeanSquaredError(predBIcal(valid), refBIcal(valid)), safeCorr(refBIcal(valid), predBIcal(valid)), ...
        median(abs(d)), prctile(abs(d), 90), ...
        'VariableNames', {'Sample','Scope','Method','ReferenceMeanBIcal','PredictedMeanBIcal','MAE','RMSE','Correlation','MedianAbsError','P90AbsError'});
end

function T = computeUncertaintyErrorBins(S, R, sampleName, scope, methodName)
    err = double(R.predLabel(:) ~= S.refLabel(:));
    conf = R.confidence(:);
    valid = isfinite(err) & isfinite(conf);
    edges = [0 0.4 0.55 0.70 0.85 1.0001];
    labels = ["0-0.40";"0.40-0.55";"0.55-0.70";"0.70-0.85";"0.85-1.00"];
    T = table();
    for i = 1:numel(edges)-1
        idx = valid & conf >= edges(i) & conf < edges(i+1);
        if any(idx)
            row = table(string(sampleName), string(scope), string(methodName), labels(i), nnz(idx), mean(conf(idx)), mean(err(idx)), ...
                'VariableNames', {'Sample','Scope','Method','ConfidenceBin','N','MeanConfidence','ErrorRate'});
            T = appendTable(T, row);
        end
    end
end

function T = buildConfusionTable(S, R, sampleName, scope, methodName, classInfo)
    ref = S.refLabel(:); pred = R.predLabel(:);
    valid = isfinite(ref) & isfinite(pred) & ref > 0 & pred > 0;
    ids = classInfo.classIds;
    C = zeros(numel(ids));
    for i = 1:numel(ids)
        for j = 1:numel(ids)
            C(i,j) = nnz(ref(valid) == ids(i) & pred(valid) == ids(j));
        end
    end
    rows = table();
    for i = 1:numel(ids)
        rowSum = sum(C(i,:));
        for j = 1:numel(ids)
            rows = appendTable(rows, table(string(sampleName), string(scope), string(methodName), string(classInfo.classNames(i)), string(classInfo.classNames(j)), C(i,j), safeDiv(C(i,j), rowSum), ...
                'VariableNames', {'Sample','Scope','Method','ReferenceClass','PredictedClass','Count','RowNormalized'}));
        end
    end
    T = rows;
end

%% ------------------------------------------------------------------------
% Calibrated BI and frackability analysis
%% ------------------------------------------------------------------------
function [BIcal, clayCal, omCal, brittleProb] = computeCalibratedBI(P, Kproxy, cal)
    P = double(P);
    Kproxy = double(Kproxy(:));
    brittleProb = P(:,1) + P(:,2);
    kmean = mean(Kproxy(isfinite(Kproxy)), 'omitnan');
    if ~isfinite(kmean) || kmean <= eps; kmean = 1; end
    Krel = Kproxy ./ kmean;
    Krel = min(max(Krel, 0), cal.parameters.k_proxy_cap);
    clayCal = cal.parameters.clay_fraction_mean .* Krel;
    omCal = cal.parameters.om_fraction_mean .* ones(size(Kproxy));
    BIcal = brittleProb ./ (brittleProb + clayCal + omCal + eps);
    BIcal(~isfinite(BIcal)) = NaN;
end

function F = analyzeFrackability(S, R, cal, opts, sampleName, scope)
    [refBIcal, refClayCal, refOMCal, refBrittleProb] = computeCalibratedBI(S.refP, S.Kproxy, cal);
    [predBIcal, predClayCal, predOMCal, predBrittleProb] = computeCalibratedBI(R.P, S.Kproxy, cal);

    F = struct();
    F.sampleName = string(sampleName);
    F.scope = string(scope);
    F.S = S;
    F.R = R;
    F.refBIcal = refBIcal;
    F.predBIcal = predBIcal;
    F.refBIcalMap = vectorToMap(refBIcal', S.grid);
    F.predBIcalMap = vectorToMap(predBIcal', S.grid);
    F.BIcalErrorMap = vectorToMap(abs(predBIcal' - refBIcal'), S.grid);
    F.clayCal = predClayCal;
    F.omCal = predOMCal;
    F.clayCalMap = vectorToMap(predClayCal', S.grid);
    F.omCalMap = vectorToMap(predOMCal', S.grid);
    F.predBrittleProb = predBrittleProb;
    F.predBrittleProbMap = vectorToMap(predBrittleProb', S.grid);
    F.refBrittleProb = refBrittleProb;
    F.refBrittleProbMap = vectorToMap(refBrittleProb', S.grid);

    % Connectivity is computed on the most favorable brittle fabric, not on all
    % quartz+calcite pixels. This avoids saturated connectivity values when most
    % of the sample is brittle mineral.
    finiteBI = predBIcal(isfinite(predBIcal));
    if isempty(finiteBI)
        favorableBIThreshold = 0.75;
    else
        favorableBIThreshold = median(finiteBI, 'omitnan');
    end
    brittleMask = predBrittleProb >= opts.brittleProbThreshold & ...
        R.confidence(:) >= opts.confidenceThreshold & ...
        predBIcal(:) >= favorableBIThreshold;
    brittleMaskMap = vectorToMap(double(brittleMask'), S.grid) > 0;
    F.brittleMaskMap = brittleMaskMap;
    F.connectivity = computeConnectivityMetrics(brittleMaskMap, sampleName);
    F.connectivity.favorableBIThreshold = favorableBIThreshold;

    [zoneMap, zoneThresholds] = makeFrackabilityZoneMap(F.predBIcalMap, R.confidenceMap, S.KproxyMap, F.connectivity.largestComponentMap, opts);
    F.zoneMap = zoneMap;
    F.zoneThresholds = zoneThresholds;

    F.scoreTable = computeFrackabilityScoreTable(F, cal, opts);
    F.zoneSummary = computeZoneSummary(F.zoneMap, sampleName);
    F.connectivityTable = F.connectivity.table;
    F.biDistributionTable = computeBIDistributionTable(F, opts);
    F.uncertaintyTable = computeUncertaintySummaryTable(F, opts);
    F.sampleSummaryTable = computeSampleSummaryTable(F, cal, opts);
end

function M = vectorToMap(v, grid)
    M = nan(grid.ny, grid.nx);
    vv = double(v(:));
    M(grid.linearIndex) = vv;
end

function v = mapToVector(M, grid)
    v = M(grid.linearIndex);
    v = v(:);
end

function C = computeConnectivityMetrics(mask, sampleName)
    mask = logical(mask) & isfinite(double(mask));
    validPixels = numel(mask);
    brittlePixels = nnz(mask);

    if brittlePixels == 0
        largestMap = false(size(mask));
        numComponents = 0; largestPixels = 0; meanPatch = NaN;
    else
        CC = connectedComponents(mask);
        numComponents = CC.NumObjects;
        sizes = cellfun(@numel, CC.PixelIdxList);
        [largestPixels, imax] = max(sizes);
        largestMap = false(size(mask));
        largestMap(CC.PixelIdxList{imax}) = true;
        meanPatch = mean(sizes);
    end

    perimeterMap = mask & conv2(double(mask), ones(3), 'same') < 9;
    perimeterDensity = nnz(perimeterMap) / max(validPixels, 1);
    connectivityIndex = safeDiv(largestPixels, brittlePixels);
    largestComponentFractionTotal = safeDiv(largestPixels, validPixels);
    brittleFraction = safeDiv(brittlePixels, validPixels);
    [anisotropy, orientationDeg] = componentAnisotropy(largestMap);

    T = table(string(sampleName), validPixels, brittlePixels, brittleFraction, numComponents, largestPixels, ...
        connectivityIndex, largestComponentFractionTotal, meanPatch, perimeterDensity, anisotropy, orientationDeg, ...
        'VariableNames', {'Sample','TotalPixels','BrittlePixels','BrittleFraction','PatchCount','LargestPatchPixels','ConnectivityIndex','LargestPatchFractionTotal','MeanPatchSize','PerimeterDensity','OrientationAnisotropy','DominantOrientation_deg'});

    C = struct();
    C.table = T;
    C.largestComponentMap = largestMap;
    C.perimeterMap = perimeterMap;
    C.connectivityIndex = connectivityIndex;
    C.brittleFraction = brittleFraction;
    C.patchCount = numComponents;
    C.largestPatchPixels = largestPixels;
end

function CC = connectedComponents(mask)
    if exist('bwconncomp', 'file') == 2
        CC = bwconncomp(mask, 8);
        return;
    end
    % Fallback 8-connected component labeller.
    [ny, nx] = size(mask);
    visited = false(ny, nx);
    idxList = {};
    for lin = find(mask(:))'
        if visited(lin); continue; end
        q = lin;
        visited(lin) = true;
        comp = zeros(0,1);
        while ~isempty(q)
            p = q(end); q(end) = [];
            comp(end+1,1) = p; %#ok<AGROW>
            [r,c] = ind2sub([ny nx], p);
            for dr = -1:1
                for dc = -1:1
                    if dr == 0 && dc == 0; continue; end
                    rr = r + dr; cc = c + dc;
                    if rr < 1 || rr > ny || cc < 1 || cc > nx; continue; end
                    pp = sub2ind([ny nx], rr, cc);
                    if mask(pp) && ~visited(pp)
                        visited(pp) = true;
                        q(end+1,1) = pp; %#ok<AGROW>
                    end
                end
            end
        end
        idxList{end+1} = comp; %#ok<AGROW>
    end
    CC = struct('Connectivity', 8, 'ImageSize', size(mask), 'NumObjects', numel(idxList), 'PixelIdxList', {idxList});
end

function [anisotropy, orientationDeg] = componentAnisotropy(mask)
    [r,c] = find(mask);
    if numel(r) < 10
        anisotropy = NaN; orientationDeg = NaN; return;
    end
    X = [double(c(:)), double(r(:))];
    X = X - mean(X,1);
    C = cov(X);
    [V,D] = eig(C);
    d = diag(D);
    [dmax, imax] = max(d);
    dmin = min(d);
    anisotropy = safeDiv(dmax - dmin, dmax + dmin);
    v = V(:, imax);
    orientationDeg = atan2d(v(2), v(1));
end

function [zoneMap, thr] = makeFrackabilityZoneMap(BI, conf, Kproxy, largestComponentMap, opts)
    BIv = BI(isfinite(BI));
    Kv = Kproxy(isfinite(Kproxy));
    hiBI = prctile(BIv, opts.highBIPercentile);
    loBI = prctile(BIv, opts.lowBIPercentile);
    hiK = prctile(Kv, opts.highKPercentile);
    zoneMap = nan(size(BI));
    valid = isfinite(BI) & isfinite(conf);
    low = valid & (BI <= loBI | Kproxy >= hiK);
    fav = valid & BI >= hiBI & conf >= opts.confidenceThreshold & largestComponentMap;
    uncertain = valid & conf < opts.confidenceThreshold;
    moderate = valid & ~(low | fav | uncertain);
    zoneMap(low) = 1;
    zoneMap(moderate) = 2;
    zoneMap(fav) = 3;
    zoneMap(uncertain) = 4;
    thr = struct('HighBI', hiBI, 'LowBI', loBI, 'HighKproxy', hiK, 'ConfidenceThreshold', opts.confidenceThreshold);
end

function T = computeFrackabilityScoreTable(F, cal, opts)
    valid = isfinite(F.predBIcal) & isfinite(F.R.confidence(:));
    meanBIcal = mean(F.predBIcal(valid), 'omitnan');
    medianBIcal = median(F.predBIcal(valid), 'omitnan');
    meanConfidence = mean(F.R.confidence(valid), 'omitnan');
    meanUncertainty = 1 - meanConfidence;
    meanClay = mean(F.clayCal(valid), 'omitnan');
    meanOM = mean(F.omCal(valid), 'omitnan');
    toughnessFactor = computeToughnessFactor(meanClay, meanOM, meanUncertainty, opts);
    conn = F.connectivity.connectivityIndex;
    FSS = 100 * meanBIcal * conn * meanConfidence * toughnessFactor;
    interpretation = interpretScore(FSS);
    T = table(F.sampleName, meanBIcal, medianBIcal, F.connectivity.brittleFraction, conn, meanConfidence, meanUncertainty, meanClay, meanOM, toughnessFactor, FSS, string(interpretation), ...
        'VariableNames', {'Sample','MeanBIcal','MedianBIcal','BrittleFraction','ConnectivityIndex','MeanConfidence','MeanUncertainty','MeanClayCal','MeanOMCal','ToughnessFactor','FSS_cal','Interpretation'});
end

function tf = computeToughnessFactor(meanClay, meanOM, meanUncertainty, opts)
    tf = 1 - opts.toughnessClayPenalty*meanClay - opts.toughnessOMPenalty*meanOM - opts.toughnessUncertaintyPenalty*meanUncertainty;
    tf = clamp(tf, opts.minToughnessFactor, opts.maxToughnessFactor);
end

function txt = interpretScore(FSS)
    if FSS >= 70
        txt = 'favorable mineralogical frackability screening';
    elseif FSS >= 40
        txt = 'moderate mineralogical frackability screening';
    else
        txt = 'low-to-moderate mineralogical frackability screening';
    end
end

function T = computeZoneSummary(zoneMap, sampleName)
    codes = [1;2;3;4];
    names = ["Low/proxy-ductile";"Moderate";"High-confidence favorable";"Uncertain"];
    valid = isfinite(zoneMap);
    total = nnz(valid);
    T = table();
    for i = 1:numel(codes)
        n = nnz(zoneMap(valid) == codes(i));
        T = appendTable(T, table(string(sampleName), codes(i), names(i), n, safeDiv(n,total), ...
            'VariableNames', {'Sample','ZoneCode','ZoneName','Pixels','AreaFraction'}));
    end
end

function T = computeBIDistributionTable(F, opts)
    x = F.predBIcal(isfinite(F.predBIcal));
    hi = F.zoneThresholds.HighBI; lo = F.zoneThresholds.LowBI;
    T = table(F.sampleName, mean(x), median(x), std(x), prctile(x,10), prctile(x,25), prctile(x,75), prctile(x,90), mean(x >= hi), mean(x <= lo), ...
        'VariableNames', {'Sample','MeanBIcal','MedianBIcal','StdBIcal','P10','P25','P75','P90','HighBIcalAreaFraction','LowBIcalAreaFraction'});
end

function T = computeUncertaintySummaryTable(F, opts)
    conf = F.R.confidence(:);
    conf = conf(isfinite(conf));
    T = table(F.sampleName, mean(conf), median(conf), std(conf), mean(conf < opts.confidenceThreshold), prctile(conf,10), prctile(conf,90), ...
        'VariableNames', {'Sample','MeanConfidence','MedianConfidence','StdConfidence','UncertainAreaFraction','P10Confidence','P90Confidence'});
end

function T = computeSampleSummaryTable(F, cal, opts)
    score = F.scoreTable;
    zones = F.zoneSummary;
    favorable = zones.AreaFraction(zones.ZoneCode == 3);
    low = zones.AreaFraction(zones.ZoneCode == 1);
    uncertain = zones.AreaFraction(zones.ZoneCode == 4);
    T = table(F.sampleName, score.MeanBIcal, score.BrittleFraction, score.ConnectivityIndex, score.MeanConfidence, uncertain, favorable, low, score.FSS_cal, score.Interpretation, ...
        'VariableNames', {'Sample','MeanBIcal','BrittleFraction','ConnectivityIndex','MeanConfidence','UncertainAreaFraction','FavorableZoneFraction','LowZoneFraction','FSS_cal','Interpretation'});
end

%% ------------------------------------------------------------------------
% Publication figures
%% ------------------------------------------------------------------------
function plotWorkflowCorrected(outPath, opts)
    fig = newPubFigure(11, 4.8);
    axis off;
    stages = {{'DRP-258 elemental maps','As Ca Fe K Mn S Sr Ti'}, {'SMART reference maps','quartz calcite pyrite'}, {'Spatial validation','threshold vs ML'}, {'External calibration','XRD TOC kerogen elastic context'}, {'Calibrated BI and zones','BIcal connectivity uncertainty'}, {'Frackability report','score maps PDF ParaView'}};
    n = numel(stages);
    y = 0.52; w = 0.145; h = 0.25;
    for i = 1:n
        x = 0.035 + (i-1)*(0.93/n);
        annotation(fig,'rectangle',[x y w h],'LineWidth',1.4,'Color',[0.1 0.1 0.1],'FaceColor',[0.95 0.96 0.98]);
        annotation(fig,'textbox',[x+0.006 y+0.12 w-0.012 0.1],'String',stages{i}{1},'FontWeight','bold','FontSize',10,'HorizontalAlignment','center','EdgeColor','none');
        annotation(fig,'textbox',[x+0.006 y+0.03 w-0.012 0.08],'String',stages{i}{2},'FontSize',8.5,'HorizontalAlignment','center','EdgeColor','none');
        if i < n
            annotation(fig,'arrow',[x+w+0.003 x+w+0.028],[y+0.125 y+0.125],'LineWidth',1.4);
        end
    end
    annotation(fig,'textbox',[0.12 0.17 0.78 0.15], 'String', ...
        {'Output is a mineralogy-based frackability screening report, not a direct fracture-propagation prediction.', ...
        'The workflow integrates validation, calibration, connectivity, uncertainty, and 3D visualization.'}, ...
        'HorizontalAlignment','center','FontSize',10,'EdgeColor','none');
    savePubFigure(fig, outPath, opts);
end

function plotExternalCalibrationSummary(cal, outPath, opts)
    fig = newPubFigure(10.5, 6.2);
    tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
    params = cal.parameters;
    nexttile;
    labels = categorical({'Quartz','Carbonate','Clay','TOC','Pyrite'});
    labels = reordercats(labels, {'Quartz','Carbonate','Clay','TOC','Pyrite'});
    values = [params.external_quartz_mean_wt_pct, params.external_carbonate_mean_wt_pct, params.external_clay_mean_wt_pct, params.external_TOC_mean_wt_pct, params.external_pyrite_mean_wt_pct];
    bar(labels, values); ylabel('External mean (wt %)'); title('External Eagle Ford calibration'); grid on;
    ylim([0 max(70, max(values)*1.15)]);

    nexttile;
    vals = [params.clay_fraction_mean, params.om_fraction_mean, params.quartz_fraction_mean, params.carbonate_fraction_mean];
    labels2 = categorical({'Clay cal','OM cal','Quartz prior','Carbonate prior'});
    labels2 = reordercats(labels2, {'Clay cal','OM cal','Quartz prior','Carbonate prior'});
    bar(labels2, vals); ylabel('Fraction used'); title('Calibration factors in BIcal'); grid on; ylim([0 1]);

    nexttile;
    mech = cal.mechanicalFactors;
    keep = ismember(mech.Parameter, ["Calcite_mean_wt_pct","Quartz_mean_wt_pct","Porosity_min_pct","Porosity_max_pct"]);
    cats = categorical(cellstr(mech.Parameter(keep)));
    bar(cats, mech.Value(keep)); ylabel('Value'); title('Mechanical context'); grid on;
    xtickangle(20);

    nexttile;
    text(0.02,0.92,'Interpretation','FontWeight','bold','FontSize',12);
    text(0.02,0.76,sprintf('Clay prior: %.1f wt %%', params.external_clay_mean_wt_pct),'FontSize',10);
    text(0.02,0.62,sprintf('True TOC prior: %.2f wt %%', params.external_TOC_mean_wt_pct),'FontSize',10);
    text(0.02,0.48,sprintf('OM fraction penalty: %.3f', params.om_fraction_mean),'FontSize',10);
    text(0.02,0.34,'Rock-Eval HI/OI ratios are excluded from TOC mean.','FontSize',9);
    text(0.02,0.20,'BIcal remains a screening proxy, not a mechanical index.','FontSize',9);
    axis off;
    sgtitle('External calibration summary','FontWeight','bold');
    savePubFigure(fig, outPath, opts);
end

function plotBaseValidationFigure(S, baselineR, mlR, classInfo, outPath, opts, titleText)
    fig = newPubFigure(11, 7.5);
    tiledlayout(2,4,'TileSpacing','compact','Padding','compact');
    cmap = labelCmap();
    nexttile; imagesc(S.refLabelMap); axis image off; colormap(gca,cmap); caxis([1 3]); title('SMART reference');
    nexttile; imagesc(baselineR.predLabelMap); axis image off; colormap(gca,cmap); caxis([1 3]); title('Threshold baseline');
    nexttile; imagesc(mlR.predLabelMap); axis image off; colormap(gca,cmap); caxis([1 3]); title('ML prediction');
    nexttile; imagesc(mlR.errorMap); axis image off; colormap(gca,gray); title('ML error map');
    nexttile; imagesc(S.refBIMap); axis image off; colorbar; caxis([0 1]); title('Reference BI*');
    nexttile; imagesc(mlR.BIMap); axis image off; colorbar; caxis([0 1]); title('ML BI*');
    nexttile; imagesc(mlR.BIErrorMap); axis image off; colorbar; title('BI* absolute error');
    nexttile; imagesc(mlR.uncertaintyMap); axis image off; colorbar; caxis([0 1]); title('ML uncertainty');
    sgtitle(titleText, 'FontWeight','bold');
    savePubFigure(fig, outPath, opts);
end

function plotBrittleGroupValidation(T, outPath, opts)
    fig = newPubFigure(9.5, 5.8);
    tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
    nexttile;
    cats = categorical(compose('%s\n%s', T.Sample, T.Method));
    bar(cats, [T.F1 T.IoU]); grid on; ylim([0 1]); ylabel('Metric');
    title('Brittle-group segmentation'); legend({'F1','IoU'},'Location','southoutside','Orientation','horizontal');
    nexttile;
    bar(cats, [T.ReferenceBrittleFraction T.PredictedBrittleFraction]); grid on; ylim([0 1]); ylabel('Fraction');
    title('Reference vs predicted brittle fraction'); legend({'Reference','Predicted'},'Location','southoutside','Orientation','horizontal');
    savePubFigure(fig, outPath, opts);
end

function plotBIComparison(F1, F2, outPath, opts)
    fig = newPubFigure(11, 8.2);
    tiledlayout(2,4,'TileSpacing','compact','Padding','compact');
    Fs = {F1,F2};
    for i = 1:2
        F = Fs{i};
        nexttile; imagesc(F.refBIcalMap); axis image off; colorbar; caxis([0 1]); title(sprintf('%s reference BIcal', char(F.sampleName)));
        nexttile; imagesc(F.predBIcalMap); axis image off; colorbar; caxis([0 1]); title('Predicted BIcal');
        nexttile; imagesc(F.BIcalErrorMap); axis image off; colorbar; title('|error|');
        nexttile; histogram(F.predBIcal(isfinite(F.predBIcal)), 35); grid on; xlim([0 1]); title('BIcal distribution'); xlabel('BIcal'); ylabel('Pixels');
    end
    sgtitle('Calibrated BI* maps and distributions', 'FontWeight','bold');
    savePubFigure(fig, outPath, opts);
end

function plotUncertaintyErrorRelationship(T, outPath, opts)
    fig = newPubFigure(8.5, 5.6);
    hold on;
    samples = unique(T.Sample, 'stable');
    methods = unique(T.Method, 'stable');
    for s = 1:numel(samples)
        for m = 1:numel(methods)
            idx = T.Sample == samples(s) & T.Method == methods(m);
            if any(idx)
                plot(T.MeanConfidence(idx), T.ErrorRate(idx), '-o', 'LineWidth', 1.4, 'DisplayName', samples(s) + " " + methods(m));
            end
        end
    end
    grid on; xlabel('Mean confidence bin'); ylabel('Mineral-label error rate');
    title('Uncertainty validation: lower confidence should carry higher error');
    legend('Location','bestoutside');
    savePubFigure(fig, outPath, opts);
end

function plotConnectivityMaps(F1, F2, outPath, opts)
    fig = newPubFigure(11, 7.4);
    tiledlayout(2,4,'TileSpacing','compact','Padding','compact');
    Fs = {F1,F2};
    for i = 1:2
        F = Fs{i};
        nexttile; imagesc(F.predBrittleProbMap); axis image off; colorbar; caxis([0 1]); title(sprintf('%s brittle probability', char(F.sampleName)));
        nexttile; imagesc(F.brittleMaskMap); axis image off; colormap(gca,gray); title('High-confidence brittle mask');
        nexttile; imagesc(F.connectivity.largestComponentMap); axis image off; colormap(gca,gray); title('Largest connected brittle fabric');
        nexttile; imagesc(F.connectivity.perimeterMap); axis image off; colormap(gca,gray); title('Brittle perimeter');
    end
    sgtitle('Brittle-fabric connectivity analysis', 'FontWeight','bold');
    savePubFigure(fig, outPath, opts);
end

function plotFrackabilityZoneMaps(F1, F2, outPath, opts)
    fig = newPubFigure(11, 6.5);
    tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
    Fs = {F1,F2};
    for i = 1:2
        F = Fs{i};
        nexttile; imagesc(F.predBIcalMap); axis image off; colorbar; caxis([0 1]); title(sprintf('%s calibrated BI*', char(F.sampleName)));
        nexttile; imagesc(F.R.confidenceMap); axis image off; colorbar; caxis([0 1]); title('Confidence');
        nexttile; imagesc(F.zoneMap); axis image off; colormap(gca,zoneCmap()); caxis([1 4]); cb=colorbar; cb.Ticks=1:4; cb.TickLabels={'Low','Mod','Fav','Unc'}; title('Frackability zones');
    end
    sgtitle('Uncertainty-aware frackability zone maps', 'FontWeight','bold');
    savePubFigure(fig, outPath, opts);
end

function plotFrackabilityScoreSummary(scoreT, outPath, opts)
    fig = newPubFigure(9, 5.8);
    tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
    nexttile;
    bar(categorical(cellstr(scoreT.Sample)), scoreT.FSS_cal); grid on; ylim([0 100]); ylabel('FSScal');
    title('Calibrated frackability screening score');
    nexttile;
    X = [scoreT.MeanBIcal scoreT.ConnectivityIndex scoreT.MeanConfidence scoreT.ToughnessFactor];
    bar(categorical(cellstr(scoreT.Sample)), X); grid on; ylim([0 1]);
    legend({'Mean BIcal','Connectivity','Confidence','Toughness factor'},'Location','southoutside','Orientation','horizontal');
    title('Score components');
    savePubFigure(fig, outPath, opts);
end

function plotThreeDVisualizationPreview(F1, F2, outPath, opts)
    fig = newPubFigure(11, 5.8);
    tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
    Fs = {F1,F2};
    for i = 1:2
        F = Fs{i};
        nexttile;
        M = downsampleMap(F.predBIcalMap, 150);
        [X,Y] = meshgrid(1:size(M,2), 1:size(M,1));
        surf(X, Y, M, M, 'EdgeColor','none'); view(38,38); axis tight; colormap parula; colorbar; caxis([0 1]);
        title(sprintf('%s BIcal height surface preview', char(F.sampleName))); xlabel('x'); ylabel('y'); zlabel('BIcal');
    end
    sgtitle('3D visualization preview of 2D frackability indicators', 'FontWeight','bold');
    savePubFigure(fig, outPath, opts);
end

function fig = newPubFigure(w, h)
    fig = figure('Color','w','Units','inches','Position',[1 1 w h]);
    set(fig, 'Renderer', 'painters');
end

function savePubFigure(fig, outPath, opts)
    set(findall(fig,'-property','FontName'), 'FontName', 'Arial');
    set(findall(fig,'-property','FontSize'), 'FontSize', 10);
    [folder, name, ~] = fileparts(outPath);
    makeDir(folder);
    try
        exportgraphics(fig, outPath, 'Resolution', opts.figureDPI);
        exportgraphics(fig, fullfile(folder, [name '.pdf']), 'ContentType','vector');
    catch
        print(fig, outPath, '-dpng', sprintf('-r%d', opts.figureDPI));
        print(fig, fullfile(folder, [name '.pdf']), '-dpdf', '-painters');
    end
    close(fig);
end

function cmap = labelCmap()
    cmap = [0.12 0.45 0.70; 0.90 0.62 0.12; 0.65 0.18 0.16];
end

function cmap = zoneCmap()
    cmap = [0.62 0.62 0.62; 0.95 0.77 0.28; 0.20 0.60 0.35; 0.55 0.35 0.75];
end

%% ------------------------------------------------------------------------
% PDF reports
%% ------------------------------------------------------------------------
function createSampleReportPDF(F, cal, reportDir, opts)
    fig = newPubFigure(8.27, 11.69);
    tl = tiledlayout(5,2,'TileSpacing','compact','Padding','compact');
    title(tl, sprintf('Mineralogy-Based Frackability Screening Report: %s', char(F.sampleName)), 'FontWeight','bold', 'FontSize', 14);

    nexttile([1 2]); axis off;
    s = F.scoreTable;
    txt = sprintf(['Sample: %s\nMean BIcal: %.3f | Connectivity: %.3f | Confidence: %.3f | Toughness factor: %.3f | FSScal: %.1f\n' ...
        'Interpretation: %s\n' ...
        'Boundary: screening indicator only; not direct fracture-propagation prediction.'], ...
        char(F.sampleName), s.MeanBIcal, s.ConnectivityIndex, s.MeanConfidence, s.ToughnessFactor, s.FSS_cal, char(s.Interpretation));
    text(0.02,0.78,txt,'FontSize',10,'VerticalAlignment','top','Interpreter','none');

    nexttile; imagesc(F.predBIcalMap); axis image off; colorbar; caxis([0 1]); title('Calibrated BI*');
    nexttile; imagesc(F.zoneMap); axis image off; colormap(gca,zoneCmap()); caxis([1 4]); cb=colorbar; cb.Ticks=1:4; cb.TickLabels={'Low','Mod','Fav','Unc'}; title('Frackability zones');
    nexttile; imagesc(F.R.confidenceMap); axis image off; colorbar; caxis([0 1]); title('Classifier confidence');
    nexttile; imagesc(F.connectivity.largestComponentMap); axis image off; colormap(gca,gray); title('Largest connected brittle fabric');

    nexttile;
    zones = F.zoneSummary;
    bar(categorical(cellstr(zones.ZoneName)), zones.AreaFraction); ylim([0 1]); grid on; xtickangle(25); ylabel('Area fraction'); title('Zone summary');
    nexttile;
    vals = [s.MeanBIcal, s.ConnectivityIndex, s.MeanConfidence, s.ToughnessFactor];
    bar(categorical({'BIcal','Connect','Conf','Tough'}), vals); ylim([0 1]); grid on; title('Score components');

    nexttile([1 2]); axis off;
    interp = makeInterpretationParagraph(F, cal);
    text(0.02,0.85,interp,'FontSize',10,'VerticalAlignment','top','Interpreter','none');

    outPath = fullfile(reportDir, sprintf('frackability_report_%s.pdf', char(F.sampleName)));
    set(fig, 'PaperUnits','inches', 'PaperSize',[8.27 11.69], ...
        'PaperPosition',[0 0 8.27 11.69], 'PaperPositionMode','manual');
    try
        print(fig, outPath, '-dpdf', '-painters', '-fillpage');
    catch
        print(fig, outPath, '-dpdf', '-painters');
    end
    close(fig);
end

function createCombinedReportPDF(F1, F2, cal, reportDir, opts)
    fig = newPubFigure(11, 8.5);
    tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
    scoreT = appendTable(F1.scoreTable, F2.scoreTable);
    nexttile;
    bar(categorical(cellstr(scoreT.Sample)), scoreT.FSS_cal); ylim([0 100]); grid on; ylabel('FSScal'); title('Calibrated screening score');
    nexttile;
    bar(categorical(cellstr(scoreT.Sample)), [scoreT.MeanBIcal scoreT.ConnectivityIndex scoreT.MeanConfidence]); ylim([0 1]); grid on; legend({'BIcal','Connectivity','Confidence'},'Location','southoutside'); title('Score components');
    nexttile;
    text(0.02,0.9, sprintf('External clay prior: %.1f wt %%\nTrue TOC mean: %.2f wt %%\nOM penalty fraction: %.3f\nClaim: screening, not fracture prediction.', cal.parameters.external_clay_mean_wt_pct, cal.parameters.external_TOC_mean_wt_pct, cal.parameters.om_fraction_mean), 'FontSize',10,'VerticalAlignment','top'); axis off;
    nexttile; imagesc(F1.zoneMap); axis image off; colormap(gca,zoneCmap()); caxis([1 4]); title('EFS1 zones');
    nexttile; imagesc(F2.zoneMap); axis image off; colormap(gca,zoneCmap()); caxis([1 4]); title('EFS2 zones');
    nexttile; axis off; text(0.02,0.85, {'Recommended claim:', 'Validated and calibrated mineralogy-based', 'frackability screening workflow.', '', 'Do not claim direct fracture propagation.'}, 'FontSize',10, 'VerticalAlignment','top');
    sgtitle('Combined Calibrated Frackability Screening Summary', 'FontWeight','bold');
    outPath = fullfile(reportDir, 'frackability_report_combined_summary.pdf');
    set(fig, 'PaperUnits','inches', 'PaperSize',[11 8.5], ...
        'PaperPosition',[0 0 11 8.5], 'PaperPositionMode','manual');
    try
        print(fig, outPath, '-dpdf', '-painters', '-fillpage');
    catch
        print(fig, outPath, '-dpdf', '-painters');
    end
    close(fig);
end

function p = makeInterpretationParagraph(F, cal)
    s = F.scoreTable;
    p = sprintf(['Interpretation: %s has %s. Favorable zones are defined by high calibrated BI*, high confidence, and membership in connected brittle fabric. ' ...
        'Low/proxy-ductile zones are associated with low BI* or high K-clay proxy. Uncertain zones are excluded from confident interpretation. ' ...
        'The calibrated BI* uses external Eagle Ford clay and TOC/kerogen context, but it remains a mineralogical screening proxy and should be integrated with direct Young modulus, Poisson ratio, fracture toughness, stress state, and natural fracture data before stimulation design.'], ...
        char(F.sampleName), char(s.Interpretation));
end

%% ------------------------------------------------------------------------
% ParaView VTK exports
%% ------------------------------------------------------------------------
function exportParaViewProducts(F, vtkDir, opts)
    sample = char(F.sampleName);
    writeVTKSurface(fullfile(vtkDir, [sample '_BI_cal_surface.vtk']), F.predBIcalMap, F.zoneMap, 'frackability_zone', opts);
    writeVTKSurface(fullfile(vtkDir, [sample '_uncertainty_surface.vtk']), F.R.uncertaintyMap, F.R.confidenceMap, 'confidence', opts);
    writeVTKSurface(fullfile(vtkDir, [sample '_frackability_zone_surface.vtk']), F.zoneMap, F.predBIcalMap, 'BIcal', opts);
    writeVTKStructuredPoints(fullfile(vtkDir, [sample '_brittle_connectivity_surface.vtk']), double(F.connectivity.largestComponentMap), 'largest_connected_brittle_fabric', opts);
    layers = cat(3, normalizeForVolume(F.R.predLabelMap), F.predBIcalMap, F.R.uncertaintyMap, normalizeForVolume(F.zoneMap), double(F.connectivity.largestComponentMap));
    writeVTKVolume(fullfile(vtkDir, [sample '_stacked_report_volume.vtk']), layers, 'stacked_report_layers', opts);
end

function M = normalizeForVolume(M)
    M = double(M);
    v = M(isfinite(M));
    if isempty(v); return; end
    M = (M - min(v)) ./ (max(v) - min(v) + eps);
end

function writeVTKStructuredPoints(filename, M, scalarName, opts)
    M = downsampleMap(M, opts.vtkMaxDim);
    M(~isfinite(M)) = 0;
    [ny,nx] = size(M);
    fid = fopen(filename, 'w');
    fprintf(fid, '# vtk DataFile Version 3.0\n%s\nASCII\n', scalarName);
    fprintf(fid, 'DATASET STRUCTURED_POINTS\n');
    fprintf(fid, 'DIMENSIONS %d %d 1\n', nx, ny);
    fprintf(fid, 'ORIGIN 0 0 0\nSPACING 1 1 1\n');
    fprintf(fid, 'POINT_DATA %d\n', nx*ny);
    fprintf(fid, 'SCALARS %s float 1\nLOOKUP_TABLE default\n', scalarName);
    fprintf(fid, '%.6f\n', M');
    fclose(fid);
end

function writeVTKVolume(filename, V, scalarName, opts)
    [ny0,nx0,~] = size(V);
    scale = max([ny0 nx0]) / opts.vtkMaxDim;
    if scale > 1
        step = ceil(scale);
        V = V(1:step:end, 1:step:end, :);
    end
    V(~isfinite(V)) = 0;
    [ny,nx,nz] = size(V);
    fid = fopen(filename, 'w');
    fprintf(fid, '# vtk DataFile Version 3.0\n%s\nASCII\n', scalarName);
    fprintf(fid, 'DATASET STRUCTURED_POINTS\n');
    fprintf(fid, 'DIMENSIONS %d %d %d\n', nx, ny, nz);
    fprintf(fid, 'ORIGIN 0 0 0\nSPACING 1 1 1\n');
    fprintf(fid, 'POINT_DATA %d\n', nx*ny*nz);
    fprintf(fid, 'SCALARS %s float 1\nLOOKUP_TABLE default\n', scalarName);
    for k = 1:nz
        slice = V(:,:,k);
        fprintf(fid, '%.6f\n', slice');
    end
    fclose(fid);
end

function writeVTKSurface(filename, Z, scalarMap, scalarName, opts)
    Z = downsampleMap(Z, opts.vtkMaxDim);
    scalarMap = downsampleMap(scalarMap, opts.vtkMaxDim);
    Z(~isfinite(Z)) = 0;
    scalarMap(~isfinite(scalarMap)) = 0;
    [ny,nx] = size(Z);
    npts = nx*ny;
    ncells = (nx-1)*(ny-1);
    fid = fopen(filename, 'w');
    fprintf(fid, '# vtk DataFile Version 3.0\nBIcal surface\nASCII\n');
    fprintf(fid, 'DATASET POLYDATA\n');
    fprintf(fid, 'POINTS %d float\n', npts);
    for r = 1:ny
        for c = 1:nx
            fprintf(fid, '%f %f %f\n', c-1, r-1, Z(r,c));
        end
    end
    fprintf(fid, 'POLYGONS %d %d\n', ncells, ncells*5);
    for r = 1:ny-1
        for c = 1:nx-1
            p1 = (r-1)*nx + (c-1);
            p2 = p1 + 1;
            p3 = p1 + nx + 1;
            p4 = p1 + nx;
            fprintf(fid, '4 %d %d %d %d\n', p1, p2, p3, p4);
        end
    end
    fprintf(fid, 'POINT_DATA %d\n', npts);
    fprintf(fid, 'SCALARS %s float 1\nLOOKUP_TABLE default\n', scalarName);
    fprintf(fid, '%.6f\n', scalarMap');
    fclose(fid);
end

function M2 = downsampleMap(M, maxDim)
    M = double(M);
    [ny,nx] = size(M);
    scale = max([ny nx]) / maxDim;
    if scale <= 1
        M2 = M; return;
    end
    step = ceil(scale);
    M2 = M(1:step:end, 1:step:end);
end

%% ------------------------------------------------------------------------
% Review package and summary
%% ------------------------------------------------------------------------
function manifest = buildCalibratedManifest(rootDir, externalDir, outDir, cal, opts)
    manifest = struct();
    manifest.created = datestr(now);
    manifest.rootDir = rootDir;
    manifest.externalDir = externalDir;
    manifest.outDir = outDir;
    manifest.workflow = 'DRP258 calibrated mineralogy-based frackability screening';
    manifest.mainOutputs = {'calibrated_frackability_score.csv','frackability_zone_summary.csv','brittle_connectivity_metrics.csv','calibrated_BI_validation_metrics.csv','frackability_report_combined_summary.pdf'};
    manifest.calibrationParameters = cal.parameters;
    manifest.claimBoundary = 'Screening indicator only; not a direct hydraulic fracture prediction.';
    manifest.opts = opts;
end

function writeCalibratedReviewSummary(path, F1, F2, cal, opts)
    fid = fopen(path, 'w');
    fprintf(fid, 'DRP-258 calibrated frackability screening review summary\n');
    fprintf(fid, 'Created: %s\n\n', datestr(now));
    fprintf(fid, 'Scientific claim boundary:\n');
    fprintf(fid, 'This is a Mineralogy-Based Frackability Screening Report, not a hydraulic fracture propagation prediction.\n\n');
    for F = [F1 F2]
        s = F.scoreTable;
        fprintf(fid, '%s:\n', char(F.sampleName));
        fprintf(fid, '  Mean BIcal:          %.4f\n', s.MeanBIcal);
        fprintf(fid, '  Connectivity index:  %.4f\n', s.ConnectivityIndex);
        fprintf(fid, '  Mean confidence:     %.4f\n', s.MeanConfidence);
        fprintf(fid, '  Toughness factor:    %.4f\n', s.ToughnessFactor);
        fprintf(fid, '  FSScal:              %.2f\n', s.FSS_cal);
        fprintf(fid, '  Interpretation:      %s\n\n', char(s.Interpretation));
    end
    fprintf(fid, 'External calibration:\n');
    fprintf(fid, '  External clay prior: %.2f wt pct\n', cal.parameters.external_clay_mean_wt_pct);
    fprintf(fid, '  True TOC mean:       %.2f wt pct\n', cal.parameters.external_TOC_mean_wt_pct);
    fprintf(fid, '  OM fraction penalty: %.4f\n', cal.parameters.om_fraction_mean);
    fclose(fid);
end

function writeJsonFile(path, s)
    txt = jsonencode(s, 'PrettyPrint', true);
    fid = fopen(path, 'w');
    fwrite(fid, txt, 'char');
    fclose(fid);
end

function reviewZipPath = makeCalibratedReviewPackage(outDir, reviewDir, opts)
    if exist(reviewDir, 'dir'); rmdir(reviewDir, 's'); end
    mkdir(reviewDir);
    copyPatterns = {'*.csv','*.txt','*.json','*.md'};
    for p = 1:numel(copyPatterns)
        files = dir(fullfile(outDir, '**', copyPatterns{p}));
        for k = 1:numel(files)
            src = fullfile(files(k).folder, files(k).name);
            if contains(src, reviewDir); continue; end
            rel = erase(string(files(k).folder), string(outDir));
            rel = strip(rel, filesep);
            if strlength(rel) == 0
                dstFolder = reviewDir;
            else
                dstFolder = fullfile(reviewDir, rel);
            end
            makeDir(dstFolder);
            copyfile(src, fullfile(dstFolder, files(k).name));
        end
    end

    % Copy final combined PDF and sample reports if present.
    pdfFiles = dir(fullfile(outDir, '05_frackability_reports', '*.pdf'));
    if ~isempty(pdfFiles)
        dst = fullfile(reviewDir, '05_frackability_reports'); makeDir(dst);
        for k = 1:numel(pdfFiles)
            copyfile(fullfile(pdfFiles(k).folder, pdfFiles(k).name), fullfile(dst, pdfFiles(k).name));
        end
    end

    % Add compressed PNG/JPEG figures.
    figDir = fullfile(outDir, '04_publication_figures');
    dstFig = fullfile(reviewDir, 'figures_compressed'); makeDir(dstFig);
    figFiles = dir(fullfile(figDir, '*.png'));
    for k = 1:numel(figFiles)
        src = fullfile(figFiles(k).folder, figFiles(k).name);
        try
            I = imread(src);
            maxWidth = 1800;
            if size(I,2) > maxWidth
                if exist('imresize','file') == 2
                    I = imresize(I, maxWidth / size(I,2));
                end
            end
            [~, name, ~] = fileparts(src);
            imwrite(I, fullfile(dstFig, [name '.jpg']), 'jpg', 'Quality', 85);
        catch ME
            warning('Could not compress figure %s: %s', src, ME.message);
        end
    end

    reviewZipPath = fullfile(outDir, '07_review_bundle', 'UPLOAD_TO_CHATGPT_CALIBRATED_FRACKABILITY_REVIEW.zip');
    if exist(reviewZipPath, 'file'); delete(reviewZipPath); end
    zip(reviewZipPath, reviewDir);
end
