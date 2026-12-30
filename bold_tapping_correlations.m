% Baseline BOLD-tapping correlation analysis (Spearman + permutation + BCa CI).
% 1. Set BEH_SOURCES (score_finger_tapping.py outputs), BOLD_SOURCES (SPM lvl1
%    folders), and ROI_MASKS (binary NIfTI cluster masks) below.
% 2. Set DESIGN_FILE or ACTIVE_PRE_DIR/SHAM_PRE_DIR for carryover or condition-labelled behavioral data.
% 3. Run this script in MATLAB (requires Statistics and Machine Learning Toolbox).

clearvars; clc;

% --- Paths and inputs -----------------------------------------------------
% Behavioral data: {session_name, path to score_finger_tapping.py output folder or run_summary.csv/.xlsx}
BEH_SOURCES = { ...
    'ses2', ''; ...
    'ses3', ''; ...
};
BEH_SESSION_RULES = {}; % optional for one shared run_summary.csv: {'*ses-2*', 'ses2'; '*ses-3*', 'ses3'}
                        % or condition labels: {'*pre_stim*', 'stim'; '*pre_sham*', 'sham'}

% BOLD data, in chronological order: {session_name, path to SPM level-1 folder containing con_*.nii files}
BOLD_SOURCES = { ...
    'ses2', ''; ...
    'ses3', ''; ...
};
CONTRAST_PATTERN = '*con_0001.nii*'; % wildcard for SPM contrast images

% Cluster / ROI masks: {display_name, path to binary NIfTI mask, tier ('primary' or 'secondary')}
ROI_MASKS = { ...
    'Cluster_1', '', 'primary';   ...
    'Cluster_2', '', 'primary';   ...
    'Cluster_3', '', 'secondary'; ...
    'Cluster_4', '', 'secondary'; ...
};

% Carryover check (Session 3 baseline: Session 2 active vs sham)
CARRYOVER_SESSION = 'ses3'; % session to test for carryover
DESIGN_FILE       = '';     % optional CSV/XLSX with columns: subject, ses2_condition ('stim'/'sham')
ACTIVE_PRE_DIR    = '';     % optional: SPM pre-stim folder (used to infer ses2_condition if DESIGN_FILE is empty)
SHAM_PRE_DIR      = '';     % optional: SPM pre-sham folder (used to infer ses2_condition if DESIGN_FILE is empty)
COND_ACTIVE       = 'stim';
COND_CONTROL      = 'sham';

% Output folder (empty = bold_tapping_correlations_output next to this script)
OUTPUT_DIR = '';

% --- Adjustable settings --------------------------------------------------
% Behavioral metrics from score_finger_tapping.py: {key, column_name, display_label}
BEH_METRICS = { ...
    'rt',    'mean_rt_s',                 'Reaction time (s)'; ...
    'seq',   'sequence_accuracy_percent', 'Sequence accuracy (%)'; ...
    'sound', 'sound_accuracy_percent',    'Sound-based accuracy (%)'; ...
};

INCLUDE_SUBJECTS = {};     % optional cellstr of subject IDs to keep (empty = all overlapping subjects)
EXCLUDE_SUBJECTS = {};     % optional cellstr of subject IDs to drop
SUBJECT_PREFIX   = '';     % optional prefix filter, e.g. 'C' (empty = no filter)

N_PERM   = 10000;          % permutations for two-sided Spearman p-value
N_BOOT   = 10000;          % resamples for BCa bootstrap 95% CI
ALPHA    = 0.05;           % significance level (CI = 1 - ALPHA)
RNG_SEED = 20261222;       % fixed seed for reproducible permutation/bootstrap

% --- Validate paths -------------------------------------------------------
scriptDir = fileparts(mfilename('fullpath'));
if strlength(string(scriptDir)) == 0
    scriptDir = pwd;
end
if strlength(string(OUTPUT_DIR)) == 0
    OUTPUT_DIR = fullfile(scriptDir, 'bold_tapping_correlations_output');
end
validate_config(BEH_SOURCES, BOLD_SOURCES, ROI_MASKS);
[behSources, conditionBeh] = prepare_behavioral_sources(BEH_SOURCES, BEH_SESSION_RULES, BOLD_SOURCES, ...
    COND_ACTIVE, COND_CONTROL, DESIGN_FILE, ACTIVE_PRE_DIR, SHAM_PRE_DIR);

if ~isfolder(OUTPUT_DIR)
    mkdir(OUTPUT_DIR);
end

% --- 1. Load behavioral data from score_finger_tapping.py outputs ---------
behLong = load_behavioral_sources(behSources, BEH_SESSION_RULES, BEH_METRICS);

% --- 2. Extract mean BOLD contrast per ROI mask from SPM level-1 NIfTIs ---
[boldLong, maskInfo] = load_bold_sources(BOLD_SOURCES, CONTRAST_PATTERN, ROI_MASKS);

% --- 3. Merge sessions and filter subjects --------------------------------
allVars = [string(ROI_MASKS(:,1))', string(BEH_METRICS(:,1))'];
allLabels = containers.Map('KeyType', 'char', 'ValueType', 'char');
for k = 1:size(ROI_MASKS, 1)
    allLabels(char(ROI_MASKS{k,1})) = sprintf('%s (%d vox)', char(ROI_MASKS{k,1}), maskInfo.nvox(k));
end
for k = 1:size(BEH_METRICS, 1)
    allLabels(char(BEH_METRICS{k,1})) = char(BEH_METRICS{k,3});
end

condMap = containers.Map('KeyType', 'char', 'ValueType', 'char');
if conditionBeh
    mapSubs = intersect(unique(boldLong.subject), unique(behLong.subject));
    mapSubs = filter_subjects(table(reshape(mapSubs, [], 1), 'VariableNames', {'subject'}), ...
        INCLUDE_SUBJECTS, EXCLUDE_SUBJECTS, SUBJECT_PREFIX);
    mapSubs = mapSubs.subject;
    condMap = resolve_ses2_condition(mapSubs, DESIGN_FILE, BOLD_SOURCES, CONTRAST_PATTERN, ...
        ACTIVE_PRE_DIR, SHAM_PRE_DIR, COND_ACTIVE, COND_CONTROL);
    behLong = remap_behavioral_conditions(behLong, mapSubs, condMap, BOLD_SOURCES, ...
        COND_ACTIVE, COND_CONTROL, BEH_METRICS);
end
mergedLong = merge_long_tables(boldLong, behLong, allVars);
mergedLong = filter_subjects(mergedLong, INCLUDE_SUBJECTS, EXCLUDE_SUBJECTS, SUBJECT_PREFIX);

subjects = unique(mergedLong.subject, 'stable');
sessions = string(BOLD_SOURCES(:,1));
if isempty(subjects)
    error('No overlapping subjects found between BOLD_SOURCES and BEH_SOURCES.');
end

% Average baseline values across available sessions per participant
meanTbl = compute_participant_means(mergedLong, subjects, allVars);

% --- 4. Carryover check on CARRYOVER_SESSION baseline ---------------------
if ~conditionBeh
    condMap = resolve_ses2_condition(subjects, DESIGN_FILE, BOLD_SOURCES, CONTRAST_PATTERN, ...
        ACTIVE_PRE_DIR, SHAM_PRE_DIR, COND_ACTIVE, COND_CONTROL);
end
carryTbl = run_carryover_tests(mergedLong, CARRYOVER_SESSION, condMap, allVars, allLabels, ...
    COND_ACTIVE, COND_CONTROL);

% --- 5. Baseline BOLD-behavior correlations -------------------------------
rng(RNG_SEED, 'twister');
[corrTbl, looTbl] = run_correlations(meanTbl, ROI_MASKS, BEH_METRICS, allLabels, ...
    N_PERM, N_BOOT, ALPHA);

% --- 6. Print report and save outputs -------------------------------------
reportText = format_report(subjects, sessions, mergedLong, meanTbl, maskInfo, ...
    carryTbl, corrTbl, looTbl, CARRYOVER_SESSION, COND_ACTIVE, COND_CONTROL, ...
    N_PERM, N_BOOT, ALPHA, RNG_SEED);

fprintf('%s', reportText);

fid = fopen(fullfile(OUTPUT_DIR, 'bold_tapping_correlations_report.txt'), 'w');
if fid ~= -1
    fprintf(fid, '%s', reportText);
    fclose(fid);
end

writetable(meanTbl,  fullfile(OUTPUT_DIR, 'participant_baseline_means.csv'));
writetable(corrTbl,  fullfile(OUTPUT_DIR, 'correlation_results.csv'));
writetable(looTbl,   fullfile(OUTPUT_DIR, 'loo_details.csv'));
if ~isempty(carryTbl)
    writetable(carryTbl, fullfile(OUTPUT_DIR, 'carryover_tests.csv'));
end

fprintf('\nSaved outputs to: %s\n', OUTPUT_DIR);

% =========================================================================
% Helper functions
% =========================================================================

function validate_config(behSources, boldSources, roiMasks)
    for i = 1:size(behSources, 1)
        if strlength(string(behSources{i,2})) == 0
            error('Set BEH_SOURCES{%d,2} to a score_finger_tapping.py folder or run_summary.csv/.xlsx.', i);
        end
    end
    for i = 1:size(boldSources, 1)
        if strlength(string(boldSources{i,2})) == 0
            error('Set BOLD_SOURCES{%d,2} to an SPM level-1 folder containing contrast NIfTI files.', i);
        end
    end
    for i = 1:size(roiMasks, 1)
        if strlength(string(roiMasks{i,2})) == 0
            error('Set ROI_MASKS{%d,2} to a binary NIfTI mask file.', i);
        end
        if ~isfile(roiMasks{i,2})
            error('ROI mask not found: %s', roiMasks{i,2});
        end
    end
end

function [sources, hasCond] = prepare_behavioral_sources(sources, rules, boldSources, ...
        condActive, condControl, designFile, activeDir, shamDir)
    chrono = reshape(string(boldSources(:,1)), 1, []);
    conds = [string(condActive), string(condControl)];
    conds = conds(~ismember(conds, chrono));   % labels matching BOLD_SOURCES are chronological
    srcLabels = reshape(string(sources(:,1)), 1, []);
    ruleLabels = strings(1, 0);
    if ~isempty(rules)
        ruleLabels = reshape(string(rules(:,2)), 1, []);
    end
    hasCond = any(ismember([srcLabels, ruleLabels], conds));
    if ~hasCond
        return;
    end

    if strlength(string(designFile)) == 0
        if strlength(string(activeDir)) == 0 || strlength(string(shamDir)) == 0
            error(['Condition-labelled behavioral data (%s) need the condition of the first baseline session. ' ...
                'Set DESIGN_FILE (columns: subject, ses2_condition) or set both ACTIVE_PRE_DIR and ' ...
                'SHAM_PRE_DIR to map condition labels to chronological sessions.'], strjoin(cellstr(conds), ', '));
        end
        for p = {activeDir, shamDir}
            if ~isfolder(p{1})
                error(['Condition folder not found: %s. Set DESIGN_FILE or set both ACTIVE_PRE_DIR and ' ...
                    'SHAM_PRE_DIR to existing folders to map condition labels to chronological sessions.'], char(p{1}));
            end
        end
    end
    if size(boldSources, 1) ~= 2
        error('Condition-labelled behavioral data require exactly two chronological rows in BOLD_SOURCES.');
    end

    % A shared scored folder can be read under either chronological or condition labels
    if ~isempty(rules)
        expanded = cell(0, 2);
        readCond = conds(ismember(conds, ruleLabels));
        for i = 1:size(sources, 1)
            lab = string(sources{i,1});
            keepLabels = lab(ismember(lab, ruleLabels) & ~ismember(lab, conds));
            for k = 1:numel(keepLabels)
                expanded(end+1, :) = {char(keepLabels(k)), sources{i,2}}; %#ok<AGROW>
            end
            seen = strings(1, 0);
            for j = 1:i-1
                seen(end+1) = string(sources{j,2}); %#ok<AGROW>
            end
            if ~any(seen == string(sources{i,2}))
                for k = 1:numel(readCond)
                    expanded(end+1, :) = {char(readCond(k)), sources{i,2}}; %#ok<AGROW>
                end
            end
        end
        sources = expanded;
    end
end

function T = remap_behavioral_conditions(T, subjects, condMap, boldSources, condActive, condControl, behMetrics)
    chrono = reshape(string(boldSources(:,1)), 1, []);
    conds = [string(condActive), string(condControl)];
    conds = conds(~ismember(conds, chrono));
    isCond = ismember(T.session, conds);
    % Participants without BOLD data are not analyzed
    drop = isCond & ~ismember(T.subject, subjects);
    for r = reshape(find(isCond & ~drop), 1, [])
        sub = char(T.subject(r));
        if ~isKey(condMap, sub)
            error(['Could not determine the condition of the first baseline session for participant %s. ' ...
                'Add this participant to DESIGN_FILE (columns: subject, ses2_condition) or check ' ...
                'ACTIVE_PRE_DIR and SHAM_PRE_DIR.'], sub);
        end
        if T.session(r) == string(condMap(sub))
            T.session(r) = chrono(1);
        else
            T.session(r) = chrono(2);
        end
    end
    T = T(~drop, :);
    T = aggregate_duplicates(T, string(behMetrics(:,1))');
end

function behLong = load_behavioral_sources(behSources, sessionRules, behMetrics)
    rows = {};
    for i = 1:size(behSources, 1)
        sesName = string(behSources{i,1});
        srcPath = char(behSources{i,2});
        tblFile = resolve_behavioral_file(srcPath);
        T = readtable(tblFile, 'VariableNamingRule', 'preserve');

        idCol = find_column(T, {'run_id', 'subject', 'sub', 'participant_id', 'id'});
        if isempty(idCol)
            error('No run_id/subject column found in %s', tblFile);
        end
        rawIds = string(T.(idCol));

        metricCols = cell(1, size(behMetrics, 1));
        for m = 1:size(behMetrics, 1)
            colName = find_column(T, {behMetrics{m,2}, behMetrics{m,1}});
            if isempty(colName)
                error('Column "%s" not found in %s', behMetrics{m,2}, tblFile);
            end
            metricCols{m} = colName;
        end

        for r = 1:height(T)
            rid = strtrim(rawIds(r));
            if strlength(rid) == 0 || ismissing(rid)
                continue;
            end
            if ~isempty(sessionRules)
                matchedSes = match_rules(rid, sessionRules);
                if strlength(matchedSes) == 0 || matchedSes ~= sesName
                    continue;
                end
            end
            subId = parse_subject_id(rid);
            vals = nan(1, size(behMetrics, 1));
            for m = 1:size(behMetrics, 1)
                vals(m) = to_double(T.(metricCols{m})(r));
            end
            rows(end+1, :) = [{subId, sesName}, num2cell(vals)]; %#ok<AGROW>
        end
    end

    if isempty(rows)
        error('No behavioral rows loaded. Check BEH_SOURCES and BEH_SESSION_RULES.');
    end

    colNames = ['subject', 'session', cellstr(string(behMetrics(:,1))')];
    behLong = cell2table(rows, 'VariableNames', colNames);
    behLong.subject = string(behLong.subject);
    behLong.session = string(behLong.session);
    for m = 1:size(behMetrics, 1)
        behLong.(behMetrics{m,1}) = double(behLong.(behMetrics{m,1}));
    end

    % If multiple rows exist per subject x session, average them
    behLong = aggregate_duplicates(behLong, string(behMetrics(:,1))');
end

function tblFile = resolve_behavioral_file(srcPath)
    if isfile(srcPath)
        tblFile = srcPath;
        return;
    end
    if isfolder(srcPath)
        cands = {fullfile(srcPath, 'run_summary.csv'), fullfile(srcPath, 'run_summary.xlsx')};
        for c = 1:numel(cands)
            if isfile(cands{c})
                tblFile = cands{c};
                return;
            end
        end
    end
    error('Behavioral file not found (expected run_summary.csv/.xlsx): %s', srcPath);
end

function [boldLong, maskInfo] = load_bold_sources(boldSources, conPattern, roiMasks)
    nMasks = size(roiMasks, 1);
    maskVols = cell(1, nMasks);
    maskInfos = cell(1, nMasks);
    maskNvox = zeros(1, nMasks);
    for k = 1:nMasks
        maskInfos{k} = niftiinfo(roiMasks{k,2});
        maskVols{k} = double(niftiread(maskInfos{k})) > 0;
        maskNvox(k) = nnz(maskVols{k});
        if maskNvox(k) == 0
            error('ROI mask has zero positive voxels: %s', roiMasks{k,2});
        end
    end

    resampledCache = containers.Map('KeyType', 'char', 'ValueType', 'any');
    rows = {};
    for i = 1:size(boldSources, 1)
        sesName = string(boldSources{i,1});
        sesDir = char(boldSources{i,2});
        if ~isfolder(sesDir)
            error('BOLD folder not found: %s', sesDir);
        end
        d = dir(fullfile(sesDir, conPattern));
        d = d(~[d.isdir]);
        if isempty(d)
            error('No contrast files matching "%s" in %s', conPattern, sesDir);
        end

        for f = 1:numel(d)
            fp = fullfile(d(f).folder, d(f).name);
            subId = parse_subject_id(string(d(f).name));
            cInfo = niftiinfo(fp);
            cVol = double(niftiread(cInfo));

            gridKey = sprintf('%s_%s', mat2str(size(cVol)), mat2str(round(cInfo.Transform.T(:)', 4)));
            if ~isKey(resampledCache, gridKey)
                mGrid = cell(1, nMasks);
                for k = 1:nMasks
                    mGrid{k} = align_mask_to_volume(maskVols{k}, maskInfos{k}, size(cVol), cInfo);
                end
                resampledCache(gridKey) = mGrid;
            end
            mGrid = resampledCache(gridKey);

            vals = nan(1, nMasks);
            for k = 1:nMasks
                x = cVol(mGrid{k});
                x = x(~isnan(x));
                if ~isempty(x)
                    vals(k) = mean(x);
                end
            end
            rows(end+1, :) = [{subId, sesName}, num2cell(vals)]; %#ok<AGROW>
        end
    end

    colNames = ['subject', 'session', cellstr(string(roiMasks(:,1))')];
    boldLong = cell2table(rows, 'VariableNames', colNames);
    boldLong.subject = string(boldLong.subject);
    boldLong.session = string(boldLong.session);
    for k = 1:nMasks
        boldLong.(roiMasks{k,1}) = double(boldLong.(roiMasks{k,1}));
    end
    boldLong = aggregate_duplicates(boldLong, string(roiMasks(:,1))');

    maskInfo.names = string(roiMasks(:,1));
    maskInfo.tiers = string(roiMasks(:,3));
    maskInfo.nvox  = maskNvox;
end

function maskAligned = align_mask_to_volume(maskVol, maskInfo, targetSize, targetInfo)
    if isequal(size(maskVol), targetSize)
        maskAligned = maskVol;
        return;
    end
    % Nearest-neighbor world-space resampling via NIfTI affine transforms
    [ii, jj, kk] = ndgrid(0:targetSize(1)-1, 0:targetSize(2)-1, 0:targetSize(3)-1);
    M = targetInfo.Transform.T / maskInfo.Transform.T;
    coords = [ii(:), jj(:), kk(:), ones(numel(ii), 1)] * M;
    mi = round(coords(:,1)) + 1;
    mj = round(coords(:,2)) + 1;
    mk = round(coords(:,3)) + 1;
    msz = size(maskVol);
    inBounds = mi >= 1 & mi <= msz(1) & mj >= 1 & mj <= msz(2) & mk >= 1 & mk <= msz(3);
    maskAligned = false(targetSize);
    linIdx = sub2ind(msz, mi(inBounds), mj(inBounds), mk(inBounds));
    maskAligned(inBounds) = maskVol(linIdx);
end

function merged = merge_long_tables(boldLong, behLong, allVars)
    % Outer join on (subject, session) keeping subjects present in both tables
    commonSubs = intersect(unique(boldLong.subject), unique(behLong.subject));
    boldSub = boldLong(ismember(boldLong.subject, commonSubs), :);
    behSub  = behLong(ismember(behLong.subject, commonSubs), :);
    merged  = outerjoin(boldSub, behSub, 'Keys', {'subject', 'session'}, ...
        'MergeKeys', true, 'Type', 'full');
    merged = sortrows(merged, {'subject', 'session'});
    for v = 1:numel(allVars)
        if ~ismember(allVars(v), string(merged.Properties.VariableNames))
            merged.(allVars(v)) = nan(height(merged), 1);
        end
    end
end

function T = filter_subjects(T, incSubs, excSubs, prefix)
    if strlength(string(prefix)) > 0
        T = T(startsWith(T.subject, string(prefix)), :);
    end
    if ~isempty(incSubs)
        incNorm = arrayfun(@parse_subject_id, string(incSubs));
        T = T(ismember(T.subject, incNorm), :);
    end
    if ~isempty(excSubs)
        excNorm = arrayfun(@parse_subject_id, string(excSubs));
        T = T(~ismember(T.subject, excNorm), :);
    end
end

function meanTbl = compute_participant_means(longTbl, subjects, allVars)
    nSub = numel(subjects);
    nVar = numel(allVars);
    mat = nan(nSub, nVar);
    nSes = zeros(nSub, 1);
    for i = 1:nSub
        subRows = longTbl(longTbl.subject == subjects(i), :);
        nSes(i) = height(subRows);
        for v = 1:nVar
            vals = subRows.(allVars(v));
            vals = vals(~isnan(vals));
            if ~isempty(vals)
                mat(i, v) = mean(vals);
            end
        end
    end
    meanTbl = table(subjects, nSes, 'VariableNames', {'subject', 'n_sessions'});
    for v = 1:nVar
        meanTbl.(allVars(v)) = mat(:, v);
    end
end

function condMap = resolve_ses2_condition(subjects, designFile, boldSources, conPattern, ...
        activePreDir, shamPreDir, condActive, condControl)
    condMap = containers.Map('KeyType', 'char', 'ValueType', 'char');

    % Option A: explicit design table
    if strlength(string(designFile)) > 0
        if ~isfile(designFile)
            error('DESIGN_FILE not found: %s', designFile);
        end
        D = readtable(designFile, 'VariableNamingRule', 'preserve');
        subCol = find_column(D, {'subject', 'sub', 'participant_id', 'id'});
        cndCol = find_column(D, {'ses2_condition', 'condition_ses2', 'session2_condition', 'sequence', 'condition'});
        if isempty(subCol) || isempty(cndCol)
            error('DESIGN_FILE must contain subject and ses2_condition columns.');
        end
        for r = 1:height(D)
            s = parse_subject_id(string(D.(subCol)(r)));
            c = lower(strtrim(string(D.(cndCol)(r))));
            if startsWith(c, lower(string(condActive))) || contains(c, "stim-first")
                condMap(char(s)) = char(condActive);
            elseif startsWith(c, lower(string(condControl))) || contains(c, "sham-first")
                condMap(char(s)) = char(condControl);
            end
        end
        return;
    end

    % Option B: infer from chronological ses2 folder vs condition-sorted pre-stim / pre-sham folders
    if strlength(string(activePreDir)) > 0 && strlength(string(shamPreDir)) > 0 && ...
            isfolder(activePreDir) && isfolder(shamPreDir)
        ses2Dir = char(boldSources{1,2});
        for i = 1:numel(subjects)
            s = subjects(i);
            fSes2 = find_subject_nifti(ses2Dir, conPattern, s);
            if isempty(fSes2), continue; end
            vSes2 = double(niftiread(fSes2));

            fAct  = find_subject_nifti(activePreDir, conPattern, s);
            fSham = find_subject_nifti(shamPreDir, conPattern, s);
            dAct  = inf;
            dSham = inf;
            if ~isempty(fAct)
                vAct = double(niftiread(fAct));
                if isequal(size(vAct), size(vSes2))
                    mask = ~isnan(vSes2) & ~isnan(vAct);
                    dAct = max(abs(vSes2(mask) - vAct(mask)));
                end
            end
            if ~isempty(fSham)
                vSham = double(niftiread(fSham));
                if isequal(size(vSham), size(vSes2))
                    mask = ~isnan(vSes2) & ~isnan(vSham);
                    dSham = max(abs(vSes2(mask) - vSham(mask)));
                end
            end
            if dAct < 1e-6 && dAct < dSham
                condMap(char(s)) = char(condActive);
            elseif dSham < 1e-6 && dSham < dAct
                condMap(char(s)) = char(condControl);
            end
        end
    end
end

function carryTbl = run_carryover_tests(longTbl, carrySession, condMap, allVars, allLabels, ...
        condActive, condControl)
    if isempty(condMap) || condMap.Count == 0
        carryTbl = table();
        return;
    end
    sesTbl = longTbl(longTbl.session == string(carrySession), :);
    if isempty(sesTbl)
        carryTbl = table();
        return;
    end

    condCol = strings(height(sesTbl), 1);
    for r = 1:height(sesTbl)
        s = char(sesTbl.subject(r));
        if isKey(condMap, s)
            condCol(r) = string(condMap(s));
        end
    end

    rows = {};
    for v = 1:numel(allVars)
        vName = char(allVars(v));
        xAct  = sesTbl.(vName)(condCol == string(condActive));
        xSham = sesTbl.(vName)(condCol == string(condControl));
        xAct  = xAct(~isnan(xAct));
        xSham = xSham(~isnan(xSham));
        nAct  = numel(xAct);
        nSham = numel(xSham);
        if nAct < 2 || nSham < 2
            continue;
        end
        [pMW, ~, stMW] = ranksum(xAct, xSham, 'method', 'exact');
        uStat = stMW.ranksum - nAct * (nAct + 1) / 2;
        [~, pWelch, ~, stW] = ttest2(xAct, xSham, 'Vartype', 'unequal');

        rows(end+1, :) = { ...
            string(vName), string(allLabels(vName)), nAct, nSham, ...
            mean(xAct), std(xAct), median(xAct), iqr(xAct), ...
            mean(xSham), std(xSham), median(xSham), iqr(xSham), ...
            uStat, pMW, stW.tstat, stW.df, pWelch ...
        }; %#ok<AGROW>
    end

    if isempty(rows)
        carryTbl = table();
        return;
    end
    carryTbl = cell2table(rows, 'VariableNames', { ...
        'variable', 'label', 'n_active', 'n_sham', ...
        'mean_active', 'sd_active', 'median_active', 'iqr_active', ...
        'mean_sham', 'sd_sham', 'median_sham', 'iqr_sham', ...
        'mw_U', 'mw_p', 'welch_t', 'welch_df', 'welch_p'});
end

function [corrTbl, looTbl] = run_correlations(meanTbl, roiMasks, behMetrics, allLabels, ...
        nPerm, nBoot, alpha)
    rows = {};
    looRows = {};
    zq = norminv([alpha / 2, 1 - alpha / 2]);

    for c = 1:size(roiMasks, 1)
        cKey  = char(roiMasks{c,1});
        cTier = string(roiMasks{c,3});
        cLab  = string(allLabels(cKey));
        for b = 1:size(behMetrics, 1)
            bKey = char(behMetrics{b,1});
            bLab = string(allLabels(bKey));

            xAll = meanTbl.(cKey);
            yAll = meanTbl.(bKey);
            ok   = ~isnan(xAll) & ~isnan(yAll);
            x    = xAll(ok);
            y    = yAll(ok);
            subs = meanTbl.subject(ok);
            n    = numel(x);

            % Observed Spearman rho
            rx = tiedrank(x);
            ry = tiedrank(y);
            rhoObs = pearson_vec(rx, ry);

            % Vectorized two-sided permutation p-value
            permRhos = zeros(nPerm, 1);
            rxC = rx - mean(rx);
            rxNorm = sqrt(sum(rxC .^ 2));
            ryC = ry - mean(ry);
            ryNorm = sqrt(sum(ryC .^ 2));
            denom = rxNorm * ryNorm;
            if denom == 0
                pPerm = 1.0;
            else
                [~, P] = sort(rand(n, nPerm), 1);
                ryPerm = ryC(P);
                permRhos = (rxC' * ryPerm)' / denom;
                pPerm = (sum(abs(permRhos) >= abs(rhoObs) - 1e-12) + 1) / (nPerm + 1);
            end

            % BCa bootstrap 95% CI
            idx = randi(n, n, nBoot);
            bx = x(idx);
            by = y(idx);
            bs = spearman_cols(bx, by);
            bs = bs(~isnan(bs));

            % Jackknife (also serves as leave-one-out sensitivity analysis)
            jkRho = nan(n, 1);
            jkP   = nan(n, 1);
            for i = 1:n
                keep = true(n, 1);
                keep(i) = false;
                [jkRho(i), jkP(i)] = corr(x(keep), y(keep), 'Type', 'Spearman');
                looRows(end+1, :) = {cTier, cLab, bLab, subs(i), n - 1, jkRho(i), jkP(i)}; %#ok<AGROW>
            end

            if isempty(bs)
                ciLo = NaN;
                ciHi = NaN;
            else
                propLess = mean(bs < rhoObs) + 0.5 * mean(bs == rhoObs);
                propLess = min(max(propLess, 1 / (2 * numel(bs))), 1 - 1 / (2 * numel(bs)));
                z0 = norminv(propLess);
                d = mean(jkRho) - jkRho;
                d2 = sum(d .^ 2);
                if d2 > 0
                    a = sum(d .^ 3) / (6 * (d2 ^ 1.5));
                else
                    a = 0;
                end
                adj = normcdf(z0 + (z0 + zq) ./ (1 - a * (z0 + zq)));
                adj = min(max(adj, 0), 1);
                ci = quantile(bs, adj);
                ciLo = ci(1);
                ciHi = ci(2);
            end

            % Pearson robustness check (with Fisher-z 95% CI)
            [rPear, pPear] = corr(x, y, 'Type', 'Pearson');
            if n > 3 && abs(rPear) < 1
                zP = atanh(rPear);
                seP = 1 / sqrt(n - 3);
                pCiLo = tanh(zP + zq(1) * seP);
                pCiHi = tanh(zP + zq(2) * seP);
            else
                pCiLo = NaN;
                pCiHi = NaN;
            end

            [~, maxShiftIdx] = max(abs(jkRho - rhoObs));
            rows(end+1, :) = { ...
                cTier, string(cKey), cLab, string(bKey), bLab, n, ...
                rhoObs, ciLo, ciHi, pPerm, NaN, NaN, ...
                rPear, pCiLo, pCiHi, pPear, ...
                min(jkRho), max(jkRho), min(jkP), max(jkP), subs(maxShiftIdx) ...
            }; %#ok<AGROW>
        end
    end

    corrTbl = cell2table(rows, 'VariableNames', { ...
        'tier', 'cluster_key', 'cluster', 'metric_key', 'metric', 'n', ...
        'spearman_rho', 'bca_ci_lo', 'bca_ci_hi', 'p_perm', 'p_holm_primary', 'p_holm_all', ...
        'pearson_r', 'pearson_ci_lo', 'pearson_ci_hi', 'pearson_p', ...
        'loo_rho_min', 'loo_rho_max', 'loo_p_min', 'loo_p_max', 'loo_most_influential'});

    % Holm-Bonferroni adjustment: within primary family and across all tests
    isPrim = corrTbl.tier == "primary";
    if any(isPrim)
        corrTbl.p_holm_primary(isPrim) = holm_bonferroni(corrTbl.p_perm(isPrim));
    end
    corrTbl.p_holm_all = holm_bonferroni(corrTbl.p_perm);

    looTbl = cell2table(looRows, 'VariableNames', { ...
        'tier', 'cluster', 'metric', 'dropped_subject', 'n_remaining', 'spearman_rho', 'spearman_p_analytic'});
end

function r = pearson_vec(x, y)
    xc = x - mean(x);
    yc = y - mean(y);
    d = sqrt(sum(xc .^ 2) * sum(yc .^ 2));
    if d == 0
        r = NaN;
    else
        r = sum(xc .* yc) / d;
    end
end

function rs = spearman_cols(X, Y)
    % Column-wise Spearman correlation for bootstrap matrices (n x B)
    [n, B] = size(X);
    RX = tiedrank_cols(X);
    RY = tiedrank_cols(Y);
    RX = RX - mean(RX, 1);
    RY = RY - mean(RY, 1);
    num = sum(RX .* RY, 1);
    den = sqrt(sum(RX .^ 2, 1) .* sum(RY .^ 2, 1));
    rs = nan(B, 1);
    ok = den > 0;
    rs(ok) = (num(ok) ./ den(ok))';
    if n < 2
        rs(:) = NaN;
    end
end

function R = tiedrank_cols(M)
    % Fast column-wise average ranks (handles ties identically to tiedrank)
    [n, B] = size(M);
    [S, ord] = sort(M, 1);
    baseRanks = (1:n)';
    R = zeros(n, B);
    hasTies = any(diff(S, 1, 1) == 0, 1);

    % Columns without ties: assign 1..n directly
    noTieCols = find(~hasTies);
    if ~isempty(noTieCols)
        linIdx = ord(:, noTieCols) + (noTieCols - 1) * n;
        R(linIdx) = repmat(baseRanks, 1, numel(noTieCols));
    end

    % Columns with ties: use tiedrank per column
    tieCols = find(hasTies);
    for idx = 1:numel(tieCols)
        j = tieCols(idx);
        R(:, j) = tiedrank(M(:, j));
    end
end

function pAdj = holm_bonferroni(p)
    p = double(p(:));
    m = numel(p);
    [pSort, ord] = sort(p);
    adjSort = zeros(m, 1);
    for i = 1:m
        adjSort(i) = (m - i + 1) * pSort(i);
    end
    adjSort = cummax(adjSort);
    adjSort = min(adjSort, 1.0);
    pAdj = zeros(m, 1);
    pAdj(ord) = adjSort;
end

function T = aggregate_duplicates(T, numVars)
    keys = T.subject + "|" + T.session;
    [uKeys, ~, grp] = unique(keys, 'stable');
    if numel(uKeys) == height(T)
        return;
    end
    nG = numel(uKeys);
    parts = split(uKeys, "|");
    out = table(parts(:,1), parts(:,2), 'VariableNames', {'subject', 'session'});
    for v = 1:numel(numVars)
        vals = nan(nG, 1);
        col = T.(numVars(v));
        for g = 1:nG
            x = col(grp == g);
            x = x(~isnan(x));
            if ~isempty(x), vals(g) = mean(x); end
        end
        out.(numVars(v)) = vals;
    end
    T = out;
end

function colName = find_column(T, candidates)
    vars = string(T.Properties.VariableNames);
    varsLow = lower(vars);
    colName = '';
    for i = 1:numel(candidates)
        idx = find(varsLow == lower(string(candidates{i})), 1);
        if ~isempty(idx)
            colName = char(vars(idx));
            return;
        end
    end
end

function subId = parse_subject_id(rawStr)
    s = char(strtrim(string(rawStr)));
    tok = regexp(s, 'sub-([A-Za-z0-9]+)', 'tokens', 'once');
    if ~isempty(tok)
        subId = string(tok{1});
        return;
    end
    % Strip extension and take first underscore-delimited token
    [~, stem] = fileparts(s);
    if endsWith(stem, '.nii')
        stem = extractBefore(stem, strlength(stem) - 3);
    end
    parts = split(string(stem), '_');
    subId = parts(1);
end

function val = match_rules(strVal, rules)
    val = "";
    s = char(string(strVal));
    for i = 1:size(rules, 1)
        pat = ['^' regexptranslate('wildcard', char(rules{i,1})) '$'];
        if ~isempty(regexpi(s, pat, 'once'))
            val = string(rules{i,2});
            return;
        end
    end
end

function fp = find_subject_nifti(folderPath, conPattern, subId)
    fp = '';
    d = dir(fullfile(folderPath, conPattern));
    d = d(~[d.isdir]);
    for i = 1:numel(d)
        if parse_subject_id(string(d(i).name)) == subId
            fp = fullfile(d(i).folder, d(i).name);
            return;
        end
    end
end

function x = to_double(v)
    if isnumeric(v)
        x = double(v);
    elseif iscell(v)
        x = str2double(string(v{1}));
    else
        x = str2double(string(v));
    end
end

function txt = format_report(subjects, sessions, longTbl, meanTbl, maskInfo, ...
        carryTbl, corrTbl, ~, carrySession, condActive, condControl, ...
        nPerm, nBoot, alpha, seed)
    lines = {};
    lines{end+1} = '========================================================================';
    lines{end+1} = 'BASELINE BOLD-TAPPING CORRELATION REPORT';
    lines{end+1} = '========================================================================';
    lines{end+1} = sprintf('Participants included : n = %d (%s)', numel(subjects), strjoin(cellstr(subjects), ', '));
    lines{end+1} = sprintf('Baseline sessions     : %s', strjoin(cellstr(sessions), ', '));
    lines{end+1} = sprintf('Complete all sessions : %d / %d', sum(meanTbl.n_sessions == numel(sessions)), numel(subjects));
    lines{end+1} = sprintf('Permutations / BCa    : %d / %d (%.0f%% CI, seed = %d)', nPerm, nBoot, (1-alpha)*100, seed);
    lines{end+1} = '';

    lines{end+1} = '--- ROI MASKS ---';
    for k = 1:numel(maskInfo.names)
        lines{end+1} = sprintf('  %-18s [%s]  %d voxels', char(maskInfo.names(k)), char(maskInfo.tiers(k)), maskInfo.nvox(k));
    end
    lines{end+1} = '';

    lines{end+1} = sprintf('--- CARRYOVER CHECK (%s baseline: Session 2 %s vs %s) ---', ...
        char(carrySession), char(condActive), char(condControl));
    if isempty(carryTbl)
        lines{end+1} = '  Skipped (set DESIGN_FILE or ACTIVE_PRE_DIR/SHAM_PRE_DIR to run).';
    else
        lines{end+1} = sprintf('  %-26s  n(%s/%s)  Mean(%s)   Mean(%s)     MW U    MW p    Welch t   Welch p', ...
            'Variable', char(condActive), char(condControl), char(condActive), char(condControl));
        for r = 1:height(carryTbl)
            lines{end+1} = sprintf('  %-26s   %2d / %2d   %8.4f   %8.4f   %6.1f  %.4f   %7.3f    %.4f', ...
                char(carryTbl.label(r)), carryTbl.n_active(r), carryTbl.n_sham(r), ...
                carryTbl.mean_active(r), carryTbl.mean_sham(r), ...
                carryTbl.mw_U(r), carryTbl.mw_p(r), carryTbl.welch_t(r), carryTbl.welch_p(r));
        end
    end
    lines{end+1} = '';

    nPrim = sum(corrTbl.tier == "primary");
    nAll  = height(corrTbl);
    lines{end+1} = sprintf('--- SPEARMAN CORRELATIONS (Holm-Bonferroni: primary = %d, all = %d) ---', nPrim, nAll);
    lines{end+1} = sprintf('  %-9s %-20s %-24s  n    rho    95%% BCa CI          p_perm  Holm_%-2d  Holm_%-2d | Pearson r (p)       LOO rho [min, max]', ...
        'Tier', 'Cluster', 'Metric', nPrim, nAll);
    for r = 1:height(corrTbl)
        if isnan(corrTbl.p_holm_primary(r))
            hpStr = '   -  ';
        else
            hpStr = sprintf('%.4f', corrTbl.p_holm_primary(r));
        end
        lines{end+1} = sprintf('  %-9s %-20s %-24s %2d  %+.3f  [%+.3f, %+.3f]   %.4f  %s   %.4f | %+.3f (p=%.4f)   [%+.3f, %+.3f]', ...
            char(corrTbl.tier(r)), char(corrTbl.cluster(r)), char(corrTbl.metric(r)), corrTbl.n(r), ...
            corrTbl.spearman_rho(r), corrTbl.bca_ci_lo(r), corrTbl.bca_ci_hi(r), ...
            corrTbl.p_perm(r), hpStr, corrTbl.p_holm_all(r), ...
            corrTbl.pearson_r(r), corrTbl.pearson_p(r), ...
            corrTbl.loo_rho_min(r), corrTbl.loo_rho_max(r));
    end
    lines{end+1} = '';

    % Session availability summary
    lines{end+1} = '--- SESSION AVAILABILITY ---';
    for i = 1:numel(subjects)
        sRows = longTbl(longTbl.subject == subjects(i), :);
        lines{end+1} = sprintf('  %-8s : %s', char(subjects(i)), strjoin(cellstr(sRows.session), ', '));
    end
    lines{end+1} = '';

    txt = strjoin(lines, newline);
end

% =========================================================================
% Notes
% - Behavioral files follow the output schema of score_finger_tapping.py
%   (run_summary.csv / .xlsx with run_id, mean_rt_s, sequence_accuracy_percent,
%   sound_accuracy_percent).
% - Behavioral data can be labelled by chronological session or by condition
%   (COND_ACTIVE / COND_CONTROL), either in the first column of BEH_SOURCES or
%   in BEH_SESSION_RULES. Condition-labelled data are assigned to the first and
%   second rows of BOLD_SOURCES according to DESIGN_FILE or ACTIVE_PRE_DIR/SHAM_PRE_DIR.
% - BOLD files are SPM level-1 contrast images (e.g. sub-XX_con_0001.nii).
%   If a mask NIfTI has different voxel dimensions than a contrast image, it
%   is automatically resampled to the contrast grid via nearest-neighbor
%   world-space mapping (niftiinfo.Transform.T).
% - Per-participant baseline values are the mean of available baseline
%   sessions ('omitnan').
% - Two-sided permutation p-values use (sum(|r_perm| >= |r_obs|) + 1)/(N_PERM + 1).
% =========================================================================
