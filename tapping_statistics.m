%% Finger-Tapping Task (3.5 Hz): Statistical Analyses

% Analyses performed:
%   1. OA vs YA baseline performance (10-block means): two-sided Welch t-test + Cohen's d
%   2. Change across the 10 blocks (summary-measures linear slopes):
%        2a. Overall mean slope vs 0 across all participants (two-sided one-sample t-test)
%        2b. OA vs YA slope comparison (two-sided Welch t-test + Cohen's d)
%   3. Inhibitory stimulation (real) vs sham in OA:
%        3a. Complete cases (all 4 logs): two-sided one-sample t-test on
%            (post_real - pre_real) - (post_sham - pre_sham) + Cohen's dz
%        3b. All OA with stimulation/sham logs (including incomplete cases):
%            linear mixed-effects models (fitlme) with fixed effects of time,
%            condition, and time x condition, and random intercept + random
%            slopes for time, condition, and their interaction by participant.
%   All p-values are Bonferroni-corrected (capped at 1.000) across the 3 measures.

clearvars; clc;

inputDir  = ''
outputDir = ''

blockFile = fullfile(inputDir, 'block_level.csv');

yaPrefix = "B";   % Prefix for Young Adult (YA) participant IDs
oaPrefix = "C";   % Prefix for Older Adult (OA) participant IDs

measureCols  = ["mean_rt_s", "sequence_accuracy_percent", "sound_accuracy_percent"];
measureNames = ["Reaction time (s)", "Sequence accuracy (%)", "Sound-based accuracy (%)"];
nMeasures    = numel(measureCols);

%% ========================================================================
%  LOAD AND PARSE DATA
%  ========================================================================
assert(isfolder(inputDir), ...
    'Input directory not found: %s\nSet inputDir at the top of this script to the folder containing block_level.csv.', inputDir);
assert(isfile(blockFile), ...
    'Required file block_level.csv not found in inputDir: %s', blockFile);
if ~isfolder(outputDir)
    mkdir(outputDir);
end
blocks = readtable(blockFile, 'TextType', 'string');

requiredCols = ["run_id", "block", measureCols];
for c = 1:numel(requiredCols)
    assert(ismember(requiredCols(c), string(blocks.Properties.VariableNames)), ...
        'Missing required column "%s" in %s', requiredCols(c), blockFile);
end

% Reduce each run's 10 blocks to a mean value per measure (omitting any NaN blocks)
uniqueRuns = unique(blocks.run_id, 'stable');
nRuns      = numel(uniqueRuns);

runSubject   = strings(nRuns, 1);
runGroup     = strings(nRuns, 1);
runType      = strings(nRuns, 1);   % "baseline" or "stim_sham"
runTime      = strings(nRuns, 1);   % "pre" or "post" (for stim_sham)
runCondition = strings(nRuns, 1);   % "sham" or "real" (for stim_sham)
runMeans     = nan(nRuns, nMeasures);

for i = 1:nRuns
    rid  = uniqueRuns(i);
    rows = blocks(blocks.run_id == rid, :);
    for m = 1:nMeasures
        runMeans(i, m) = mean(rows.(measureCols(m)), 'omitnan');
    end

    parts = split(rid, "_");
    if numel(parts) == 1
        runType(i)    = "baseline";
        runSubject(i) = parts(1);
        if startsWith(parts(1), yaPrefix)
            runGroup(i) = "YA";
        elseif startsWith(parts(1), oaPrefix)
            runGroup(i) = "OA";
        end
    elseif numel(parts) == 3 && ismember(parts(2), ["pre", "post"]) && ismember(parts(3), ["sham", "real"])
        runType(i)      = "stim_sham";
        runSubject(i)   = parts(1);
        runTime(i)      = parts(2);
        runCondition(i) = parts(3);
        if startsWith(parts(1), oaPrefix)
            runGroup(i) = "OA";
        elseif startsWith(parts(1), yaPrefix)
            runGroup(i) = "YA";
        end
    end
end

runTable = table(uniqueRuns, runSubject, runGroup, runType, runTime, runCondition, ...
    runMeans(:, 1), runMeans(:, 2), runMeans(:, 3), ...
    'VariableNames', ["run_id", "subject", "group", "run_type", "time", "condition", measureCols]);

baselineRuns = runTable(runTable.run_type == "baseline", :);
stimRuns     = runTable(runTable.run_type == "stim_sham" & runTable.group == "OA", :);

nOA_base = sum(baselineRuns.group == "OA");
nYA_base = sum(baselineRuns.group == "YA");
stimSubjects = unique(stimRuns.subject, 'stable');

fprintf('Loaded %d block rows (%d runs) from: %s\n', height(blocks), nRuns, blockFile);
fprintf('Baseline participants: %d OA, %d YA (total = %d)\n', nOA_base, nYA_base, nOA_base + nYA_base);
fprintf('Stimulation/sham OA participants: %d (%d recorded logs)\n\n', numel(stimSubjects), height(stimRuns));

%% ========================================================================
%  ANALYSIS 1: OA vs YA BASELINE PERFORMANCE (WELCH T-TEST + COHEN'S D)
%  ========================================================================
oaBase = baselineRuns(baselineRuns.group == "OA", :);
yaBase = baselineRuns(baselineRuns.group == "YA", :);

Mean_OA  = nan(nMeasures, 1);  SD_OA    = nan(nMeasures, 1);
Mean_YA  = nan(nMeasures, 1);  SD_YA    = nan(nMeasures, 1);
t_stat   = nan(nMeasures, 1);  df_val   = nan(nMeasures, 1);
CI_low   = nan(nMeasures, 1);  CI_high  = nan(nMeasures, 1);
p_raw    = nan(nMeasures, 1);  p_bonf   = nan(nMeasures, 1);
Cohens_d = nan(nMeasures, 1);

for m = 1:nMeasures
    xOA = oaBase.(measureCols(m));
    xYA = yaBase.(measureCols(m));

    [~, p, ci, stats] = ttest2(xOA, xYA, 'Vartype', 'unequal');

    Mean_OA(m)  = mean(xOA, 'omitnan');
    SD_OA(m)    = std(xOA, 'omitnan');
    Mean_YA(m)  = mean(xYA, 'omitnan');
    SD_YA(m)    = std(xYA, 'omitnan');
    t_stat(m)   = stats.tstat;
    df_val(m)   = stats.df;
    CI_low(m)   = ci(1);
    CI_high(m)  = ci(2);
    p_raw(m)    = p;
    p_bonf(m)   = bonferroni(p, nMeasures);
    Cohens_d(m) = cohens_d_independent(xOA, xYA);
end

results.oa_vs_ya = table(measureNames', Mean_OA, SD_OA, Mean_YA, SD_YA, ...
    t_stat, df_val, CI_low, CI_high, p_raw, p_bonf, Cohens_d, ...
    'VariableNames', {'Measure','Mean_OA','SD_OA','Mean_YA','SD_YA', ...
                      't','df','CI_low','CI_high','p_raw','p_bonf','Cohens_d'});

fprintf('=== ANALYSIS 1: OA (n=%d) vs YA (n=%d) Baseline Performance (Welch t-test) ===\n', nOA_base, nYA_base);
disp(results.oa_vs_ya);

%% ========================================================================
%  ANALYSIS 2: CHANGE ACROSS THE 10 BLOCKS (SUMMARY-MEASURES LINEAR SLOPES)
%  ========================================================================
baseIds    = baselineRuns.run_id;
baseGroups = baselineRuns.group;
nBase      = numel(baseIds);
slopes     = nan(nBase, nMeasures);

for i = 1:nBase
    rows = sortrows(blocks(blocks.run_id == baseIds(i), :), 'block');
    for m = 1:nMeasures
        slopes(i, m) = linear_slope(rows.block, rows.(measureCols(m)));
    end
end

% --- 2a. Overall mean slope vs 0 across all baseline participants ---
Mean_Slope = nan(nMeasures, 1);  SD_Slope = nan(nMeasures, 1);
t_all      = nan(nMeasures, 1);  df_all   = nan(nMeasures, 1);
CI_lo_all  = nan(nMeasures, 1);  CI_hi_all = nan(nMeasures, 1);
p_raw_all  = nan(nMeasures, 1);  p_bonf_all = nan(nMeasures, 1);

for m = 1:nMeasures
    sAll = slopes(:, m);
    [~, p, ci, stats] = ttest(sAll);

    Mean_Slope(m) = mean(sAll, 'omitnan');
    SD_Slope(m)   = std(sAll, 'omitnan');
    t_all(m)      = stats.tstat;
    df_all(m)     = stats.df;
    CI_lo_all(m)  = ci(1);
    CI_hi_all(m)  = ci(2);
    p_raw_all(m)  = p;
    p_bonf_all(m) = bonferroni(p, nMeasures);
end

results.slopes_overall = table(measureNames', Mean_Slope, SD_Slope, ...
    t_all, df_all, CI_lo_all, CI_hi_all, p_raw_all, p_bonf_all, ...
    'VariableNames', {'Measure','Mean_Slope','SD_Slope','t','df', ...
                      'CI_low','CI_high','p_raw','p_bonf'});

fprintf('=== ANALYSIS 2a: Change Across 10 Blocks — All Participants (n=%d, one-sample t-test vs 0) ===\n', nBase);
disp(results.slopes_overall);

% --- 2b. OA vs YA slope comparison (two-sided Welch t-test) ---
Mean_OA  = nan(nMeasures, 1);  SD_OA    = nan(nMeasures, 1);
Mean_YA  = nan(nMeasures, 1);  SD_YA    = nan(nMeasures, 1);
t_stat   = nan(nMeasures, 1);  df_val   = nan(nMeasures, 1);
CI_low   = nan(nMeasures, 1);  CI_high  = nan(nMeasures, 1);
p_raw    = nan(nMeasures, 1);  p_bonf   = nan(nMeasures, 1);
Cohens_d = nan(nMeasures, 1);

for m = 1:nMeasures
    sOA = slopes(baseGroups == "OA", m);
    sYA = slopes(baseGroups == "YA", m);

    [~, p, ci, stats] = ttest2(sOA, sYA, 'Vartype', 'unequal');

    Mean_OA(m)  = mean(sOA, 'omitnan');
    SD_OA(m)    = std(sOA, 'omitnan');
    Mean_YA(m)  = mean(sYA, 'omitnan');
    SD_YA(m)    = std(sYA, 'omitnan');
    t_stat(m)   = stats.tstat;
    df_val(m)   = stats.df;
    CI_low(m)   = ci(1);
    CI_high(m)  = ci(2);
    p_raw(m)    = p;
    p_bonf(m)   = bonferroni(p, nMeasures);
    Cohens_d(m) = cohens_d_independent(sOA, sYA);
end

results.slopes_oa_vs_ya = table(measureNames', Mean_OA, SD_OA, Mean_YA, SD_YA, ...
    t_stat, df_val, CI_low, CI_high, p_raw, p_bonf, Cohens_d, ...
    'VariableNames', {'Measure','Mean_Slope_OA','SD_Slope_OA','Mean_Slope_YA','SD_Slope_YA', ...
                      't','df','CI_low','CI_high','p_raw','p_bonf','Cohens_d'});

fprintf('=== ANALYSIS 2b: Linear Slopes Across 10 Blocks — OA (n=%d) vs YA (n=%d) (Welch t-test) ===\n', nOA_base, nYA_base);
disp(results.slopes_oa_vs_ya);

%% ========================================================================
%  ANALYSIS 3a: STIMULATION vs SHAM IN OA — COMPLETE CASES (ONE-SAMPLE T-TEST)
%  ========================================================================
% Difference-of-differences per participant:
%   delta = (post_real - pre_real) - (post_sham - pre_sham)
nStimSubj = numel(stimSubjects);
preReal   = nan(nStimSubj, nMeasures);
postReal  = nan(nStimSubj, nMeasures);
preSham   = nan(nStimSubj, nMeasures);
postSham  = nan(nStimSubj, nMeasures);

for i = 1:nStimSubj
    subj = stimSubjects(i);
    for m = 1:nMeasures
        col = measureCols(m);
        v = stimRuns.(col)(stimRuns.subject == subj & stimRuns.time == "pre"  & stimRuns.condition == "real");
        if ~isempty(v), preReal(i, m)  = v(1); end
        v = stimRuns.(col)(stimRuns.subject == subj & stimRuns.time == "post" & stimRuns.condition == "real");
        if ~isempty(v), postReal(i, m) = v(1); end
        v = stimRuns.(col)(stimRuns.subject == subj & stimRuns.time == "pre"  & stimRuns.condition == "sham");
        if ~isempty(v), preSham(i, m)  = v(1); end
        v = stimRuns.(col)(stimRuns.subject == subj & stimRuns.time == "post" & stimRuns.condition == "sham");
        if ~isempty(v), postSham(i, m) = v(1); end
    end
end

isComplete = all(~isnan(preReal) & ~isnan(postReal) & ~isnan(preSham) & ~isnan(postSham), 2);
nComplete  = sum(isComplete);

Mean_Diff = nan(nMeasures, 1);  SD_Diff   = nan(nMeasures, 1);
t_stat    = nan(nMeasures, 1);  df_val    = nan(nMeasures, 1);
CI_low    = nan(nMeasures, 1);  CI_high   = nan(nMeasures, 1);
p_raw     = nan(nMeasures, 1);  p_bonf    = nan(nMeasures, 1);
Cohens_dz = nan(nMeasures, 1);

for m = 1:nMeasures
    delta = (postReal(isComplete, m) - preReal(isComplete, m)) - ...
            (postSham(isComplete, m) - preSham(isComplete, m));

    [~, p, ci, stats] = ttest(delta);

    Mean_Diff(m) = mean(delta);
    SD_Diff(m)   = std(delta);
    t_stat(m)    = stats.tstat;
    df_val(m)    = stats.df;
    CI_low(m)    = ci(1);
    CI_high(m)   = ci(2);
    p_raw(m)     = p;
    p_bonf(m)    = bonferroni(p, nMeasures);
    Cohens_dz(m) = Mean_Diff(m) / SD_Diff(m);
end

results.stim_vs_sham_ttest = table(measureNames', Mean_Diff, SD_Diff, ...
    t_stat, df_val, CI_low, CI_high, p_raw, p_bonf, Cohens_dz, ...
    'VariableNames', {'Measure','Mean_Diff','SD_Diff','t','df', ...
                      'CI_low','CI_high','p_raw','p_bonf','Cohens_dz'});

fprintf('=== ANALYSIS 3a: Stimulation vs Sham Change — Complete OA (n=%d, one-sample t-test) ===\n', nComplete);
disp(results.stim_vs_sham_ttest);

%% ========================================================================
%  ANALYSIS 3b: STIMULATION vs SHAM IN OA — LINEAR MIXED-EFFECTS MODELS
%  ========================================================================
% Uses every recorded log from all OA with stimulation/sham data (including
% participants with incomplete logs). Reference levels: time='pre', condition='sham'.
lmeData           = stimRuns(:, ["subject", "time", "condition", measureCols]);
lmeData.subject   = categorical(lmeData.subject);
lmeData.time      = categorical(lmeData.time,      {'pre', 'post'});
lmeData.condition = categorical(lmeData.condition, {'sham', 'real'});

Estimate  = nan(nMeasures, 1);  SE_val    = nan(nMeasures, 1);
t_stat    = nan(nMeasures, 1);  df_val    = nan(nMeasures, 1);
CI_low    = nan(nMeasures, 1);  CI_high   = nan(nMeasures, 1);
p_raw     = nan(nMeasures, 1);  p_bonf    = nan(nMeasures, 1);
n_obs     = nan(nMeasures, 1);  n_subj    = nan(nMeasures, 1);

lmeModels = struct();
for m = 1:nMeasures
    col     = char(measureCols(m));
    d       = lmeData(~isnan(lmeData.(col)), :);
    formula = sprintf('%s ~ time * condition + (1 + time * condition | subject)', col);

    mdl = fitlme(d, formula, 'DummyVarCoding', 'reference');
    [~, ~, fe] = fixedEffects(mdl, 'DFMethod', 'satterthwaite');

    % Locate the time x condition interaction term (e.g., condition_real:time_post)
    idx = find(contains(string(fe.Name), ":"), 1);
    assert(~isempty(idx), 'Interaction term not found in LME fixed effects for %s.', col);

    Estimate(m) = fe.Estimate(idx);
    SE_val(m)   = fe.SE(idx);
    t_stat(m)   = fe.tStat(idx);
    df_val(m)   = fe.DF(idx);
    CI_low(m)   = fe.Lower(idx);
    CI_high(m)  = fe.Upper(idx);
    p_raw(m)    = fe.pValue(idx);
    p_bonf(m)   = bonferroni(fe.pValue(idx), nMeasures);
    n_obs(m)    = height(d);
    n_subj(m)   = numel(unique(d.subject));

    lmeModels.(col) = mdl;
end

results.stim_vs_sham_lme = table(measureNames', n_subj, n_obs, Estimate, SE_val, ...
    t_stat, df_val, CI_low, CI_high, p_raw, p_bonf, ...
    'VariableNames', {'Measure','n_Subjects','n_Logs','Estimate','SE', ...
                      't','df','CI_low','CI_high','p_raw','p_bonf'});

fprintf('=== ANALYSIS 3b: Stimulation vs Sham — Linear Mixed-Effects Models (time x condition, Satterthwaite df) ===\n');
disp(results.stim_vs_sham_lme);

%% ========================================================================
%  SAVE ALL RESULT TABLES TO outputDir
%  ========================================================================
writetable(results.oa_vs_ya,           fullfile(outputDir, '01_oa_vs_ya_means.csv'));
writetable(results.slopes_overall,     fullfile(outputDir, '02a_slopes_overall_vs_zero.csv'));
writetable(results.slopes_oa_vs_ya,    fullfile(outputDir, '02b_slopes_oa_vs_ya.csv'));
writetable(results.stim_vs_sham_ttest, fullfile(outputDir, '03a_stim_vs_sham_ttest_complete.csv'));
writetable(results.stim_vs_sham_lme,   fullfile(outputDir, '03b_stim_vs_sham_lme_all_oa.csv'));

fprintf('Saved all 5 statistical summary tables (.csv) to: %s\n', outputDir);

%% ========================================================================
%  HELPER FUNCTIONS
%  ========================================================================
function d = cohens_d_independent(x1, x2)
    % Pooled-SD Cohen's d for two independent groups (x1 - x2).
    x1 = x1(~isnan(x1));
    x2 = x2(~isnan(x2));
    n1 = numel(x1);
    n2 = numel(x2);
    sPooled = sqrt(((n1 - 1) * var(x1) + (n2 - 1) * var(x2)) / (n1 + n2 - 2));
    d = (mean(x1) - mean(x2)) / sPooled;
end

function slope = linear_slope(x, y)
    % Ordinary least-squares linear slope of y across x (change per block).
    valid = ~isnan(x) & ~isnan(y);
    p = polyfit(x(valid), y(valid), 1);
    slope = p(1);
end

function pAdj = bonferroni(p, nTests)
    % Bonferroni-corrected p-value, capped at 1.000.
    pAdj = min(1, p * nTests);
end
