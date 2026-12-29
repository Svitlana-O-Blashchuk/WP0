%% MEGA-PRESS (FSL-MRS) statistics: GABA+/tCr, OFF-spectrum Glx/tCr and Glx/GABA+

% How to use:
%   1. Put this script next to the FIT folder written by the MEGA-PRESS pipeline
%      (it contains results.csv, QC_FSL_MRS.xlsx and one folder per scan), or set FIT_DIR.
%   2. Check the design rules below (condition, time point and voxel from the acq- label).
%   3. Run this script in MATLAB.

clearvars; clc;

FIT_DIR      = '';                   % FIT folder, or the results.csv / QC_FSL_MRS.xlsx file itself (empty = search near this script)
RESULTS_FILE = '';                   % empty = <FIT_DIR>/results.csv
QC_FILE      = '';                   % empty = <FIT_DIR>/QC_FSL_MRS.xlsx (or QC_FSL_MRS.csv)
DESIGN_FILE  = '';                   % optional table: subject, sequence[, scan_id, condition, time, voxel]
OUTPUT_DIR   = '';                   % empty = mega_press_statistics_output next to this script

% Design: {pattern in the acquisition label, value}; * is a wildcard, first match wins
CONDITION_RULES = {'*Stimulation*', 'stim'; '*Sham*', 'sham'};
TIME_RULES      = {'Pre*', 'pre'; 'Post*', 'post'};
VOXEL_RULES     = {'*LS2*', 'LS2'; '*RS2*', 'RS2'};
SEQUENCE_RULES  = {'sham', 'sham-first'; 'stim', 'stim-first'};   % {condition of earliest session, sequence}
VOXELS          = ["LS2", "RS2"];    % voxels analysed, in reporting order (empty = all detected)
COND_CONTROL    = "sham";            % reference condition
COND_ACTIVE     = "stim";            % active condition
TIME_PRE        = "pre";
TIME_POST       = "post";

% Metabolite names
GABA_NAMES = ["GABA+", "GABA"];      % difference spectrum; GABA+<suffix> is tried first
GLX_NAMES  = ["Glu+Gln", "Glx"];     % OFF spectrum Glx
TCR_NAMES  = ["Cr+PCr", "tCr", "Cr"];

% QC: effective decision = final_decision_manual if filled in, otherwise final_decision
EXCLUDE_DECISIONS = "Fail";           % excluded from every analysis
OUTLIER_DECISIONS = "Outlier";        % kept in the main analysis, removed in the sensitivity analysis

scriptDir = fileparts(mfilename('fullpath'));
if strlength(string(scriptDir)) == 0, scriptDir = pwd; end
[FIT_DIR, RESULTS_FILE, QC_FILE] = locateInputs(FIT_DIR, RESULTS_FILE, QC_FILE, scriptDir);
if strlength(string(OUTPUT_DIR)) == 0, OUTPUT_DIR = fullfile(scriptDir, 'mega_press_statistics_output'); end
assert(license('test', 'Statistics_Toolbox') == 1, 'The Statistics and Machine Learning Toolbox is required.');
if ~isfolder(OUTPUT_DIR), mkdir(OUTPUT_DIR); end

%% ========================================================================
%  READ PIPELINE RESULTS AND QC
%  ========================================================================
scans = readResults(RESULTS_FILE, FIT_DIR, GABA_NAMES, TCR_NAMES);
qc = readQC(QC_FILE);
scans = addOffGlx(scans, FIT_DIR, qc, GLX_NAMES, TCR_NAMES);
scans = addDesign(scans, CONDITION_RULES, TIME_RULES, VOXEL_RULES);
scans = addQC(scans, qc, EXCLUDE_DECISIONS, OUTLIER_DECISIONS);
unresolved = scans.scan_id(scans.decision_unresolved);
if ~isempty(unresolved)
    warning('%d scan(s) have the QC decision "Needs attention" and no manual decision. They are kept in the analysis; review them in the QC viewer: %s', numel(unresolved), strjoin(unresolved, ', '));
end
if strlength(string(DESIGN_FILE)) > 0
    scans = applyDesignFile(scans, DESIGN_FILE);
end

bad = scans.condition == "" | scans.time == "" | scans.voxel == "";
if any(bad)
    warning('No condition/time/voxel mapping for %d scan(s), skipped: %s', sum(bad), strjoin(scans.scan_id(bad), ', '));
    scans = scans(~bad, :);
end
if isempty(VOXELS), VOXELS = unique(scans.voxel, 'stable')'; end
scans = scans(ismember(scans.voxel, VOXELS), :);

subjects = unique(scans.subject, 'stable');
sequence = strings(numel(subjects), 1);
for i = 1:numel(subjects)
    x = scans(scans.subject == subjects(i), :);
    if strlength(string(DESIGN_FILE)) > 0 && ismember('sequence_file', string(scans.Properties.VariableNames)) && any(x.sequence_file ~= "")
        sequence(i) = x.sequence_file(find(x.sequence_file ~= "", 1));
        continue
    end
    [~, order] = sort(x.ses_num);
    firstCond = x.condition(order(1));
    k = find(strcmp(SEQUENCE_RULES(:, 1), firstCond), 1);
    if isempty(k)
        error('No sequence rule for first-session condition "%s" of %s.', firstCond, subjects(i));
    end
    sequence(i) = string(SEQUENCE_RULES{k, 2});
end

% Long data set: one row per scan.
D = table(scans.subject, scans.condition + "_" + scans.time, scans.voxel, scans.time, scans.condition, ...
    scans.gaba_tCr, scans.gaba_status, scans.off_glx_tCr, scans.off_status, ...
    'VariableNames', {'subject', 'block', 'voxel', 'time', 'condition', ...
                      'gaba_tCr', 'gaba_status', 'off_glx_tCr', 'off_status'});
D.time(D.time == TIME_PRE) = "pre"; D.time(D.time == TIME_POST) = "post";
D.condition(D.condition == COND_CONTROL) = "sham"; D.condition(D.condition == COND_ACTIVE) = "stim";

% Analysis values: failed (excluded) spectra and missing values are set to NaN.
D.gaba = D.gaba_tCr;
D.gaba(D.gaba_status == "excluded") = NaN;
D.off = D.off_glx_tCr;
D.off(D.off_status == "excluded" | D.gaba_status == "excluded") = NaN;
D.log_ratio = log(D.off ./ D.gaba);
D.log_ratio(~(D.gaba > 0 & D.off > 0)) = NaN;
D.ratio = exp(D.log_ratio);
D.sequence = sequence(arrayfun(@(s) find(subjects == s, 1), D.subject));
D.outlier = D.gaba_status == "outlier" | D.off_status == "outlier";

reportFile = fullfile(OUTPUT_DIR, 'mega_press_statistics_report.txt');
if isfile(reportFile), delete(reportFile); end
diary(reportFile);
diary on;
cleanupDiary = onCleanup(@() diary('off'));

%% ========================================================================
%  OUTPUT
%  ========================================================================
fprintf('MEGA-PRESS FSL-MRS statistics\n');
fprintf('%s\n', version);
vt = ver('stats');
fprintf('%s %s\n', vt.Name, vt.Version);
fprintf('FIT folder: %s\n', FIT_DIR);
fprintf('Results file: %s\n', RESULTS_FILE);
fprintf('QC file: %s\n', QC_FILE);
fprintf('Participants with MEGA-PRESS data: %d\n', numel(subjects));
fprintf('Session sequence:\n');
for i = 1:numel(subjects)
    fprintf('  %s %s\n', subjects(i), sequence(i));
end

fprintf('\nScan exclusions and outliers (per voxel)\n');
for v = VOXELS
    x = D(D.voxel == v, :);
    red = x.gaba_status == "excluded" | x.off_status == "excluded";
    orange = x.outlier & ~red;
    fprintf('  %s: %d of %d scans excluded (failed spectra); %d outliers kept in the main analysis\n', ...
        v, sum(red), height(x), sum(orange));
    if any(red)
        fprintf('    excluded: %s\n', strjoin(x.subject(red) + " " + x.block(red), ', '));
    end
    if any(orange)
        fprintf('    outliers: %s\n', strjoin(x.subject(orange) + " " + x.block(orange), ', '));
    end
end

reportAll(D, subjects, VOXELS, false, 'MAIN ANALYSIS (failed spectra excluded, outliers kept)');
reportAll(D, subjects, VOXELS, true,  'SENSITIVITY ANALYSIS (failed spectra and outliers excluded)');
reportDiagnostics(D, VOXELS);

scanTable = table(scans.scan_id, scans.subject, scans.session, scans.acq, scans.voxel, scans.condition, scans.time, ...
    scans.gaba_tCr, scans.off_glx_tCr, scans.decision, scans.gaba_status, scans.off_status, scans.qc_note, ...
    'VariableNames', {'scan_id', 'subject', 'session', 'acq', 'voxel', 'condition', 'time', ...
    'GABA+/tCr', 'OFF_Glx/tCr', 'effective_decision', 'gaba_status', 'off_status', 'qc_note'});
writetable(scanTable, fullfile(OUTPUT_DIR, 'mega_press_statistics_data.csv'));
fprintf('\nReport saved in %s\n', OUTPUT_DIR);

%% ========================================================================
%  HELPER FUNCTIONS
%  ========================================================================

function [fitDir, resultsFile, qcFile] = locateInputs(fitDir, resultsFile, qcFile, scriptDir)
%LOCATEINPUTS Resolve the FIT folder, results.csv and the QC workbook.
% FIT_DIR may be the FIT folder or one of the files in it. If empty, a folder
% named FIT that contains results.csv (or QC_FSL_MRS.xlsx/.csv) is searched for
% next to this script and in its subfolders (nearest first), then under the
% current folder.
fitDir = string(fitDir); resultsFile = string(resultsFile); qcFile = string(qcFile);
if fitDir ~= "" && isfile(fitDir)
    f = fitDir; fitDir = string(fileparts(char(f)));
    if fitDir == "", fitDir = string(pwd); end
    [~, nm, ex] = fileparts(char(f));
    if startsWith(lower(string(nm)), "qc")
        if qcFile == "", qcFile = f; end
    elseif resultsFile == ""
        resultsFile = f;
    end
elseif fitDir == ""
    for f = [resultsFile, qcFile]
        if f ~= "" && isfile(f)
            fitDir = string(fileparts(char(f)));
            if fitDir == "", fitDir = string(pwd); end
            break
        end
    end
end
if fitDir == ""
    fitDir = findFitFolder(scriptDir);
    if fitDir == "" && ~strcmp(pwd, scriptDir), fitDir = findFitFolder(pwd); end
end
assert(fitDir ~= "" && isfolder(fitDir), 'FIT folder not found. Set FIT_DIR at the top of this script.');
if resultsFile == "", resultsFile = string(fullfile(fitDir, 'results.csv')); end
if qcFile == ""
    qcFile = string(fullfile(fitDir, 'QC_FSL_MRS.xlsx'));
    if ~isfile(qcFile) && isfile(fullfile(fitDir, 'QC_FSL_MRS.csv')), qcFile = string(fullfile(fitDir, 'QC_FSL_MRS.csv')); end
end
assert(isfile(qcFile), 'QC workbook not found: %s', qcFile);
assert(isfile(resultsFile) || isfolder(fitDir), 'results.csv not found: %s', resultsFile);
fitDir = char(fitDir); resultsFile = char(resultsFile); qcFile = char(qcFile);
end

function fitDir = findFitFolder(root)
fitDir = "";
if isFitFolder(root), fitDir = string(root); return; end
hits = strings(0, 1); depths = [];
stack = {char(root), 0};
while ~isempty(stack)
    d = stack{1}; depth = stack{2}; stack(1, :) = [];
    if depth >= 6, continue; end
    listing = dir(d);
    for k = 1:numel(listing)
        name = listing(k).name;
        if ~listing(k).isdir || startsWith(name, '.'), continue; end
        p = fullfile(d, name);
        if strcmpi(name, 'FIT') && isFitFolder(p)
            hits(end + 1, 1) = string(p); depths(end + 1) = depth + 1; %#ok<AGROW>
        elseif ~ismember(lower(string(name)), ["preproc", "seg", "basis", "voxel", "mega_press_statistics_output"])
            stack(end + 1, :) = {p, depth + 1}; %#ok<AGROW>
        end
    end
end
if isempty(hits), return; end
[depths, ix] = sort(depths);
fitDir = hits(ix(1));
if numel(hits) > 1
    same = hits(ix(depths == depths(1)));
    if numel(same) > 1
        warning('Several FIT folders found; using %s. Set FIT_DIR to choose another: %s', fitDir, strjoin(same, ', '));
    end
end
end

function tf = isFitFolder(p)
tf = isfolder(p) && (isfile(fullfile(p, 'results.csv')) || isfile(fullfile(p, 'QC_FSL_MRS.xlsx')) || isfile(fullfile(p, 'QC_FSL_MRS.csv')));
end

function scans = readResults(resultsFile, fitDir, gabaNames, tcrNames)
%READRESULTS Scan list with difference-spectrum GABA+/tCr from results.csv or the scan folders.
if isfile(resultsFile)
    T = readtable(resultsFile, 'TextType', 'string', 'VariableNamingRule', 'preserve');
    names = string(T.Properties.VariableNames);
    scanCol = find(strcmpi(names, "scan"), 1);
    if isempty(scanCol), scanCol = find(strcmpi(names, "scan_id"), 1); end
    assert(~isempty(scanCol), 'results.csv has no scan column.');
    ids = string(T{:, scanCol});
    gabaCol = find(strcmpi(names, "GABA+/tCr"), 1);
    gaba = nan(height(T), 1);
    if ~isempty(gabaCol), gaba = toDouble(T{:, gabaCol}); end
else
    d = dir(fitDir);
    ids = strings(0, 1);
    for k = 1:numel(d)
        if d(k).isdir && ~startsWith(d(k).name, '.') && isfolder(fullfile(fitDir, d(k).name, 'diff'))
            ids(end + 1, 1) = string(d(k).name); %#ok<AGROW>
        end
    end
    gaba = nan(numel(ids), 1);
    T = table();
end
n = numel(ids);
scans = table(ids, strings(n, 1), strings(n, 1), strings(n, 1), nan(n, 1), gaba, nan(n, 1), ...
    'VariableNames', {'scan_id', 'subject', 'session', 'acq', 'ses_num', 'gaba_tCr', 'off_glx_tCr'});
names = string(T.Properties.VariableNames);
for i = 1:n
    ent = bidsEntities(ids(i));
    scans.subject(i) = ent.sub; scans.session(i) = ent.ses; scans.acq(i) = ent.acq;
    if isfile(resultsFile)
        if ismember("subject", names) && strlength(string(T.subject(i))) > 0
            scans.subject(i) = erase(string(T.subject(i)), "sub-");
        end
        if ismember("session", names) && strlength(string(T.session(i))) > 0
            scans.session(i) = erase(string(T.session(i)), "ses-");
        end
    end
    scans.ses_num(i) = str2double(scans.session(i));
    if isnan(scans.ses_num(i)), scans.ses_num(i) = i; end
    if isnan(scans.gaba_tCr(i))
        scans.gaba_tCr(i) = ratioFromConcentrations(fullfile(fitDir, ids(i), 'diff', 'concentrations.csv'), gabaNames, tcrNames);
    end
end
end

function ent = bidsEntities(id)
ent = struct('sub', "", 'ses', "", 'acq', "");
parts = split(string(id), "_");
for p = parts'
    kv = split(p, "-");
    if numel(kv) >= 2 && isfield(ent, char(kv(1)))
        ent.(char(kv(1))) = strjoin(kv(2:end), "-");
    end
end
if ent.sub == "", ent.sub = string(id); end
end

function v = ratioFromConcentrations(file, numerNames, denomNames)
%RATIOFROMCONCENTRATIONS metabolite / tCr (molality) from an FSL-MRS concentrations.csv.
v = NaN;
if ~isfile(file), return; end
C = readcell(file);
if size(C, 1) < 3, return; end
hdr2 = string(C(2, :));
col = find(strcmpi(hdr2, "molality"), 1);
if isempty(col), col = 4; end
names = string(C(3:end, 1));
vals = nan(numel(names), 1);
for k = 1:numel(names)
    vals(k) = toDouble(C{k + 2, col});
end
num = pickMetab(names, vals, numerNames);
den = pickMetab(names, vals, denomNames);
if ~isnan(num) && ~isnan(den) && den ~= 0, v = num / den; end
end

function v = pickMetab(names, vals, candidates)
v = NaN;
for c = candidates
    k = find(strcmpi(names, c), 1);
    if isempty(k) && endsWith(c, "+")
        k = find(startsWith(names, c, 'IgnoreCase', true), 1);
    end
    if ~isempty(k) && ~isnan(vals(k)), v = vals(k); return; end
end
end

function x = toDouble(v)
if isnumeric(v), x = double(v);
elseif ismissing(string(v)), x = NaN;
else, x = str2double(replace(string(v), ",", "."));
end
end

function qc = readQC(qcFile)
%READQC Read the QC sheet and metabolite sheets of the QC workbook (or the QC csv).
qc = struct('scan', strings(0, 1));
if endsWith(lower(string(qcFile)), ".csv")
    sheets = struct('QC', csvToSheet(qcFile));
else
    sheets = readWorkbookSheets(qcFile);
end
names = string(fieldnames(sheets));
qcSheet = [];
for s = names'
    sh = sheets.(s);
    if any(sh.value(sh.row == 1) == "scan_id") && any(sh.value == "final_decision")
        qcSheet = sh; break
    end
end
assert(~isempty(qcSheet), 'No QC sheet with scan_id and final_decision in %s.', qcFile);
qc.scanTable = sheetTable(qcSheet, 1);
qc.diff = []; qc.off = [];
if isfield(sheets, 'Metabolites_diff'), qc.diff = sheetTable(sheets.Metabolites_diff, headerRowOf(sheets.Metabolites_diff)); end
if isfield(sheets, 'Metabolites_off'), qc.off = sheetTable(sheets.Metabolites_off, headerRowOf(sheets.Metabolites_off)); end
end

function sh = csvToSheet(file)
C = readcell(file, 'Delimiter', ',');
[nr, nc] = size(C);
row = zeros(nr * nc, 1); col = row; value = strings(nr * nc, 1); formula = strings(nr * nc, 1);
k = 0;
for r = 1:nr
    for c = 1:nc
        k = k + 1; row(k) = r; col(k) = c;
        v = C{r, c};
        if isa(v, 'missing') || ((isnumeric(v) || isstring(v)) && isscalar(v) && ismissing(v)) || (isnumeric(v) && isscalar(v) && isnan(v)), value(k) = missing; else, value(k) = string(v); end
    end
end
sh = struct('row', row, 'col', col, 'value', value, 'formula', formula);
end

function h = headerRowOf(sh)
%HEADERROWOF First row that contains the scan_id column header.
h = 2;
k = find(sh.value == "scan_id", 1);
if ~isempty(k), h = sh.row(k); end
end

function T = sheetTable(sh, headerRow)
%SHEETTABLE Columns of a sheet as a table of strings, using the given header row.
cols = sort(sh.col(sh.row == headerRow));
hdr = strings(numel(cols), 1);
for k = 1:numel(cols)
    hdr(k) = cellString(sh, headerRow, cols(k));
end
rows = sort(unique(sh.row(sh.row > headerRow)));
T = struct('hdr', hdr, 'cols', cols, 'ids', strings(0, 1), 'data', strings(0, numel(cols)), 'formula', strings(0, numel(cols)));
idCol = find(hdr == "scan_id", 1);
if isempty(idCol), return; end
for r = rows'
    id = cellString(sh, r, cols(idCol));
    if id == "", continue; end
    vals = strings(1, numel(cols)); fml = strings(1, numel(cols));
    for k = 1:numel(cols)
        vals(k) = cellString(sh, r, cols(k));
        j = find(sh.row == r & sh.col == cols(k), 1);
        if ~isempty(j), fml(k) = sh.formula(j); end
    end
    T.ids(end + 1, 1) = id;
    T.data(end + 1, :) = vals;
    T.formula(end + 1, :) = fml;
end
end

function s = cellString(sh, r, c)
k = find(sh.row == r & sh.col == c, 1);
if isempty(k) || ismissing(sh.value(k)), s = ""; else, s = strtrim(sh.value(k)); end
end

function v = tableValue(T, id, name)
v = "";
if isempty(T), return; end
k = find(T.ids == id, 1);
c = find(T.hdr == name, 1);
if ~isempty(k) && ~isempty(c), v = T.data(k, c); end
end

function scans = addOffGlx(scans, fitDir, qc, glxNames, tcrNames)
for i = 1:height(scans)
    v = ratioFromConcentrations(fullfile(fitDir, scans.scan_id(i), 'off', 'concentrations.csv'), glxNames, tcrNames);
    if isnan(v) && ~isempty(qc.off)
        for g = glxNames
            s = tableValue(qc.off, scans.scan_id(i), g + " (/tCr)");
            if s == "" && endsWith(g, "+")
                c = find(startsWith(qc.off.hdr, g) & endsWith(qc.off.hdr, " (/tCr)"), 1);
                if ~isempty(c), s = tableValue(qc.off, scans.scan_id(i), qc.off.hdr(c)); end
            end
            if s ~= "", v = str2double(s); break; end
        end
    end
    scans.off_glx_tCr(i) = v;
end
end

function scans = addDesign(scans, condRules, timeRules, voxelRules)
n = height(scans);
scans.condition = strings(n, 1); scans.time = strings(n, 1); scans.voxel = strings(n, 1);
for i = 1:n
    label = scans.acq(i);
    if label == "", label = scans.scan_id(i); end
    scans.condition(i) = matchRule(label, condRules);
    scans.time(i) = matchRule(label, timeRules);
    scans.voxel(i) = matchRule(label, voxelRules);
end
end

function v = matchRule(label, rules)
v = "";
for k = 1:size(rules, 1)
    pat = "^" + replace(regexptranslate('escape', string(rules{k, 1})), "\*", ".*") + "$";
    if ~isempty(regexpi(label, pat, 'once'))
        v = string(rules{k, 2}); return
    end
end
end

function scans = applyDesignFile(scans, designFile)
if endsWith(lower(string(designFile)), ".csv")
    T = readtable(designFile, 'TextType', 'string', 'VariableNamingRule', 'preserve');
else
    T = readtable(designFile, 'TextType', 'string', 'VariableNamingRule', 'preserve');
end
names = lower(string(T.Properties.VariableNames));
T.Properties.VariableNames = cellstr(names);
assert(ismember("subject", names), 'DESIGN_FILE needs a subject column.');
scans.sequence_file = strings(height(scans), 1);
for i = 1:height(scans)
    subj = erase(string(T.subject), "sub-");
    if ismember("scan_id", names)
        k = find(string(T.scan_id) == scans.scan_id(i), 1);
    else
        k = [];
    end
    if isempty(k), k = find(subj == scans.subject(i), 1); end
    if isempty(k), continue; end
    if ismember("sequence", names), scans.sequence_file(i) = string(T.sequence(k)); end
    for f = ["condition", "time", "voxel"]
        if ismember(f, names) && strlength(string(T.(f)(k))) > 0 && ~ismissing(string(T.(f)(k)))
            scans.(f)(i) = string(T.(f)(k));
        end
    end
end
end

function scans = addQC(scans, qc, excludeDecisions, outlierDecisions)
%ADDQC Scan status from the effective QC decision (final_decision_manual, else final_decision).
n = height(scans);
scans.decision = strings(n, 1);
scans.gaba_status = repmat("ok", n, 1);
scans.off_status = repmat("ok", n, 1);
scans.qc_note = strings(n, 1);
scans.decision_unresolved = false(n, 1);
Q = qc.scanTable;
for i = 1:n
    id = scans.scan_id(i);
    k = find(Q.ids == id, 1);
    if isempty(k)
        scans.qc_note(i) = "not in QC sheet";
        continue
    end
    manual = tableValue(Q, id, "final_decision_manual");
    final = tableValue(Q, id, "final_decision");
    if final == ""
        final = recomputeDecision(Q, k);
    end
    if manual ~= "" && ~ismissing(manual)
        decision = manual;
        scans.qc_note(i) = "manual " + manual;
    else
        decision = final;
    end
    scans.decision(i) = decision;
    status = "ok";
    if any(strcmpi(decision, excludeDecisions))
        status = "excluded";
    elseif any(strcmpi(decision, outlierDecisions))
        status = "outlier";
    elseif strcmpi(decision, "Needs attention")
        scans.decision_unresolved(i) = true;
    end
    scans.gaba_status(i) = status;
    scans.off_status(i) = status;
end
end

function d = recomputeDecision(Q, k)
%RECOMPUTEDECISION Same logic as the final_decision formula of the QC workbook.
g = @(name) Q.data(k, find(Q.hdr == name, 1));
has = @(name) ~isempty(find(Q.hdr == name, 1));
visual = strings(0, 1);
for nm = ["QC_preproc", "QC_FIT"]
    if has(nm), visual(end + 1) = g(nm); end %#ok<AGROW>
end
hard = strings(0, 1); outl = strings(0, 1);
for c = 1:numel(Q.hdr)
    h = Q.hdr(c);
    if startsWith(h, "R1_") || startsWith(h, "R2_a"), hard(end + 1) = Q.data(k, c); end %#ok<AGROW>
    if startsWith(h, "R2_b") || startsWith(h, "R4_"), outl(end + 1) = Q.data(k, c); end %#ok<AGROW>
end
hardFail = any(strcmpi(hard, "Fail"));
visFail = any(strcmpi(visual, "Fail"));
if hardFail && visFail
    d = "Fail";
elseif hardFail || visFail
    d = "Needs attention";
elseif any(strcmpi(outl, "Fail"))
    d = "Outlier";
elseif any([visual, hard, outl] ~= "")
    d = "Pass";
else
    d = "";
end
end

function sheets = readWorkbookSheets(file)
%READWORKBOOKSHEETS Read cell values and formulas of every sheet (built-in unzip and XML parsing).
tmp = tempname;
mkdir(tmp);
cleanup = onCleanup(@() rmdir(tmp, 's'));
unzip(file, tmp);
wbXml  = fileread(fullfile(tmp, 'xl', 'workbook.xml'));
relXml = fileread(fullfile(tmp, 'xl', '_rels', 'workbook.xml.rels'));
ssFile = fullfile(tmp, 'xl', 'sharedStrings.xml');
shared = strings(0, 1);
if isfile(ssFile)
    ssXml = fileread(ssFile);
    si = regexp(ssXml, '<si>(.*?)</si>', 'tokens');
    shared = strings(numel(si), 1);
    for k = 1:numel(si)
        t = regexp(si{k}{1}, '<t[^>]*>(.*?)</t>', 'tokens');
        shared(k) = xmlUnescape(strjoin(cellfun(@(x) string(x{1}), t), ""));
    end
end
sheets = struct();
tags = regexp(wbXml, '<sheet [^>]*>', 'match');
for s = 1:numel(tags)
    name = string(regexp(tags{s}, 'name="([^"]+)"', 'tokens', 'once'));
    rid = string(regexp(tags{s}, 'r:id="([^"]+)"', 'tokens', 'once'));
    rel = regexp(relXml, '<Relationship [^>]*Id="' + rid + '"[^>]*>', 'match', 'once');
    target = string(regexp(rel, 'Target="([^"]+)"', 'tokens', 'once'));
    target = regexprep(target, '^/?xl/', '');
    xml = fileread(fullfile(tmp, 'xl', char(target)));
    % Attributes may end with "/" for empty self-closing cells: keep them separate,
    % otherwise the next cell would be swallowed.
    cells = regexp(xml, '<c r="([A-Z]+)(\d+)"((?:[^>]*?[^/>])?)>(.*?)</c>', 'tokens');
    empty = regexp(xml, '<c r="([A-Z]+)(\d+)"([^>]*?)/>', 'tokens');
    for k = 1:numel(empty)
        empty{k}{4} = '';
    end
    cells = [cells, empty];
    n = numel(cells);
    row = zeros(n, 1); col = zeros(n, 1);
    value = strings(n, 1); formula = strings(n, 1);
    for k = 1:n
        col(k) = colIndex(cells{k}{1});
        row(k) = str2double(cells{k}{2});
        attrs = cells{k}{3};
        inner = "";
        if numel(cells{k}) >= 4, inner = string(cells{k}{4}); end
        f = regexp(inner, '<f[^>]*>(.*?)</f>', 'tokens', 'once');
        if ~isempty(f), formula(k) = xmlUnescape(string(f{1})); end
        v = regexp(inner, '<v>(.*?)</v>', 'tokens', 'once');
        if ~isempty(v)
            value(k) = xmlUnescape(string(v{1}));
            if contains(attrs, 't="s"')
                value(k) = shared(str2double(value(k)) + 1);
            end
        else
            t = regexp(inner, '<t[^>]*>(.*?)</t>', 'tokens');
            if ~isempty(t)
                value(k) = xmlUnescape(strjoin(cellfun(@(x) string(x{1}), t), ""));
            else
                value(k) = missing;
            end
        end
    end
    sheets.(matlab.lang.makeValidName(name)) = struct('row', row, 'col', col, 'value', value, 'formula', formula);
end
end

function s = xmlUnescape(s)
s = replace(s, "&lt;", "<");
s = replace(s, "&gt;", ">");
s = replace(s, "&quot;", """");
s = replace(s, "&apos;", "'");
s = replace(s, "&amp;", "&");
end

function c = colIndex(letters)
letters = char(letters);
c = 0;
for k = 1:numel(letters)
    c = c * 26 + (double(letters(k)) - double('A') + 1);
end
end

function res = fitInteraction(y, subj, f1, f2, n1, n2)
%FITINTERACTION LMM y ~ f1 * f2 + (1|subject), REML, Satterthwaite df.
keep = ~isnan(y);
T = table(categorical(subj(keep)), categorical(f1(keep), levels1(n1)), categorical(f2(keep), levels2(n2)), y(keep), ...
    'VariableNames', {'subject', char(n1), char(n2), 'y'});
lme = fitlme(T, "y ~ " + n1 + " * " + n2 + " + (1|subject)", ...
    'FitMethod', 'REML', 'DummyVarCoding', 'reference');
[~, ~, st] = fixedEffects(lme, 'DFMethod', 'satterthwaite');
names = string(st.Name);
ix = find(contains(names, ":"));
assert(numel(ix) == 1, 'Expected one interaction term.');
res.n_obs = height(T);
res.n_subj = numel(unique(T.subject));
res.estimate = st.Estimate(ix);
res.se = st.SE(ix);
res.df = st.DF(ix);
res.t = st.tStat(ix);
res.p = st.pValue(ix);
res.lower = st.Lower(ix);
res.upper = st.Upper(ix);
res.table = st;
res.resid = residuals(lme);
end

function printInteraction(label, res, logScale)
fprintf('\n  %s: n = %d observations from %d participants\n', label, res.n_obs, res.n_subj);
disp(res.table);
fprintf('  %s interaction: estimate = %+.4f, 95%% CI [%+.4f, %+.4f], t(%.2f) = %.3f, p = %.4f\n', ...
    label, res.estimate, res.lower, res.upper, res.df, res.t, res.p);
if logScale
    fprintf('  %s interaction as percentage change: %+.1f%%, 95%% CI [%+.1f, %+.1f]\n', ...
        label, 100 * (exp(res.estimate) - 1), 100 * (exp(res.lower) - 1), 100 * (exp(res.upper) - 1));
end
end

function lv = levels1(n)
if n == "condition", lv = ["sham", "stim"]; else, lv = unique(n); end
end

function lv = levels2(n)
if n == "time"
    lv = ["pre", "post"];
elseif n == "sequence"
    lv = ["sham-first", "stim-first"];
else
    lv = [];
end
end

function pAdj = holm(p)
%HOLM Holm-adjusted p-values.
p = p(:);
m = numel(p);
[ps, order] = sort(p);
adj = zeros(m, 1);
running = 0;
for i = 1:m
    running = max(running, min(1, (m - i + 1) * ps(i)));
    adj(i) = running;
end
pAdj = zeros(m, 1);
pAdj(order) = adj;
end

function reportAll(D, subjects, voxels, dropOutliers, title)
fprintf('\n######################################################################\n');
fprintf('# %s\n', title);
fprintf('######################################################################\n');

fprintf('\n--- 1. Baseline paired t-tests, GABA+/tCr (pre-stimulation minus pre-sham) ---\n');
for v = voxels
    [preStim, preSham] = baselinePairs(D, subjects, v, dropOutliers);
    keep = ~isnan(preStim) & ~isnan(preSham);
    [~, p, ci, st] = ttest(preStim(keep), preSham(keep));
    fprintf('  %s: n = %d pairs, diff = %+.4f, 95%% CI [%+.4f, %+.4f], t(%g) = %.3f, p = %.4f\n', ...
        v, sum(keep), mean(preStim(keep) - preSham(keep)), ci(1), ci(2), st.df, st.tstat, p);
end

fprintf('\n--- 2. Carryover LMM on GABA+/tCr baselines: y ~ condition * sequence + (1|participant) ---\n');
for v = voxels
    x = D(D.voxel == v & D.time == "pre", :);
    y = x.gaba;
    if dropOutliers, y(x.outlier) = NaN; end
    res = fitInteraction(y, x.subject, x.condition, x.sequence, "condition", "sequence");
    printInteraction(v, res, false);
end

outcomes = ["gaba", "off", "log_ratio"];
labels = ["3. GABA+/tCr", "4. OFF-spectrum Glx/tCr", "5. log(Glx/GABA+)"];
for o = 1:numel(outcomes)
    fprintf('\n--- %s: y ~ condition * time + (1|participant) ---\n', labels(o));
    praw = nan(1, numel(voxels));
    for k = 1:numel(voxels)
        x = D(D.voxel == voxels(k), :);
        y = x.(outcomes(o));
        if dropOutliers, y(x.outlier) = NaN; end
        res = fitInteraction(y, x.subject, x.condition, x.time, "condition", "time");
        printInteraction(voxels(k), res, outcomes(o) == "log_ratio");
        praw(k) = res.p;
    end
    padj = holm(praw);
    txt = strings(1, numel(voxels));
    for k = 1:numel(voxels)
        txt(k) = sprintf('%s p = %.4f, Holm p = %.4f', voxels(k), praw(k), padj(k));
    end
    fprintf('  Holm-corrected interaction p across voxels: %s\n', strjoin(txt, '; '));
end
end

function [preStim, preSham] = baselinePairs(D, subjects, voxel, dropOutliers)
n = numel(subjects);
preStim = nan(n, 1); preSham = nan(n, 1);
for i = 1:n
    for c = ["stim", "sham"]
        k = D.subject == subjects(i) & D.voxel == voxel & D.time == "pre" & D.condition == c;
        y = D.gaba(k);
        if dropOutliers && D.outlier(k), y = NaN; end
        if c == "stim", preStim(i) = y; else, preSham(i) = y; end
    end
end
end

function g = skewnessType2(x)
%SKEWNESSTYPE2 Sample skewness with the bias correction used by SAS and SPSS.
x = x(~isnan(x));
n = numel(x);
m = mean(x);
s = sqrt(sum((x - m).^2) / n);
g = (sum((x - m).^3) / n) / s^3 * sqrt(n * (n - 1)) / (n - 2);
end

function reportDiagnostics(D, voxels)
fprintf('\n######################################################################\n');
fprintf('# DIAGNOSTICS: Glx/GABA+ before and after natural-log transformation\n');
fprintf('######################################################################\n');
for v = voxels
    x = D(D.voxel == v & ~isnan(D.log_ratio), :);
    for drop = [false, true]
        y = x;
        if drop, y = y(~y.outlier, :); end
        rRaw = fitInteraction(y.ratio, y.subject, y.condition, y.time, "condition", "time");
        rLog = fitInteraction(y.log_ratio, y.subject, y.condition, y.time, "condition", "time");
        [~, pRaw] = swtest(y.ratio);
        [~, pLog] = swtest(y.log_ratio);
        [~, pResRaw] = swtest(rRaw.resid);
        [~, pResLog] = swtest(rLog.resid);
        if drop, tag = "orange outliers excluded"; else, tag = "main analysis sample"; end
        fprintf('\n%s, %s (n = %d scans)\n', v, tag, height(y));
        fprintf('  Glx/GABA+      : range %.2f-%.2f, median %.2f, skewness %.2f, Shapiro-Wilk p = %.4g\n', ...
            min(y.ratio), max(y.ratio), median(y.ratio), skewnessType2(y.ratio), pRaw);
        fprintf('  log(Glx/GABA+) : range %.2f-%.2f, median %.2f, skewness %.2f, Shapiro-Wilk p = %.4g\n', ...
            min(y.log_ratio), max(y.log_ratio), median(y.log_ratio), skewnessType2(y.log_ratio), pLog);
        fprintf('  LMM residuals, raw ratio : skewness %.2f, Shapiro-Wilk p = %.4g\n', skewnessType2(rRaw.resid), pResRaw);
        fprintf('  LMM residuals, log ratio : skewness %.2f, Shapiro-Wilk p = %.4g\n', skewnessType2(rLog.resid), pResLog);
    end
end

fprintf('\n--- For comparison only: condition x time interaction on the untransformed Glx/GABA+ ratio ---\n');
praw = nan(1, numel(voxels));
for k = 1:numel(voxels)
    x = D(D.voxel == voxels(k), :);
    res = fitInteraction(x.ratio, x.subject, x.condition, x.time, "condition", "time");
    printInteraction(voxels(k), res, false);
    praw(k) = res.p;
end
padj = holm(praw);
fprintf('  Holm-corrected: %s\n', sprintf('%s Holm p = %.4f; %s Holm p = %.4f', voxels(1), padj(1), voxels(2), padj(2)));
end

function [W, p] = swtest(x)
%SWTEST Shapiro-Wilk test of normality (Royston, 1995), 3 <= n <= 5000.
x = sort(x(~isnan(x)));
n = numel(x);
m = norminv(((1:n)' - 3/8) / (n + 1/4));
mm = m' * m;
u = 1 / sqrt(n);
c = m / sqrt(mm);
cn = c(n);
a = zeros(n, 1);
a(n) = cn + 0.221157 * u - 0.147981 * u^2 - 2.071190 * u^3 + 4.434685 * u^4 - 2.706056 * u^5;
if n > 5
    a(n - 1) = c(n - 1) + 0.042981 * u - 0.293762 * u^2 - 1.752461 * u^3 + 5.682633 * u^4 - 3.582633 * u^5;
    phi = (mm - 2 * m(n)^2 - 2 * m(n - 1)^2) / (1 - 2 * a(n)^2 - 2 * a(n - 1)^2);
    a(1:n - 2) = m(1:n - 2) / sqrt(phi);
    a(n - 1:-1:2) = -a(2:n - 1);
else
    phi = (mm - 2 * m(n)^2) / (1 - 2 * a(n)^2);
    a(1:n - 1) = m(1:n - 1) / sqrt(phi);
    a(n:-1:2) = -a(1:n - 1);
end
a(1) = -a(n);
W = (a' * x)^2 / sum((x - mean(x)).^2);
if n == 3
    p = 6 / pi * (asin(sqrt(W)) - asin(sqrt(0.75)));
    return
end
ln = log(n);
if n <= 11
    gamma = -2.273 + 0.459 * n;
    mu = 0.5440 - 0.39978 * n + 0.025054 * n^2 - 0.0006714 * n^3;
    sigma = exp(1.3822 - 0.77857 * n + 0.062767 * n^2 - 0.0020322 * n^3);
    w = -log(gamma - log(1 - W));
else
    mu = -1.5861 - 0.31082 * ln - 0.083751 * ln^2 + 0.0038915 * ln^3;
    sigma = exp(-0.4803 - 0.082676 * ln + 0.0030302 * ln^2);
    w = log(1 - W);
end
p = 1 - normcdf(w, mu, sigma);
end

% ------------------------------------------------------------------------
% Notes
%   Input: the FIT folder of the MEGA-PRESS pipeline. results.csv gives
%   GABA+/tCr; OFF-spectrum Glx/tCr is read from <scan>/off/concentrations.csv
%   (metabolite / tCr, molality column) or, if that file is missing, from the
%   Metabolites_off sheet of the QC workbook. QC_FSL_MRS.xlsx (or .csv) gives
%   the QC decisions.
%   QC: a scan whose effective decision is in EXCLUDE_DECISIONS is excluded
%   from every analysis; a scan whose effective decision is in
%   OUTLIER_DECISIONS is kept in the main analysis and removed in the
%   sensitivity analysis. The same status applies to all values of the scan.
%   Scans with "Needs attention" and no manual decision are kept and listed.
%   Design: condition, time point and voxel are read from the acq- label of
%   the BIDS file name with the rules above. The session sequence is the
%   condition of the earliest session of each subject, or the sequence column
%   of DESIGN_FILE. DESIGN_FILE can also set condition, time and voxel.
%   Analyses, per voxel: paired t-test of the baseline (pre) difference
%   between conditions; linear mixed model for carryover; condition x time
%   linear mixed model for GABA+/tCr, OFF Glx/tCr and log(Glx/GABA+);
%   sensitivity analysis without outliers; model diagnostics. Mixed models
%   use REML and Satterthwaite degrees of freedom; p values of the
%   interaction are Holm-adjusted across voxels.
%   Output: mega_press_statistics_report.txt and mega_press_statistics_data.csv
%   in OUTPUT_DIR. Requires MATLAB with the Statistics and Machine Learning
%   Toolbox.
