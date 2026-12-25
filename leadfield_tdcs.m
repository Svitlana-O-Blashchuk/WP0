function leadfieldFile = leadfield_tdcs(m2mDir, eegCapMniCsv, leadfieldDir, matlabToolsPath)
%LEADFIELD_TDCS Compute the tDCS leadfield for 12 x 12 mm HD electrodes.
%
%   leadfieldFile = LEADFIELD_TDCS(m2mDir)
%   leadfieldFile = LEADFIELD_TDCS(m2mDir, eegCapMniCsv)
%   leadfieldFile = LEADFIELD_TDCS(m2mDir, eegCapMniCsv, leadfieldDir)
%   leadfieldFile = LEADFIELD_TDCS(m2mDir, eegCapMniCsv, leadfieldDir, matlabToolsPath)
%
%   Computes a tDCS leadfield (SimNIBS TDCSLEADFIELD) on a charm head model,
%   using 12 x 12 mm elliptical electrodes (4 mm default thickness), which
%   match the HD electrodes. The leadfield is the input of the electrode
%   optimization (optimize_two_targets.m).
%
%   If a cap file is given, the electrode positions of the EEG cap stored in
%   the head model (m2m_<ID>/eeg_positions/EEG10-10_UI_Jurak_2007.csv) are
%   replaced by the positions of that cap, transformed from MNI space to the
%   subject with mni2subject_coords. In the original analysis the cap was the
%   electrode layout of the HD-tDCS system (74 positions, stored in MNI
%   space). If no cap file is given, the EEG positions already present in the
%   head model are used.
%
%   INPUTS
%     m2mDir          - charm head model folder, m2m_<subjectID>.
%     eegCapMniCsv    - (Optional) EEG cap positions in MNI space, SimNIBS CSV
%                       format: Type, x, y, z, name. Default: '' (keep the
%                       positions already in the head model).
%     leadfieldDir    - (Optional) Output folder. Default: 'leadfield' next to
%                       the m2m folder.
%     matlabToolsPath - (Optional) SimNIBS matlab_tools folder, e.g.
%                       '<simnibs_env>/Lib/site-packages/simnibs/matlab_tools'.
%                       Added to the MATLAB path. Default: '' (already on path).
%
%   OUTPUT
%     leadfieldFile   - Path of the leadfield HDF5 file
%                       (<mesh name>_leadfield_EEG10-10_UI_Jurak_2007.hdf5).
%
%   REQUIREMENTS
%     SimNIBS MATLAB tools (tested with SimNIBS v4.1.0) and, when a cap file
%     is given, mni2subject_coords on the system PATH.
%
%   EXAMPLE
%     leadfield_tdcs('data/sub-01/ses-1/anat/m2m_sub-01', 'caps/hd_cap_mni_space.csv');

% -------------------------------------------------------------------------
% 1. Settings (as used for the leadfield computation)
% -------------------------------------------------------------------------
ELECTRODE_DIMENSIONS_MM = [12, 12];   % 12 x 12 mm electrodes, matching the HD electrodes
SOLVER_OPTIONS          = 'pardiso';  % direct solver used for the leadfield
EEG_CAP_NAME            = 'EEG10-10_UI_Jurak_2007';  % cap file name used by SimNIBS

% -------------------------------------------------------------------------
% 2. Input validation and defaults
% -------------------------------------------------------------------------
if nargin < 1 || isempty(m2mDir)
    error('leadfield_tdcs:NoHeadModel', 'm2mDir is required.');
end
m2mDir = char(m2mDir);
if ~isfolder(m2mDir)
    error('leadfield_tdcs:MissingHeadModel', 'Head model folder not found: %s', m2mDir);
end
if nargin < 2 || isempty(eegCapMniCsv)
    eegCapMniCsv = '';
end
eegCapMniCsv = char(eegCapMniCsv);
if ~isempty(eegCapMniCsv) && ~isfile(eegCapMniCsv)
    error('leadfield_tdcs:MissingCap', 'EEG cap file not found: %s', eegCapMniCsv);
end
if nargin < 3 || isempty(leadfieldDir)
    leadfieldDir = fullfile(fileparts(stripTrailingSep(m2mDir)), 'leadfield');
end
leadfieldDir = char(leadfieldDir);
if nargin >= 4 && ~isempty(matlabToolsPath)
    addpath(char(matlabToolsPath));
end
if exist('sim_struct', 'file') ~= 2 || exist('run_simnibs', 'file') ~= 2
    error('leadfield_tdcs:NoSimNIBS', ...
        'SimNIBS MATLAB tools not found. Pass matlabToolsPath or add them to the MATLAB path.');
end

% -------------------------------------------------------------------------
% 3. Optional: put the HD electrode layout into the head model
% -------------------------------------------------------------------------
eegFolder = fullfile(m2mDir, 'eeg_positions');
if ~isempty(eegCapMniCsv)
    % Remove the default cap files so that the transformed cap replaces them.
    for ext = {'.csv', '.geo'}
        f = fullfile(eegFolder, [EEG_CAP_NAME ext{1}]);
        if isfile(f)
            delete(f);
        end
    end
    outputCsv = fullfile(eegFolder, [EEG_CAP_NAME '.csv']);
    cmd = sprintf('mni2subject_coords -m "%s" -s "%s" -o "%s"', ...
        m2mDir, eegCapMniCsv, outputCsv);
    fprintf('Running: %s\n', cmd);
    [status, output] = system(cmd);
    if status ~= 0
        error('leadfield_tdcs:CapTransformFailed', ...
            'mni2subject_coords failed (status %d):\n%s', status, output);
    end
end

% -------------------------------------------------------------------------
% 4. Compute the tDCS leadfield
% -------------------------------------------------------------------------
tdcsLf = sim_struct('TDCSLEADFIELD');
tdcsLf.subpath = m2mDir;
tdcsLf.pathfem = leadfieldDir;
tdcsLf.electrode.dimensions = ELECTRODE_DIMENSIONS_MM;
tdcsLf.solver_options = SOLVER_OPTIONS;
run_simnibs(tdcsLf);

% -------------------------------------------------------------------------
% 5. Locate the leadfield file
% -------------------------------------------------------------------------
listing = dir(fullfile(leadfieldDir, '*_leadfield_*.hdf5'));
if isempty(listing)
    error('leadfield_tdcs:NoLeadfield', 'No leadfield HDF5 file found in %s', leadfieldDir);
end
leadfieldFile = fullfile(listing(1).folder, listing(1).name);
fprintf('Leadfield written to %s\n', leadfieldFile);
end

function p = stripTrailingSep(p)
p = char(p);
while numel(p) > 1 && (p(end) == '/' || p(end) == '\')
    p(end) = [];
end
end
