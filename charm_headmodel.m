function m2mDir = charm_headmodel(subjectID, t1Path, t2Path, outputDir, forceOverwrite)
%CHARM_HEADMODEL Build a subject-specific SimNIBS head model from T1- and T2-weighted images.
%
%   m2mDir = CHARM_HEADMODEL(subjectID, t1Path, t2Path)
%   m2mDir = CHARM_HEADMODEL(subjectID, t1Path, t2Path, outputDir)
%   m2mDir = CHARM_HEADMODEL(subjectID, t1Path, t2Path, outputDir, forceOverwrite)
%
%   Runs the SimNIBS charm pipeline (tested with SimNIBS v4.1.0):
%
%       charm <subjectID> <T1> <T2>
%
%   with the default charm settings (default charm.ini) and the Session-1
%   T1-weighted and T2-weighted images. charm writes the head model folder
%   m2m_<subjectID> (tetrahedral head mesh, tissue labels, EEG 10-10
%   positions and the subject-to-MNI deformations in toMNI/). The later
%   leadfield and simulations use the SimNIBS default tissue conductivities.
%
%   INPUTS
%     subjectID      - Subject identifier used by charm, e.g. 'sub-01'.
%                      The output folder is named m2m_<subjectID>.
%     t1Path         - Session-1 T1-weighted image (.nii or .nii.gz).
%     t2Path         - Session-1 T2-weighted image (.nii or .nii.gz).
%     outputDir      - (Optional) Folder in which m2m_<subjectID> is created.
%                      Default: the folder that contains the T1 image.
%     forceOverwrite - (Optional) Logical, default false. charm refuses to
%                      overwrite an existing m2m_<subjectID> folder unless
%                      this is true (adds charm option --forcerun).
%
%   OUTPUT
%     m2mDir         - Full path of the created m2m_<subjectID> folder.
%
%   REQUIREMENTS
%     The SimNIBS command-line tools (charm) must be on the system PATH
%     (start MATLAB from the SimNIBS command prompt). charm takes on the
%     order of hours per subject. Head models built with a SimNIBS version
%     newer than 4.5 use a different default atlas (--useatlasv1_0 selects
%     the atlas that was the default up to v4.5).
%
%   EXAMPLE
%     charm_headmodel('sub-01', 'data/sub-01/ses-1/anat/sub-01_ses-1_T1w.nii', ...
%                              'data/sub-01/ses-1/anat/sub-01_ses-1_T2w.nii');

% -------------------------------------------------------------------------
% 1. Input validation and defaults
% -------------------------------------------------------------------------
if nargin < 3
    error('charm_headmodel:NotEnoughInputs', 'subjectID, t1Path and t2Path are required.');
end
subjectID = char(subjectID);
t1Path = char(t1Path);
t2Path = char(t2Path);

if ~isfile(t1Path)
    error('charm_headmodel:MissingT1', 'T1 image not found: %s', t1Path);
end
if ~isfile(t2Path)
    error('charm_headmodel:MissingT2', 'T2 image not found: %s', t2Path);
end

if nargin < 4 || isempty(outputDir)
    outputDir = fileparts(t1Path);
    if isempty(outputDir)
        outputDir = pwd;
    end
end
outputDir = char(outputDir);
if ~isfolder(outputDir)
    mkdir(outputDir);
end

if nargin < 5 || isempty(forceOverwrite)
    forceOverwrite = false;
end

m2mDir = fullfile(outputDir, ['m2m_' subjectID]);
if isfolder(m2mDir) && ~forceOverwrite
    error('charm_headmodel:Exists', ...
        '%s already exists. Set forceOverwrite = true to rerun charm.', m2mDir);
end

% -------------------------------------------------------------------------
% 2. Check that charm is available
% -------------------------------------------------------------------------
if ispc
    [status, ~] = system('where charm');
else
    [status, ~] = system('command -v charm');
end
if status ~= 0
    error('charm_headmodel:NoCharm', ...
        'The charm command was not found on the PATH. Start MATLAB from the SimNIBS environment.');
end

% -------------------------------------------------------------------------
% 3. Run charm with the Session-1 T1 and T2 (default settings)
% -------------------------------------------------------------------------
% Use absolute paths so the command does not depend on the working folder.
t1Abs = absolutePath(t1Path);
t2Abs = absolutePath(t2Path);

cmd = sprintf('charm "%s" "%s" "%s"', subjectID, t1Abs, t2Abs);
if forceOverwrite
    cmd = [cmd ' --forcerun'];
end

oldDir = pwd;
cleanup = onCleanup(@() cd(oldDir));
cd(outputDir);
fprintf('Running: %s\n  in %s\n', cmd, outputDir);
[status, output] = system(cmd, '-echo');
if status ~= 0
    error('charm_headmodel:CharmFailed', 'charm failed (status %d):\n%s', status, output);
end

% -------------------------------------------------------------------------
% 4. Check the result
% -------------------------------------------------------------------------
if ~isfolder(m2mDir)
    error('charm_headmodel:NoOutput', 'charm finished but %s was not created.', m2mDir);
end
fprintf('Head model written to %s\n', m2mDir);
end

function p = absolutePath(p)
%ABSOLUTEPATH Return the absolute path of an existing file.
[ok, info] = fileattrib(p);
if ~ok
    error('charm_headmodel:BadPath', 'Could not resolve path: %s', p);
end
p = info.Name;
end
