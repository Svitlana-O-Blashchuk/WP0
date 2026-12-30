# WP0
1. Randomise_tdcs.m usage: in matlab run andomise_tdcs(nMales, nFemales, seed)
   
2. Score_finger_tapping.py usage: Put all raw PsychoPy `.csv` logs in one folder, then run: python score_finger_tapping.py --input-dir "path\to\raw data" --output-dir "path\to\scored". Add `--xlsx` at the end if you also want Excel (`.xlsx`) copies of the summary tables. The code creates `run_summary.csv` (one row per log file), `block_level.csv` (one row per block), `scoring_qc.csv`, plus per-block files in `cue_level/` and `block_summaries/` inside your output folder.
   
3. SimNIBS scripts: head model (charm_headmodel.m), leadfield (leadfield_tdcs.m), two-target optimization and cathodal protocol (optimize_two_targets.m), post-hoc simulation (simulate_actual_electrodes.py) and ROI metrics (roi_efield_metrics.py)

- charm_headmodel.m usage: open the **SimNIBS Command Prompt** and launch MATLAB from it (`matlab`). In matlab run:
  cd('/path/to/scripts')
  anatDir = '/path/to/data/sub-01/ses-1/anat';
  t1 = fullfile(anatDir, 'sub-01_ses-1_T1w.nii.gz');
  t2 = fullfile(anatDir, 'sub-01_ses-1_T2w.nii.gz');
  charm_headmodel('sub-01', t1, t2)
This creates `m2m_sub-01` inside `anatDir` (pass a 4th argument `outputDir` to save it elsewhere, and `true` as a 5th argument to overwrite an existing folder). On Windows, the output folder passed to `charm` cannot contain spaces.

- leadfield_tdcs.m usage: in MATLAB (started from the SimNIBS Command Prompt), run:
  cd('/path/to/scripts')
  m2mDir = '/path/to/data/sub-01/ses-1/anat/m2m_sub-01';
  capCsv = '/path/to/caps/hd_cap_mni_space.csv'; % A 74-electrode extended international 10–10 EEG cap layout (Soterix Medical HD-tDCS cap) can be found in the directory (soterix_mni_Space)
  matlabToolsPath = '/path/to/simnibs_env/Lib/site-packages/simnibs/matlab_tools';
  leadfield_tdcs(m2mDir, capCsv, [], matlabToolsPath)
This writes the leadfield HDF5 file to a `leadfield` folder next to `m2m_sub-01` (pass a 3rd argument `leadfieldDir` to save it elsewhere).

- optimize_two_targets.m usage: in MATLAB (started from the SimNIBS Command Prompt), run:
  cd('/path/to/scripts')
  leadfieldFile = '/path/to/data/sub-01/ses-1/anat/leadfield/sub-01_leadfield_EEG10-10_UI_Jurak_2007.hdf5';
  targetRight = [x, y, z]; % subject-space [x, y, z] in mm example [-56.6, -21.1, 22.4]
  targetLeft  = [x, y, z];
  outputDir   = '/path/to/data/sub-01/ses-1/anat';
  matlabToolsPath = '/path/to/simnibs_env/Lib/site-packages/simnibs/matlab_tools';
  optimize_two_targets(leadfieldFile, targetRight, targetLeft, outputDir, 'sub-01', matlabToolsPath)
This creates an `optimization` folder inside `outputDir` with `sub-01_protocol.csv` (cathodal currents in mA, zero-current electrodes removed).

- simulate_actual_electrodes.py usage: open the **SimNIBS Command Prompt** and run:
  cd /d "/path/to/scripts"
  simnibs_python simulate_actual_electrodes.py --m2m "/path/to/data/sub-01/ses-1/anat/m2m_sub-01" --protocol "/path/to/data/sub-01/ses-1/anat/optimization/sub-01_protocol.csv" --brainsight "/path/to/recordings/sub-01/ses-2/NFT_Exported Electrodes.txt" --output-dir "/path/to/recordings/sub-01/ses-2/simulation"
This simulates the post-hoc E-field at the Brainsight-recorded positions and writes `electrodes_used.csv` and `subject_overlays/*_central.msh` into `--output-dir` (use `--planned-positions` instead of `--brainsight` to simulate the theoretical 10-10 montage, or `--dry-run` to check electrode pairing only).

- roi_efield_metrics.py usage: ppen the **SimNIBS Command Prompt** and run:
  cd /d "/path/to/scripts"
  Option 1 — using cluster surface patches (clusters.pos):
  simnibs_python roi_efield_metrics.py --mesh "/path/to/simulation/subject_overlays/sub-01_TDCS_1_scalar_central.msh" --clusters-pos "/path/to/clusters.pos" --output "/path/to/roi_metrics.csv"
  Option 2 — using MNI-space NIfTI masks (e.g., overlap clusters or MRS voxels; warped to subject space via m2m/toMNI/Conform2MNI_nonl.nii.gz):
  simnibs_python roi_efield_metrics.py --mesh "/path/to/simulation/subject_overlays/sub-01_TDCS_1_scalar_central.msh" --m2m "/path/to/data/sub-01/ses-1/anat/m2m_sub-01" --mni-mask NAME_ROI="/path/to/NAME_mask_mni.nii.gz" --mni-mask NAME2_ROI="/path/to/NAME2_mask_mni.nii.gz" --output "/path/to/roi_metrics.csv"
Use `--mask NAME=FILE` instead of `--mni-mask` for NIfTI masks already in subject space; options can also be combined in a single run.

4. Tapping_statistics.m usage: edit `tapping_statistics.m` in MATLAB (requires Statistics and Machine Learning Toolbox) by setting `inputDir` (the folder containing `block_level.csv` produced by `score_finger_tapping.py`) and `outputDir`. Save and run in matlab.

5. fsl_mrs_megapress_pipeline.sh usage: Put all BIDS-named NIfTI files in one folder (no subfolders): the MEGA-PRESS spectra (`*_svs.nii.gz`), their matching water references (`*_ref.nii.gz`) and one T1w image per subject/session (`*_T1w.nii` or `*_T1w.nii.gz`). The spectra should contain interleaved OFF and ON transients along `DIM_DYN`, starting with OFF. At the top of the script, set `BIDS_DIR`, `DIFF_BASIS_DIR` and `OFF_BASIS_DIR` (basis sets in FSL-MRS JSON format), and set `N_WATER_TRANSIENTS` to the number of unique water transients. By default, the script keeps six metabolites from the DIFF basis and adds macromolecule peaks at 0.9 and 3.0 ppm. To use your own DIFF basis unchanged, set `DIFF_METABS=""` and `ADD_DIFF_MM=false`, and set `DIFF_MM_NAME` to the name of its 3.0 ppm macromolecule peak (or `""` if there is none). With FSL and FSL-MRS (tested with 2.4.12) available in the terminal, run: `bash fsl_mrs_megapress_pipeline.sh`. This preprocesses the spectra, segments the tissue and fits the DIFF and OFF spectra. Results are saved in `derivatives/fsl_mrs` inside `BIDS_DIR` (change `OUT_DIR` to save them elsewhere), with `FIT/results.csv` holding one row per scan. Rerunning the script skips steps that are already done.

7. fsl_mrs_megapress_qc.py usage: Run `python fsl_mrs_megapress_qc.py --fit-dir "/path/to/derivatives/fsl_mrs/FIT"` (requires Python 3.8 or newer, no extra packages). The script finds the FSL-MRS fits, reads BIDS labels such as `sub-`, `ses-` and `acq-` from the folder names, and loads the neighbouring `PREPROC` folder if there is one. It opens a viewer in your browser where you inspect the spectra and fits, rate each scan and run the metabolite QC. Group-based rules use all scans together by default. Click Save & Export to write `QC_FSL_MRS.xlsx` and `QC_FSL_MRS.csv` inside the FIT folder, or add `--batch` to export without opening the viewer. Thresholds can be changed at the top of the script.

8. mega_press_statistics.m usage: Open the script in MATLAB (requires the Statistics and Machine Learning Toolbox) and set `FIT_DIR` to the FIT folder created by `fsl_mrs_megapress_pipeline.sh`, which should also contain `QC_FSL_MRS.xlsx` from `fsl_mrs_megapress_qc.py`. Adjust `CONDITION_RULES`, `TIME_RULES`, `VOXEL_RULES` and `VOXELS` so they match the `acq-` labels in your file names, or give these labels in an optional `DESIGN_FILE` table. Save and run `mega_press_statistics`. Scans that failed QC are excluded, and outliers are removed only in the sensitivity analysis. For each voxel, the script tests baseline differences and carryover and fits condition × time linear mixed models for GABA+/tCr, OFF-spectrum Glx/tCr and Glx/GABA+. The results are printed and saved as `mega_press_statistics_report.txt` and `mega_press_statistics_data.csv` in `mega_press_statistics_output` next to the script (change `OUTPUT_DIR` to save them elsewhere).

9. baseline_correlations.m usage: Open the script in MATLAB (requires the Statistics and Machine Learning Toolbox; no SPM needed) and set `MRS_FIT_DIR` to the FIT folder from `fsl_mrs_megapress_pipeline.sh` (containing `results.csv` and `QC_FSL_MRS.xlsx` from `fsl_mrs_megapress_qc.py`), `BOLD_SOURCES` to your chronological SPM level-1 contrast folders, `ROI_MASKS` to your binary NIfTI cluster masks with their tier and matching MRS voxel, and `BEH_SOURCES` to the `score_finger_tapping.py` output. Add `BEH_SESSION_RULES` if behavioral logs are labelled by condition, and set `DESIGN_FILE` or `ACTIVE_PRE_DIR` and `SHAM_PRE_DIR` to specify the condition order. Save and run `baseline_correlations`. Leave `MRS_FIT_DIR` empty to run only the BOLD–behavior analysis. Results are printed and saved in `baseline_correlations_output` next to the script (change `OUTPUT_DIR` to save elsewhere).

