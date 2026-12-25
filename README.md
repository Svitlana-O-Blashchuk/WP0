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

- leadfield_tdcs('data/sub-01/ses-1/anat/m2m_sub-01', 'caps/hd_cap_mni_space.csv', [], matlabToolsPath). 

- optimize_two_targets(leadfieldFile, targetRight, targetLeft, 'data/sub-01/ses-1/anat', 'sub-01', matlabToolsPath). Targets are the centres of mass of the right and left overlap clusters in
subject space (mm). Output: `optimization/sub-01_protocol.csv`.

- bash
simnibs_python simulate_actual_electrodes.py \
    --m2m data/sub-01/ses-1/anat/m2m_sub-01 \
    --protocol data/sub-01/ses-1/anat/optimization/sub-01_protocol.csv \
    --brainsight "recordings/sub-01/ses-2/NFT_Exported Electrodes.txt" \
    --output-dir recordings/sub-01/ses-2/simulation

- bash
simnibs_python roi_efield_metrics.py \
    --mesh recordings/sub-01/ses-2/simulation/subject_overlays/sub-01_TDCS_1_scalar_central.msh \
    --clusters-pos clusters.pos --cluster-codes 2=L_cluster,1=R_cluster \
    --m2m data/sub-01/ses-1/anat/m2m_sub-01 \
    --mni-mask L_MRS=masks/sub-01_L_space-spm152_mask.nii.gz \
    --output roi_metrics.csv

4. Tapping_statistics.m usage: edit `tapping_statistics.m` in MATLAB (requires Statistics and Machine Learning Toolbox) by setting `inputDir` (the folder containing `block_level.csv` produced by `score_finger_tapping.py`) and `outputDir`. Save and run in matlab. 

