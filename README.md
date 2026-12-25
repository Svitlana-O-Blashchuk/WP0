# WP0
1. Randomise_tdcs.m usage: in matlab run andomise_tdcs(nMales, nFemales, seed)
2. Score_finger_tapping.py usage: Put all raw PsychoPy `.csv` logs in one folder, then run: python score_finger_tapping.py --input-dir "path\to\raw data" --output-dir "path\to\scored". Add `--xlsx` at the end if you also want Excel (`.xlsx`) copies of the summary tables. The code creates `run_summary.csv` (one row per log file), `block_level.csv` (one row per block), `scoring_qc.csv`, plus per-block files in `cue_level/` and `block_summaries/` inside your output folder.
3. SimNIBS scripts: head model (charm_headmodel.m), leadfield (leadfield_tdcs.m), two-target optimization and cathodal protocol (optimize_two_targets.m), post-hoc simulation (simulate_actual_electrodes.py) and ROI metrics (roi_efield_metrics.py)
Usage:

- charm_headmodel('sub-01', 'data/sub-01/ses-1/anat/sub-01_ses-1_T1w.nii', 'data/sub-01/ses-1/anat/sub-01_ses-1_T2w.nii'). Creates `m2m_sub-01` in the folder of the T1 image.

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


