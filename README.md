# WP0
1. Randomise_tdcs.m usage: in matlab run andomise_tdcs(nMales, nFemales, seed)
2. Score_finger_tapping.py usage: Put all raw PsychoPy `.csv` logs in one folder, then run: python score_finger_tapping.py --input-dir "path\to\raw data" --output-dir "path\to\scored". Add `--xlsx` at the end if you also want Excel (`.xlsx`) copies of the summary tables. The code creates `run_summary.csv` (one row per log file), `block_level.csv` (one row per block), `scoring_qc.csv`, plus per-block files in `cue_level/` and `block_summaries/` inside your output folder.
