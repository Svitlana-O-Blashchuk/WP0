#!/bin/bash
# MEGA-PRESS preprocessing and fitting pipeline (FSL-MRS 2.4.12).
# How to use:
#   1. Put all BIDS-named NIfTI files in BIDS_DIR (*_svs.nii.gz, *_ref.nii.gz, *_T1w.nii*).
#   2. Set the paths and settings below.
#   3. Run:  bash fsl_mrs_megapress_pipeline.sh

# --- Paths ---
BIDS_DIR="/path/to/bids"                                 # Flat folder with BIDS-named NIfTI files
OUT_DIR="${BIDS_DIR}/derivatives/fsl_mrs"                # Output folder
DIFF_BASIS_DIR="/path/to/DIFF basis in FSL-MRS JSON"     # DIFF basis in FSL-MRS JSON format
OFF_BASIS_DIR="/path/to/OFF basis in FSL-MRS JSON"       # Edit-OFF basis in FSL-MRS JSON format

# --- BIDS filename patterns ---
SVS_SUFFIX="_svs.nii.gz"
REF_SUFFIX="_ref.nii.gz"
T1W_PATTERN="*_T1w.nii*"

# --- Pipeline settings ---
N_WATER_TRANSIENTS=16                                    # Unique water transients in reference
OUTLIER_SD=4                                             # Paired outlier threshold (SD)
OUTLIER_PPM_MIN=1.9
OUTLIER_PPM_MAX=4.2
N_SEG_JOBS=6                                             # Parallel svs_segment jobs
DIFF_MM_NAME="MM30"                                      # Co-edited 3 ppm MM name in DIFF basis (or "" if none)

# --- Optional: build the DIFF basis from DIFF_BASIS_DIR ---
DIFF_METABS="GABA Glu Gln GSH NAA NAAG"                  # Metabolites kept from DIFF_BASIS_DIR ("" = keep all)
ADD_DIFF_MM=true                                         # true = add MM09 and MM30 with basis_tools
MM09_PPM=0.915
MM09_PROTONS=3
MM09_SIGMA=34.11
MM09_TARGET_SCALE=0.0027519

MM30_PPM=3.0
MM30_PROTONS=2
MM30_SIGMA=43.98
MM30_TARGET_SCALE=0.0016167

# ========================== END USER CONFIGURATION ===========================

PREPROC_DIR="${OUT_DIR}/PREPROC"
TMP_DIR="${OUT_DIR}/PREPROC_tmp"
SEG_DIR="${OUT_DIR}/SEG"
FIT_DIR="${OUT_DIR}/FIT"

mkdir -p "$PREPROC_DIR" "$TMP_DIR" "$SEG_DIR" "$FIT_DIR"

need_cmd() {
  command -v "$1" >/dev/null 2>&1 || { echo "ERROR: '$1' not found on PATH. Activate the FSL-MRS environment first."; exit 1; }
}

need_cmd mrs_tools
need_cmd fsl_mrs_proc
need_cmd fsl_mrs_preproc_edit
need_cmd svs_segment
need_cmd fsl_mrs
{ [ "$ADD_DIFF_MM" = true ] || [ -n "$DIFF_METABS" ]; } && need_cmd basis_tools

for d in "$BIDS_DIR" "$DIFF_BASIS_DIR" "$OFF_BASIS_DIR"; do
  if [ ! -d "$d" ]; then
    echo "ERROR: directory does not exist: $d"
    exit 1
  fi
done

# Optional step: keep DIFF_METABS and/or add MM09 and MM30 (skipped if already built).
ACTIVE_DIFF_BASIS="$DIFF_BASIS_DIR"
if [ -n "$DIFF_METABS" ] || [ "$ADD_DIFF_MM" = true ]; then
  ACTIVE_DIFF_BASIS="${OUT_DIR}/BASIS/diff"
  BASIS_TMP="${OUT_DIR}/BASIS/tmp"
  if [ -f "$ACTIVE_DIFF_BASIS/done.txt" ]; then
    echo "SKIP basis ($ACTIVE_DIFF_BASIS already built)"
  else
    echo "STEP 0: DIFF basis"
    rm -rf "$ACTIVE_DIFF_BASIS" "$BASIS_TMP"
    mkdir -p "$ACTIVE_DIFF_BASIS" "$BASIS_TMP/a" "$BASIS_TMP/b"
    if [ -n "$DIFF_METABS" ]; then
      for m in $DIFF_METABS; do
        if [ ! -f "$DIFF_BASIS_DIR/$m.json" ]; then
          echo "ERROR: missing $DIFF_BASIS_DIR/$m.json"
          exit 1
        fi
        cp "$DIFF_BASIS_DIR/$m.json" "$BASIS_TMP/a/"
      done
    else
      cp "$DIFF_BASIS_DIR"/*.json "$BASIS_TMP/a/"
    fi
    if [ "$ADD_DIFF_MM" = true ]; then
      basis_tools add_peak \
        "$BASIS_TMP/a" \
        "$BASIS_TMP/b" \
        "$MM09_PPM" \
        "$MM09_PROTONS" \
        --sigma "$MM09_SIGMA"
      basis_tools add_peak \
        "$BASIS_TMP/b" \
        "$ACTIVE_DIFF_BASIS" \
        "$MM30_PPM" \
        "$MM30_PROTONS" \
        --sigma "$MM30_SIGMA"
      basis_tools scale \
        "$ACTIVE_DIFF_BASIS" \
        MM09 \
        "$ACTIVE_DIFF_BASIS" \
        --target_scale "$MM09_TARGET_SCALE"
      basis_tools scale \
        "$ACTIVE_DIFF_BASIS" \
        MM30 \
        "$ACTIVE_DIFF_BASIS" \
        --target_scale "$MM30_TARGET_SCALE"
    else
      cp "$BASIS_TMP/a"/*.json "$ACTIVE_DIFF_BASIS/"
    fi
    rm -rf "$BASIS_TMP"
    basis_tools info "$ACTIVE_DIFF_BASIS"
    date > "$ACTIVE_DIFF_BASIS/done.txt"
  fi
fi

# Number of transients along DIM_DYN. Returns 1 if the file has no DIM_DYN.
dyn_count() {
  local info tags shape idx
  info=$(mrs_tools info "$1" 2>/dev/null)
  tags=$(printf '%s\n' "$info" | sed -n 's/^Dimension tags: //p')
  shape=$(printf '%s\n' "$info" | sed -n 's/^Data shape (//p' | tr -d ')')
  if [[ "$tags" != *DIM_DYN* ]]; then
    echo 1
    return 0
  fi
  tags=${tags//[/}
  tags=${tags//]/}
  tags=${tags//\'/}
  tags=${tags// /}
  local IFS=','
  read -r -a tagarr <<< "$tags"
  read -r -a dims <<< "$shape"
  idx=0
  local i
  for i in "${!tagarr[@]}"; do
    if [ "${tagarr[$i]}" = "DIM_DYN" ]; then
      idx=$((i + 4))
      break
    fi
  done
  echo "${dims[$idx]}" | tr -d ' '
}

# Subject(+session) prefix from a BIDS scan name, e.g. sub-01_ses-2 or sub-01.
session_key_of() {
  local n="$1"
  local subj="" sess=""
  [[ "$n" =~ (sub-[A-Za-z0-9]+) ]] && subj="${BASH_REMATCH[1]}"
  [[ "$n" =~ (ses-[A-Za-z0-9]+) ]] && sess="${BASH_REMATCH[1]}"
  if [ -n "$subj" ] && [ -n "$sess" ]; then
    echo "${subj}_${sess}"
  elif [ -n "$subj" ]; then
    echo "$subj"
  else
    echo "$n"
  fi
}

# Collect metabolite files from the flat BIDS_DIR.
shopt -s nullglob
SVS_FILES=( "$BIDS_DIR"/*${SVS_SUFFIX} )
shopt -u nullglob

if [ "${#SVS_FILES[@]}" -eq 0 ]; then
  echo "ERROR: no files matching *${SVS_SUFFIX} in $BIDS_DIR"
  exit 1
fi
echo "Found ${#SVS_FILES[@]} metabolite file(s)"

# -----------------------------------------------------------------------------
# 1) Preprocessing
# -----------------------------------------------------------------------------
echo "STEP 1: preprocessing"
for s in "${SVS_FILES[@]}"; do
  n=$(basename "$s" "$SVS_SUFFIX")
  out="$PREPROC_DIR/$n"
  tmp="$TMP_DIR/$n"
  ref="${s%"$SVS_SUFFIX"}${REF_SUFFIX}"

  if [ -f "$out/diff.nii.gz" ]; then
    echo "SKIP $n"
    continue
  fi
  if [ ! -f "$ref" ]; then
    echo "FAILED $n (missing water reference $ref)" | tee -a "$PREPROC_DIR/failed.log"
    continue
  fi

  echo "RUN  $n"
  rm -rf "$tmp"
  mkdir -p "$tmp/w" "$PREPROC_DIR"
  exec 3>&2 2>> "$tmp/log.txt"

  N=$(dyn_count "$s")
  NW=$(dyn_count "$ref")

  # Water reference.
  # Some water reference files store each unique transient several times.
  # If the reference has more than N_WATER_TRANSIENTS dynamics and that count is
  # divisible by N_WATER_TRANSIENTS, keep every (NW / N_WATER_TRANSIENTS)-th one.
  # If it already has N_WATER_TRANSIENTS or fewer (or no DIM_DYN), use it as is.
  if [ "$NW" -gt "$N_WATER_TRANSIENTS" ] && [ $((NW % N_WATER_TRANSIENTS)) -eq 0 ]; then
    step=$((NW / N_WATER_TRANSIENTS))
    mrs_tools split \
      --file "$ref" \
      --dim DIM_DYN \
      --indices $(seq -s ' ' 0 "$step" $((N_WATER_TRANSIENTS * step - 1))) \
      --output "$tmp/w" \
      --filename w
    wref="$tmp/w/w_selected.nii.gz"
  elif [ "$NW" -le "$N_WATER_TRANSIENTS" ]; then
    wref="$ref"
  else
    exec 2>&3
    echo "FAILED $n (water reference has $NW transients, not divisible by $N_WATER_TRANSIENTS)" | tee -a "$PREPROC_DIR/failed.log"
    continue
  fi

  if [ -z "$N" ] || [ "$N" -lt 2 ]; then
    exec 2>&3
    echo "FAILED $n (metabolite file has no interleaved dynamics)" | tee -a "$PREPROC_DIR/failed.log"
    continue
  fi

  # Separate even transients (edit-OFF, index 0) and odd transients (edit-ON, index 1).
  for f in off:0 on:1; do
    e=${f##*:}
    f=${f%%:*}
    mkdir -p "$tmp/$f"
    mrs_tools split \
      --file "$s" \
      --dim DIM_DYN \
      --indices $(seq -s ' ' "$e" 2 $((N - 1))) \
      --output "$tmp/$f" \
      --filename "$f"
    # Outliers in OFF and in ON separately. The FAIL file lists the bad pair indices.
    fsl_mrs_proc unlike \
      --file "$tmp/$f/${f}_selected.nii.gz" \
      --output "$tmp/u_$f" \
      --filename "$f" \
      --sd "$OUTLIER_SD" \
      --ppm "$OUTLIER_PPM_MIN" "$OUTLIER_PPM_MAX" \
      --overwrite \
      --outputbad
  done

  # Bad pairs = union of the bad OFF and bad ON indices.
  bad=$(for f in off on; do
    [ -f "$tmp/u_$f/${f}_FAIL.nii.gz" ] && gunzip -c "$tmp/u_$f/${f}_FAIL.nii.gz" \
      | grep -a -o '"DIM_DYN Indices": {"Value": \[[^]]*\]' \
      | sed 's/.*\[//; s/\]//; s/,/ /g'
  done | tr ' ' '\n' | sed '/^$/d' | sort -nu | tr '\n' ' ')
  echo "   bad pairs: ${bad:-none}"

  # Drop the bad pairs from OFF and ON (kept part = _others). With no bad pairs, keep all.
  for f in off on; do
    mkdir -p "$tmp/k_$f"
    if [ -n "$bad" ]; then
      mrs_tools split \
        --file "$tmp/$f/${f}_selected.nii.gz" \
        --dim DIM_DYN \
        --indices $bad \
        --output "$tmp/k_$f" \
        --filename "$f"
      mv "$tmp/k_$f/${f}_others.nii.gz" "$tmp/k_$f/keep.nii.gz"
    else
      cp "$tmp/$f/${f}_selected.nii.gz" "$tmp/k_$f/keep.nii.gz"
    fi
  done

  # Join OFF (edit index 0) and ON (edit index 1) into a DIM_EDIT dimension.
  mkdir -p "$tmp/m"
  mrs_tools merge \
    --files "$tmp/k_off/keep.nii.gz" "$tmp/k_on/keep.nii.gz" \
    --dim DIM_EDIT \
    --newaxis \
    --output "$tmp/m" \
    --filename svs

  # Align, average, eddy-current correction (water), residual water removal,
  # creatine referencing, phasing, ON/OFF alignment, difference spectrum.
  fsl_mrs_preproc_edit \
    --data "$tmp/m/svs.nii.gz" \
    --reference "$wref" \
    --output "$out" \
    --remove-water \
    --report \
    --overwrite >> "$tmp/log.txt" 2>&1

  exec 2>&3
  if [ ! -f "$out/diff.nii.gz" ]; then
    echo "FAILED $n (see $tmp/log.txt)" | tee -a "$PREPROC_DIR/failed.log"
    rm -rf "$out"
  fi
done

# -----------------------------------------------------------------------------
# 2) Tissue segmentation, one fsl_anat per subject/session
# -----------------------------------------------------------------------------
echo "STEP 2: tissue segmentation"

find_t1() {
  local seskey="$1"
  local t1=""
  shopt -s nullglob
  local cands=(
    "$BIDS_DIR/${seskey}_${T1W_PATTERN#*_}"
    "$BIDS_DIR/${seskey}_"$T1W_PATTERN
  )
  shopt -u nullglob
  local c
  for c in "${cands[@]}"; do
    case "$c" in
      *.nii|*.nii.gz) t1="$c"; break ;;
    esac
  done
  echo "$t1"
}

segment_session() {
  local seskey="$1"
  local segdir="$SEG_DIR/$seskey"
  local anat="$segdir/fsl_anat.anat"
  local t1 in n
  t1=$(find_t1 "$seskey")
  mkdir -p "$segdir"

  shopt -s nullglob
  local scans=( "$PREPROC_DIR/${seskey}_"*/ "$PREPROC_DIR/${seskey}/" )
  shopt -u nullglob
  for in in "${scans[@]}"; do
    in="${in%/}"
    n=$(basename "$in")
    if [ -f "$segdir/${n}_segmentation.json" ]; then echo "SKIP segmentation $n"; continue; fi
    [ -f "$in/diff.nii.gz" ] || continue
    if [ -z "$t1" ]; then
      echo "FAILED $n (no T1w matching ${seskey} in $BIDS_DIR)" | tee -a "$FIT_DIR/failed.log"
      continue
    fi
    # First voxel: fsl_anat on the T1. Later voxels in the same session reuse it.
    if [ -f "$anat/T1_fast_pve_2.nii.gz" ]; then
      svs_segment \
        "$in/diff.nii.gz" \
        --anat "$anat" \
        --output "$segdir" \
        --filename "$n" > "$segdir/$n.log" 2>&1 \
        || echo "FAILED $n (segmentation, see $segdir/$n.log)" | tee -a "$FIT_DIR/failed.log"
    else
      rm -rf "$anat"
      svs_segment \
        "$in/diff.nii.gz" \
        --t1 "$t1" \
        --output "$segdir" \
        --filename "$n" > "$segdir/$n.log" 2>&1 \
        || echo "FAILED $n (segmentation, see $segdir/$n.log)" | tee -a "$FIT_DIR/failed.log"
    fi
  done
}

# Unique subject/session keys across discovered scans.
declare -A SEEN_SES=()
for s in "${SVS_FILES[@]}"; do
  n=$(basename "$s" "$SVS_SUFFIX")
  seskey=$(session_key_of "$n")
  [ -n "${SEEN_SES[$seskey]:-}" ] && continue
  SEEN_SES[$seskey]=1
  echo "SEGMENT $seskey"
  segment_session "$seskey" &
  while [ "$(jobs -r | wc -l)" -ge "$N_SEG_JOBS" ]; do sleep 5; done
done
wait

# -----------------------------------------------------------------------------
# 3) Fitting
# -----------------------------------------------------------------------------
echo "STEP 3: fitting"
GABA_COMBINE_ARGS=()
GABA_KEY="GABA"
if [ -n "$DIFF_MM_NAME" ]; then
  GABA_COMBINE_ARGS=( --combine GABA "$DIFF_MM_NAME" )
  GABA_KEY="GABA+${DIFF_MM_NAME}"
fi

for s in "${SVS_FILES[@]}"; do
  n=$(basename "$s" "$SVS_SUFFIX")
  seskey=$(session_key_of "$n")
  in="$PREPROC_DIR/$n"
  out="$FIT_DIR/$n"
  segdir="$SEG_DIR/$seskey"
  segjson="$segdir/${n}_segmentation.json"

  # Skip scans already fitted with tissue correction.
  if grep -qs "GABA+/H2O" "$out/ratios.csv"; then
    echo "SKIP $n"
    continue
  fi
  [ -f "$in/diff.nii.gz" ] || continue
  if [ ! -f "$segjson" ]; then
    echo "FAILED $n (no tissue segmentation, see $segdir)" | tee -a "$FIT_DIR/failed.log"
    continue
  fi

  echo "FIT  $n"
  t1=$(find_t1 "$seskey")
  mkdir -p "$out"
  rm -f "$out/ratios.csv"
  {
    # Difference (ON-OFF) spectrum: GABA+ and Glx. Metropolis-Hastings.
    fsl_mrs \
      --data "$in/diff.nii.gz" \
      --basis "$ACTIVE_DIFF_BASIS" \
      --output "$out/diff" \
      --algo MH \
      --h2o "$in/wref.nii.gz" \
      --tissue_frac "$segjson" \
      --t1 "$t1" \
      --internal_ref NAA NAAG \
      --combine NAA NAAG \
      "${GABA_COMBINE_ARGS[@]}" \
      --combine Glu Gln \
      --report \
      --overwrite &&
    # Edit-OFF spectrum: tCr (Cr+PCr). Default Newton algorithm.
    fsl_mrs \
      --data "$in/edit_0.nii.gz" \
      --basis "$OFF_BASIS_DIR" \
      --output "$out/off" \
      --h2o "$in/wref.nii.gz" \
      --tissue_frac "$segjson" \
      --t1 "$t1" \
      --combine Cr PCr \
      --combine NAA NAAG \
      --combine Glu Gln \
      --combine GPC PCh \
      --report \
      --overwrite
  } > "$out/log.txt" 2>&1 || { echo "FAILED $n (see $out/log.txt)" | tee -a "$FIT_DIR/failed.log"; continue; }

  # Subject and session labels from the BIDS filename
  subj="n/a"
  sess="n/a"
  [[ "$n" =~ (sub-[A-Za-z0-9]+) ]] && subj="${BASH_REMATCH[1]}"
  [[ "$n" =~ (ses-[A-Za-z0-9]+) ]] && sess="${BASH_REMATCH[1]}"

  # Ratios and tissue-corrected water-referenced concentrations.
  # concentrations.csv columns: 1 name, 2 raw mean, 5 molarity mean, 6 raw std
  v() { awk -F, -v k="$2" -v c="$3" '$1==k{print $c}' "$out/$1/concentrations.csv"; }
  f() { awk -F, -v k="$1" '$1==k{print $3}' "$out/diff/quantification_info.csv"; }
  mm_val="0"
  [ -n "$DIFF_MM_NAME" ] && mm_val=$(v diff "$DIFF_MM_NAME" 5)
  awk -v subj="$subj" -v sess="$sess" -v n="$n" \
      -v g=$(v diff "$GABA_KEY" 5) \
      -v x=$(v diff Glu+Gln 5) \
      -v t=$(v off Cr+PCr 5) \
      -v m="${mm_val:-0}" \
      -v gs=$(v diff "$GABA_KEY" 6) \
      -v gr=$(v diff "$GABA_KEY" 2) \
      -v xs=$(v diff Glu+Gln 6) \
      -v xr=$(v diff Glu+Gln 2) \
      -v ts=$(v off Cr+PCr 6) \
      -v tr=$(v off Cr+PCr 2) \
      -v fgm=$(f GM) -v fwm=$(f WM) -v fcsf=$(f CSF) 'BEGIN{
    print "subject,session,scan,GABA+/tCr,Glx/tCr,MM_%_of_GABA+,CRLB_GABA+_%,CRLB_Glx_%,CRLB_tCr_%,GABA+/H2O,Glx/H2O,GM,WM,CSF"
    printf "%s,%s,%s,%.4f,%.4f,%.0f,%.1f,%.1f,%.1f,%.4f,%.4f,%.3f,%.3f,%.3f\n", subj, sess, n, g/t, x/t, (g>0 ? 100*m/g : 0), 100*gs/gr, 100*xs/xr, 100*ts/tr, g, x, fgm, fwm, fcsf }' > "$out/ratios.csv"
done

# -----------------------------------------------------------------------------
# 4) One table with all scans
# -----------------------------------------------------------------------------
mapfile -t ratio_files < <(find "$FIT_DIR" -name ratios.csv | sort)
if [ "${#ratio_files[@]}" -gt 0 ]; then
  {
    head -1 "${ratio_files[0]}"
    for rf in "${ratio_files[@]}"; do tail -n 1 "$rf"; done
  } > "$FIT_DIR/results.csv"
  echo "DONE: $FIT_DIR/results.csv"
else
  echo "DONE: no ratios.csv files were written"
fi
