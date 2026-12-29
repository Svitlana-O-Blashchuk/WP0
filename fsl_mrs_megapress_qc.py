#!/usr/bin/env python3
"""
Generic MEGA-PRESS Quality Control Viewer & Exporter for FSL-MRS.

Quick start:
  1. Set FIT_DIR (and thresholds/groups) below, OR pass the FIT folder on the command line:
       python fsl_mrs_megapress_qc.py \
         --fit-dir /path/to/BIDS_DIR/derivatives/fsl_mrs/FIT
     Optional custom groups (repeatable):
       --group Left=*left* --group Right=*right*
  2. Inspect preprocessing spectra, fit reports, voxel location, and metabolite QC
     in the browser, rate QC_preproc and QC_FIT (Pass/Fail), and click "Save & Export".
  3. For headless batch export (no browser): add --batch.

Requirements: Python 3.8+ standard library only (no pip install required; uses numpy if installed).
"""

# =============================================================================
# USER CONFIGURATION (adjust paths, groups, and QC thresholds here, or override via CLI)
# =============================================================================

FIT_DIR = ""                         # Path to FSL-MRS FIT folder (or pass via --fit-dir / positional arg)
PREPROC_DIR = ""                     # Optional: sibling ../PREPROC is auto-detected if left empty
SEG_DIR = ""                         # Optional: sibling ../SEG is auto-detected if left empty
OUTPUT_XLSX = ""                     # Optional: defaults to <FIT_DIR>/QC_FSL_MRS.xlsx
OUTPUT_CSV = ""                      # Optional: defaults to <FIT_DIR>/QC_FSL_MRS.csv

# Grouping for group-based scan rules (R1_a, R1_b, R4_e-R4_h):
#   "all" (all scans together, default), "custom" (uses CUSTOM_GROUPS / --group / viewer rules),
#   "acq" (BIDS acq-), "ses", "sub", "task", "run", or "folder"
GROUP_BY = "all"
CUSTOM_GROUPS = {}                   # Optional dict: {"GroupA": "*patternA*", "GroupB": ["*p1*", "*p2*"]}
MIN_GROUP_SIZE = 3                   # Minimum scans in a group to compute SD-based flags
EXCLUDE_PREPROC_FAIL_FROM_STATS = False  # If True, scans rated QC_preproc=Fail are excluded from group mean/SD

# Automatic scan-level QC thresholds (Craven et al. 2022 R1-R2 + FSL-MRS fit nuisance parameters)
CORR_PPM_RANGE = (2.6, 4.2)          # ppm window for R1 difference-spectrum correlation
CORR_MIN = 0.5                       # R1_a: minimum Pearson r with group mean spectrum
CORR_SD = 3.0                        # R1_b: minimum r = group mean - CORR_SD * SD
NAA_SNR_MIN = 80.0                   # R2_a: minimum NAA SNR in unapodised difference spectrum
NAA_FWHM_MAX_HZ = 10.0               # R2_b: maximum NAA linewidth (FWHM, Hz) in difference spectrum
NUISANCE_SD = 3.0                    # R4_e-R4_h: max |value - group mean| in SD (diff and off fits)

# Metabolite-level QC thresholds ("Quantify metabolites" stage; DIFF and OFF evaluated separately)
METAB_R3A_CRLB_MAX = 50.0            # R3_a: cohort mean %CRLB <= threshold (reporting decision, not scan exclusion)
METAB_R3B_MAD = 5.0                  # R3_b (fail): CRLB (% of reference) <= group median + METAB_R3B_MAD * MAD
METAB_R4A_MAD = 5.0                  # R4_a (outlier): mmol/kg and /tCr within group median +/- METAB_R4A_MAD * MAD
METAB_EXCLUDE_FAILED_SCANS = False   # If True, earlier-QC failed scans are excluded from metabolite QC statistics
METAB_EXCLUDED = {}                  # Optional dict of excluded metabolites per spectrum: {"diff": [], "off": []}

# Metabolite row names searched in concentrations.csv
# (for GABA+, any GABA+<something> combination is auto-detected before falling back to plain GABA)
GABA_CANDIDATES = ("GABA+", "GABA")
GLX_CANDIDATES = ("Glu+Gln", "Glx")
TCR_CANDIDATES = ("Cr+PCr", "tCr", "Cr")

# Viewer display & server settings
PLOT_LB_HZ = 3.0                     # Line broadening (Hz) for visual difference-spectrum plots
PLOT_OFF_LB_HZ = 0.0                 # Line broadening (Hz) for the visual edit-OFF spectrum plot
LOCAL_PLOTLY = ""                    # Optional path to plotly.min.js for offline fit reports; auto-detected if empty
HOST = "127.0.0.1"
PORT = 0                             # 0 = automatically pick a free local port

# =============================================================================
# END OF USER CONFIGURATION
# =============================================================================

import argparse
import csv
import fnmatch
import gzip
import json
import math
import mimetypes
import os
import re
import shutil
import struct
import sys
import threading
import urllib.parse
import webbrowser
import zipfile
from datetime import datetime
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from xml.sax.saxutils import escape as xml_escape

try:
    import numpy as _np
except Exception:
    _np = None


# -----------------------------------------------------------------------------
# QC Criteria Definitions (headers and descriptions reflect active thresholds)
# -----------------------------------------------------------------------------

def _fmt_thr(val):
    if isinstance(val, float) and val.is_integer():
        return str(int(val))
    return f"{val:g}"


def build_criteria(cfg=None):
    c_min = _fmt_thr((cfg or {}).get("corr_min", CORR_MIN))
    c_sd = _fmt_thr((cfg or {}).get("corr_sd", CORR_SD))
    c_ppm = (cfg or {}).get("corr_ppm", CORR_PPM_RANGE)
    snr_min = _fmt_thr((cfg or {}).get("snr_min", NAA_SNR_MIN))
    fwhm_max = _fmt_thr((cfg or {}).get("fwhm_max", NAA_FWHM_MAX_HZ))
    nu_sd = _fmt_thr((cfg or {}).get("nuisance_sd", NUISANCE_SD))
    ppm_txt = f"{_fmt_thr(c_ppm[0])}-{_fmt_thr(c_ppm[1])} ppm"
    return [
        {
            "id": "R1_a",
            "header": f"R1_a_diff_corr_r<{c_min}",
            "outlier": False,
            "text": f"Difference spectrum's correlation with the others of its group ({ppm_txt}) is {c_min} or above",
        },
        {
            "id": "R1_b",
            "header": f"R1_b_diff_corr<mean-{c_sd}SD",
            "outlier": False,
            "text": f"Difference spectrum's correlation with the others is no more than {c_sd} SD below the group mean correlation",
        },
        {
            "id": "R2_a",
            "header": f"R2_a_NAA_SNR_diff<{snr_min}",
            "outlier": False,
            "text": f"NAA SNR in the difference spectrum is {snr_min} or above",
        },
        {
            "id": "R2_b",
            "header": f"R2_b_NAA_LW_diff>{fwhm_max}Hz",
            "outlier": True,
            "text": f"NAA linewidth (FWHM) in the difference spectrum is {fwhm_max} Hz or below",
        },
        {
            "id": "R4_e",
            "header": f"R4_e_linewidth>{nu_sd}SD",
            "outlier": True,
            "text": f"Fit linewidth (Hz) is within {nu_sd} SD of the group mean",
        },
        {
            "id": "R4_f",
            "header": f"R4_f_shift>{nu_sd}SD",
            "outlier": True,
            "text": f"Fit shift (ppm) is within {nu_sd} SD of the group mean",
        },
        {
            "id": "R4_g",
            "header": f"R4_g_static_phase>{nu_sd}SD",
            "outlier": True,
            "text": f"Fit static (zero-order) phase (deg) is within {nu_sd} SD of the group mean",
        },
        {
            "id": "R4_h",
            "header": f"R4_h_linear_phase>{nu_sd}SD",
            "outlier": True,
            "text": f"Fit linear (first-order) phase (deg/ppm) is within {nu_sd} SD of the group mean",
        },
    ]


CRITERIA = build_criteria()
HARD_RULE_IDS = ("R1_a", "R1_b", "R2_a")
OUTLIER_RULE_IDS = ("R2_b", "R4_e", "R4_f", "R4_g", "R4_h")
BIDS_ENTITY_RE = re.compile(r"(?:^|[_/\\])([a-zA-Z]+)-([a-zA-Z0-9]+)(?=$|[_/\\.])")
FIT_MARKER_FILES = (
    "concentrations.csv",
    "all_parameters.csv",
    "summary.csv",
    "report.html",
    "fit_summary.png",
)

# -----------------------------------------------------------------------------
# BIDS Parsing & Generic Directory Discovery
# -----------------------------------------------------------------------------

def parse_bids_entities(text):
    """Extract BIDS key-value entities (sub, ses, acq, task, run, etc.) generically."""
    entities = {}
    for m in BIDS_ENTITY_RE.finditer(text.replace("\\", "/")):
        k = m.group(1).lower()
        v = m.group(2)
        if k not in entities:
            entities[k] = v
    return entities


def _readable_file(path, min_size=1) -> bool:
    """True for non-empty readable files; unreadable links (for example WSL links on Windows) are skipped."""
    if path is None:
        return False
    try:
        path = Path(path)
        if not path.is_file() or path.stat().st_size < min_size:
            return False
        with open(path, "rb") as f:
            return bool(f.read(1))
    except (OSError, ValueError):
        return False


def _is_fit_leaf(path: Path) -> bool:
    try:
        return path.is_dir() and any((path / fn).is_file() for fn in FIT_MARKER_FILES)
    except OSError:
        return False


def _valid_nifti_file(path) -> bool:
    if not _readable_file(path, 349):
        return False
    try:
        read_nifti_mrs(str(path))
        return True
    except Exception:
        return False


def _find_first_existing(candidates):
    for p in candidates:
        if _readable_file(p):
            return p
    return None


def _find_nifti(candidates):
    seen = set()
    for p in candidates:
        if p is None or str(p) in seen:
            continue
        seen.add(str(p))
        if _valid_nifti_file(p):
            return p
    return None


def _read_scan_nifti(scan: dict, kind: str):
    """Read the first usable spectrum, trying the scan's fallback candidates in order."""
    candidates = [scan.get(kind + "_nii")] + list(scan.get(kind + "_nii_candidates") or [])
    tried = set()
    errors = []
    for path in candidates:
        if not path or str(path) in tried:
            continue
        tried.add(str(path))
        if not _readable_file(path, 349):
            continue
        try:
            d = read_nifti_mrs(str(path))
            scan[kind + "_nii"] = str(path)
            return d
        except Exception as e:
            errors.append(f"{path}: {e}")
    scan[kind + "_nii"] = None
    detail = "; ".join(errors)
    raise ValueError("no readable " + ("difference" if kind == "diff" else "edit-OFF") + " spectrum (NIfTI-MRS)" + (f" ({detail})" if detail else ""))


def _find_voxel_png(scan_dir: Path, diff_dir, off_dir, seg_dir, entities: dict):
    direct = []
    for d in (scan_dir, diff_dir, off_dir):
        if d is not None and d.is_dir():
            direct.append(d / "voxel_location.png")
            for p in sorted(d.glob("*voxel*.png")):
                direct.append(p)
    found = _find_first_existing(direct)
    if found:
        return found
    if seg_dir is not None and seg_dir.is_dir():
        sub = entities.get("sub", "")
        ses = entities.get("ses", "")
        search_dirs = [seg_dir / scan_dir.name, seg_dir]
        if sub and ses:
            search_dirs.insert(0, seg_dir / f"sub-{sub}_ses-{ses}")
            search_dirs.insert(0, seg_dir / f"sub-{sub}" / f"ses-{ses}")
        elif sub:
            search_dirs.insert(0, seg_dir / f"sub-{sub}")
        for sd in search_dirs:
            if not sd.is_dir():
                continue
            for pat in (f"{scan_dir.name}*voxel*.png", "voxel_location.png", "*voxel*.png"):
                for p in sorted(sd.glob(pat)):
                    if p.is_file() and p.stat().st_size > 0:
                        return p
    return None


def _find_preproc_dir_for_scan(preproc_root, rel_path: Path, scan_name: str, entities: dict):
    if preproc_root is None or not preproc_root.is_dir():
        return None
    candidates = [
        preproc_root / rel_path,
        preproc_root / scan_name,
    ]
    sub = entities.get("sub", "")
    ses = entities.get("ses", "")
    if sub and ses:
        candidates.append(preproc_root / f"sub-{sub}" / f"ses-{ses}" / scan_name)
    for c in candidates:
        if c.is_dir():
            return c
    return None


def _find_seg_json(seg_dir, scan_name: str, entities: dict):
    if seg_dir is None or not seg_dir.is_dir():
        return None
    sub = entities.get("sub", "")
    ses = entities.get("ses", "")
    dirs = [seg_dir / scan_name, seg_dir]
    if sub and ses:
        dirs.insert(0, seg_dir / f"sub-{sub}_ses-{ses}")
        dirs.insert(0, seg_dir / f"sub-{sub}" / f"ses-{ses}")
    elif sub:
        dirs.insert(0, seg_dir / f"sub-{sub}")
    for d in dirs:
        if not d.is_dir():
            continue
        p = d / f"{scan_name}_segmentation.json"
        if p.is_file():
            return p
        for m in sorted(d.glob(f"{scan_name}*seg*.json")):
            return m
    return None


def discover_scans(fit_dir: Path, preproc_dir=None, seg_dir=None):
    """Discover FSL-MRS scan folders under fit_dir (flat, nested BIDS, or non-BIDS)."""
    fit_dir = fit_dir.resolve()
    if preproc_dir is None:
        cand = fit_dir.parent / "PREPROC"
        preproc_dir = cand if cand.is_dir() else None
    else:
        preproc_dir = Path(preproc_dir).resolve()
        if not preproc_dir.is_dir():
            preproc_dir = None

    if seg_dir is None:
        cand = fit_dir.parent / "SEG"
        seg_dir = cand if cand.is_dir() else None
    else:
        seg_dir = Path(seg_dir).resolve()
        if not seg_dir.is_dir():
            seg_dir = None

    scans = []
    seen_dirs = set()

    for root, dirnames, _ in os.walk(fit_dir):
        dirnames.sort()
        cur = Path(root)
        if cur in seen_dirs:
            dirnames[:] = []
            continue

        diff_sub = cur / "diff"
        off_sub = cur / "off"
        has_diff = _is_fit_leaf(diff_sub)
        has_off = _is_fit_leaf(off_sub)

        if has_diff or has_off:
            scan_dir = cur
            rel = scan_dir.relative_to(fit_dir)
            scan_id = "_".join(rel.parts) if rel.parts else scan_dir.name
            seen_dirs.add(scan_dir)
            dirnames[:] = []
            scans.append(_build_scan_entry(
                scan_id=scan_id,
                rel_path=rel,
                scan_dir=scan_dir,
                diff_dir=diff_sub if has_diff else None,
                off_dir=off_sub if has_off else None,
                preproc_root=preproc_dir,
                seg_root=seg_dir,
            ))
            continue

        if cur != fit_dir and _is_fit_leaf(cur):
            rel = cur.relative_to(fit_dir)
            scan_id = "_".join(rel.parts)
            seen_dirs.add(cur)
            dirnames[:] = []
            scans.append(_build_scan_entry(
                scan_id=scan_id,
                rel_path=rel,
                scan_dir=cur,
                diff_dir=cur,
                off_dir=None,
                preproc_root=preproc_dir,
                seg_root=seg_dir,
            ))

    scans.sort(key=lambda s: s["scan_id"].lower())
    return scans, preproc_dir, seg_dir


def _build_scan_entry(scan_id, rel_path: Path, scan_dir: Path, diff_dir, off_dir, preproc_root, seg_root):
    entry = _build_scan_entry_files(scan_id, rel_path, scan_dir, diff_dir, off_dir, preproc_root, seg_root)
    for kind in ("diff", "off"):
        entry[kind + "_nii"] = _str_or_none(_find_nifti([Path(x) for x in entry[kind + "_nii_candidates"]]))
    return entry


def _str_or_none(path):
    return str(path) if path is not None else None


def _build_scan_entry_files(scan_id, rel_path: Path, scan_dir: Path, diff_dir, off_dir, preproc_root, seg_root):
    entities = parse_bids_entities("/".join(rel_path.parts) if rel_path.parts else scan_dir.name)
    pre_dir = _find_preproc_dir_for_scan(preproc_root, rel_path, scan_dir.name, entities)

    diff_nii_cands = []
    if diff_dir:
        diff_nii_cands.extend([diff_dir / "data.nii.gz", diff_dir / "data.nii"])
    if pre_dir:
        diff_nii_cands.extend([pre_dir / "diff.nii.gz", pre_dir / "diff.nii"])
        diff_nii_cands.extend(sorted(x for x in pre_dir.glob("*diff*.nii*") if x.name.lower().endswith((".nii", ".nii.gz"))))

    off_nii_cands = []
    if off_dir:
        off_nii_cands.extend([off_dir / "data.nii.gz", off_dir / "data.nii"])
    if pre_dir:
        off_nii_cands.extend([
            pre_dir / "edit_0.nii.gz",
            pre_dir / "edit_off.nii.gz",
            pre_dir / "off.nii.gz",
            pre_dir / "edit_0.nii",
        ])

    merged_report = _find_first_existing([
        pre_dir / "mergedReports.html" if pre_dir else None,
        scan_dir / "mergedReports.html",
    ])
    voxel_png = _find_voxel_png(scan_dir, diff_dir, off_dir, seg_root, entities)
    seg_json = _find_seg_json(seg_root, scan_dir.name, entities)

    def _pstr(p):
        return str(p) if p else None

    return {
        "scan_id": scan_id,
        "rel_path": str(rel_path),
        "folder": str(rel_path.parent) if str(rel_path.parent) != "." else "",
        "entities": entities,
        "sub": entities.get("sub", ""),
        "ses": entities.get("ses", ""),
        "acq": entities.get("acq", ""),
        "task": entities.get("task", ""),
        "run": entities.get("run", ""),
        "scan_dir": str(scan_dir),
        "diff_dir": _pstr(diff_dir),
        "off_dir": _pstr(off_dir),
        "preproc_dir": _pstr(pre_dir),
        "diff_nii": None,
        "off_nii": None,
        "diff_nii_candidates": list(dict.fromkeys(str(x) for x in diff_nii_cands)),
        "off_nii_candidates": list(dict.fromkeys(str(x) for x in off_nii_cands)),
        "diff_conc": _pstr(_find_first_existing([diff_dir / "concentrations.csv"])) if diff_dir else None,
        "off_conc": _pstr(_find_first_existing([off_dir / "concentrations.csv"])) if off_dir else None,
        "diff_par": _pstr(_find_first_existing([diff_dir / "all_parameters.csv"])) if diff_dir else None,
        "off_par": _pstr(_find_first_existing([off_dir / "all_parameters.csv"])) if off_dir else None,
        "diff_qinfo": _pstr(_find_first_existing([diff_dir / "quantification_info.csv"])) if diff_dir else None,
        "diff_report": _pstr(_find_first_existing([diff_dir / "report.html"])) if diff_dir else None,
        "off_report": _pstr(_find_first_existing([off_dir / "report.html"])) if off_dir else None,
        "diff_png": _pstr(_find_first_existing([diff_dir / "fit_summary.png"])) if diff_dir else None,
        "off_png": _pstr(_find_first_existing([off_dir / "fit_summary.png"])) if off_dir else None,
        "merged_report": _pstr(merged_report),
        "voxel_png": _pstr(voxel_png),
        "ratios_csv": _pstr(_find_first_existing([scan_dir / "ratios.csv"])),
        "seg_json": _pstr(seg_json),
    }




def normalize_custom_groups(raw):
    """Normalize custom group definitions to a list of {'name': str, 'patterns': [str, ...]}."""
    rules = []
    if not raw:
        return rules
    if isinstance(raw, dict):
        for name, pats in raw.items():
            nm = str(name or "").strip()
            if not nm:
                continue
            if isinstance(pats, str):
                plist = [p.strip() for p in pats.split(",") if p.strip()]
            elif isinstance(pats, (list, tuple)):
                plist = [str(p).strip() for p in pats if str(p).strip()]
            else:
                plist = []
            if plist:
                rules.append({"name": nm, "patterns": plist})
    elif isinstance(raw, list):
        for item in raw:
            if not isinstance(item, dict):
                continue
            nm = str(item.get("name") or "").strip()
            pats = item.get("patterns", item.get("pattern", []))
            if isinstance(pats, str):
                plist = [p.strip() for p in pats.split(",") if p.strip()]
            elif isinstance(pats, (list, tuple)):
                plist = [str(p).strip() for p in pats if str(p).strip()]
            else:
                plist = []
            if nm and plist:
                rules.append({"name": nm, "patterns": plist})
    return rules


def _pattern_matches(text: str, pattern: str) -> bool:
    t = (text or "").lower()
    p = (pattern or "").strip().lower()
    if not p:
        return False
    if any(ch in p for ch in "*?["):
        return fnmatch.fnmatchcase(t, p)
    return p in t


def assign_group(scan: dict, group_by: str, custom_groups=None, scan_groups=None) -> str:
    mode = (group_by or "all").lower()
    if mode == "custom":
        sid = scan.get("scan_id", "")
        if scan_groups and sid in scan_groups:
            return str(scan_groups[sid] or "").strip()
        rel = scan.get("rel_path", "")
        for rule in (custom_groups or []):
            for pat in rule.get("patterns", []):
                if _pattern_matches(sid, pat) or (rel and _pattern_matches(rel, pat)):
                    return rule["name"]
        return ""
    if mode == "all":
        return "All"
    if mode == "folder":
        return scan.get("folder") or "Root"
    ent = scan.get("entities", {})
    val = ent.get(mode, "")
    if val:
        return f"{mode}-{val}"
    return "Ungrouped"

# -----------------------------------------------------------------------------
# NIfTI-MRS Reader & Signal Processing (Pure Python + Optional NumPy Speedup)
# -----------------------------------------------------------------------------

def read_nifti_mrs(path: str):
    """Read a 1D complex NIfTI-MRS FID (.nii or .nii.gz) without external dependencies."""
    with open(path, "rb") as f:
        raw = f.read()
    if len(raw) >= 2 and raw[0] == 0x1F and raw[1] == 0x8B:
        raw = gzip.decompress(raw)
    if len(raw) < 348:
        raise ValueError("File is too small to be a NIfTI file")

    szhdr = struct.unpack_from("<i", raw, 0)[0]
    if szhdr == 348:
        dim = struct.unpack_from("<8h", raw, 40)
        datatype = struct.unpack_from("<h", raw, 70)[0]
        pixdim = struct.unpack_from("<8f", raw, 76)
        vox_offset = int(round(struct.unpack_from("<f", raw, 108)[0]))
        ext_start = 348
    elif szhdr == 540:
        datatype = struct.unpack_from("<h", raw, 12)[0]
        dim = struct.unpack_from("<8q", raw, 16)
        pixdim = struct.unpack_from("<8d", raw, 104)
        vox_offset = int(struct.unpack_from("<q", raw, 168)[0])
        ext_start = 540
    else:
        raise ValueError(f"Not a little-endian NIfTI-1/2 file (sizeof_hdr={szhdr})")

    hdr = {}
    if len(raw) >= ext_start + 4 and raw[ext_start] != 0:
        p = ext_start + 4
        while p + 8 <= vox_offset and p + 8 <= len(raw):
            esize, ecode = struct.unpack_from("<2i", raw, p)
            if esize < 8 or p + esize > len(raw):
                break
            if ecode == 44:
                txt = raw[p + 8 : p + esize].decode("utf-8", errors="replace").rstrip("\x00").strip()
                hdr = json.loads(txt)
            p += esize

    if datatype == 32:
        fmt, cplx = "f", 4
    elif datatype == 1792:
        fmt, cplx = "d", 8
    else:
        raise ValueError(f"Unsupported NIfTI datatype {datatype} (expected complex64/128)")

    npts = int(dim[4])
    if npts <= 1 or vox_offset + npts * 2 * cplx > len(raw):
        raise ValueError("Unexpected NIfTI-MRS FID length")

    vals = struct.unpack_from(f"<{npts * 2}{fmt}", raw, vox_offset)
    re_list = [float(vals[2 * i]) for i in range(npts)]
    im_list = [-float(vals[2 * i + 1]) for i in range(npts)]
    if not all(math.isfinite(v) for v in vals):
        raise ValueError("NIfTI-MRS spectrum contains non-finite values")
    if not any(vals):
        raise ValueError("NIfTI-MRS spectrum is empty (all values are zero)")

    nuc = hdr.get("ResonantNucleus", "1H")
    if isinstance(nuc, list):
        nuc = nuc[0] if nuc else "1H"
    sf = hdr.get("SpectrometerFrequency")
    if isinstance(sf, list):
        sf = sf[0] if sf else None
    if not sf or float(sf) <= 0:
        raise ValueError("SpectrometerFrequency missing in NIfTI-MRS header")
    sf = float(sf)

    dwell = float(pixdim[4])
    if dwell <= 0:
        raise ValueError("Dwell time missing in NIfTI header")

    ref = hdr.get("SpecFreqChemShift")
    ref = float(ref) if ref is not None else (4.65 if nuc == "1H" else 0.0)
    rx_off = float(hdr.get("RxOffset", 0.0) or 0.0)

    return {
        "re": re_list,
        "im": im_list,
        "n": npts,
        "dwell": dwell,
        "sf": sf,
        "refppm": ref + rx_off,
        "nucleus": nuc,
    }


def _fft_complex(re_arr, im_arr):
    """Forward unnormalised FFT; uses numpy if available, else pure-Python Cooley-Tukey."""
    n = len(re_arr)
    if _np is not None:
        arr = _np.array(re_arr, dtype=_np.float64) + 1j * _np.array(im_arr, dtype=_np.float64)
        out = _np.fft.fft(arr)
        return out.real.tolist(), out.imag.tolist()

    if (n & (n - 1)) == 0:
        re = list(re_arr)
        im = list(im_arr)
        j = 0
        for i in range(1, n):
            bit = n >> 1
            while j & bit:
                j ^= bit
                bit >>= 1
            j ^= bit
            if i < j:
                re[i], re[j] = re[j], re[i]
                im[i], im[j] = im[j], im[i]
        length = 2
        while length <= n:
            ang = -2.0 * math.pi / length
            wr = math.cos(ang)
            wi = math.sin(ang)
            half = length >> 1
            for i in range(0, n, length):
                cr, ci = 1.0, 0.0
                for k in range(half):
                    u_r, u_i = re[i + k], im[i + k]
                    v_r = re[i + k + half] * cr - im[i + k + half] * ci
                    v_i = re[i + k + half] * ci + im[i + k + half] * cr
                    re[i + k] = u_r + v_r
                    im[i + k] = u_i + v_i
                    re[i + k + half] = u_r - v_r
                    im[i + k + half] = u_i - v_i
                    cr, ci = cr * wr - ci * wi, cr * wi + ci * wr
            length <<= 1
        return re, im

    out_r, out_i = [0.0] * n, [0.0] * n
    two_pi_n = -2.0 * math.pi / n
    for k in range(n):
        sr, si = 0.0, 0.0
        for m in range(n):
            a = two_pi_n * ((k * m) % n)
            c, s = math.cos(a), math.sin(a)
            sr += re_arr[m] * c - im_arr[m] * s
            si += re_arr[m] * s + im_arr[m] * c
        out_r[k], out_i[k] = sr, si
    return out_r, out_i


def _raw_spec(d, zp=1):
    """fftshift(fft(zero-padded FID)) / N (matches FID-A / numpy convention)."""
    n = d["n"]
    N = n * zp
    re = d["re"] + [0.0] * (N - n)
    im = d["im"] + [0.0] * (N - n)
    fr, fi = _fft_complex(re, im)
    half = N // 2
    invN = 1.0 / N
    out_r = [fr[(i + half) % N] * invN for i in range(N)]
    out_i = [fi[(i + half) % N] * invN for i in range(N)]
    return out_r, out_i


def to_spectrum(d, lb_hz=0.0):
    """FSL-MRS spectrum: optional exp(-t * LB), first point * 0.5, orthonormal FFT, fftshift, real part."""
    n = d["n"]
    dwell = d["dwell"]
    if lb_hz:
        re = [d["re"][i] * math.exp(-(dwell * i) * lb_hz) for i in range(n)]
        im = [d["im"][i] * math.exp(-(dwell * i) * lb_hz) for i in range(n)]
    else:
        re = list(d["re"])
        im = list(d["im"])
    re[0] *= 0.5
    im[0] *= 0.5
    fr, _ = _fft_complex(re, im)
    sc = 1.0 / math.sqrt(n)
    half = n // 2
    y = [fr[(i + (n - half)) % n] * sc for i in range(n)]
    ppm = [
        (((i - n / 2.0) if (n % 2 == 0) else (i - (n - 1) / 2.0)) / (n * dwell)) / d["sf"] + d["refppm"]
        for i in range(n)
    ]
    return ppm, y


def _ppm_axis(d, N):
    bw = 1.0 / d["dwell"]
    sf = d["sf"]
    ref = d["refppm"]
    step = bw / (N - 1)
    return [(-bw / 2.0 + i * step) / sf + ref for i in range(N)]


def _solve_linear(A, b):
    n = len(b)
    M = [list(A[i]) + [b[i]] for i in range(n)]
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(M[r][c]))
        M[c], M[p] = M[p], M[c]
        if abs(M[c][c]) < 1e-30:
            return None
        piv = M[c][c]
        for r in range(n):
            if r != c:
                f = M[r][c] / piv
                for k in range(c, n + 1):
                    M[r][k] -= f * M[c][k]
    return [M[i][n] / M[i][i] for i in range(n)]


def _mean(vals):
    return sum(vals) / len(vals) if vals else float("nan")


def _sdev(vals):
    n = len(vals)
    if n < 2:
        return float("nan")
    m = sum(vals) / n
    return math.sqrt(sum((v - m) ** 2 for v in vals) / (n - 1))


def _polyfit2_resid(x, y):
    S = [0.0] * 5
    T = [0.0] * 3
    for xi, yi in zip(x, y):
        p = 1.0
        for k in range(5):
            S[k] += p
            if k < 3:
                T[k] += p * yi
            p *= xi
    A = [[S[0], S[1], S[2]], [S[1], S[2], S[3]], [S[2], S[3], S[4]]]
    c = _solve_linear(A, T)
    if c is None:
        return [0.0] * len(x)
    return [yi - (c[0] + c[1] * xi + c[2] * xi * xi) for xi, yi in zip(x, y)]


def compute_naa_snr(d):
    """FID-A op_getSNR on unapodised difference spectrum (NAA 1.8-2.2 ppm, noise -2 to 0 ppm)."""
    sr, si = _raw_spec(d, 1)
    ppm = _ppm_axis(d, d["n"])
    max_naa = -float("inf")
    nx, nr = [], []
    for p, r, im in zip(ppm, sr, si):
        if 1.8 < p < 2.2:
            a = math.hypot(r, im)
            if a > max_naa:
                max_naa = a
        if -2.0 < p < 0.0:
            nx.append(p)
            nr.append(r)
    if not math.isfinite(max_naa) or len(nx) < 5:
        return float("nan")
    res = _polyfit2_resid(nx, nr)
    sd = _sdev(res)
    return (max_naa - _mean(nr)) / sd if sd > 0 else float("nan")


def _lorentz_model(x, p):
    gam = p[1] / 2.0
    k = math.sqrt(2.0 / math.pi)
    zr, zi = [], []
    mx = 0.0
    for xi in x:
        dx = xi - p[2]
        den = gam * gam + dx * dx
        r = k * gam / den
        im = -k * dx / den
        zr.append(r)
        zi.append(im)
        m = math.hypot(r, im)
        if m > mx:
            mx = m
    if mx == 0.0:
        mx = 1.0
    c, s = math.cos(p[4]), math.sin(p[4])
    return [(r / mx * p[0] + p[3]) * c - (im / mx * p[0]) * s for r, im in zip(zr, zi)]


def _levmar(x, y, p0):
    p = list(p0)
    n = len(p)
    lam = 1e-3

    def eval_res(pp):
        m = _lorentz_model(x, pp)
        r = [yi - mi for yi, mi in zip(y, m)]
        return r, sum(v * v for v in r)

    cur_r, cur_s = eval_res(p)
    for _ in range(300):
        base = _lorentz_model(x, p)
        J = []
        for j in range(n):
            h = 1.49012e-8 * (abs(p[j]) if p[j] != 0.0 else 1.0)
            q = list(p)
            q[j] += h
            m = _lorentz_model(x, q)
            J.append([(mi - bi) / h for mi, bi in zip(m, base)])
        JTJ = [[0.0] * n for _ in range(n)]
        JTr = [0.0] * n
        for a in range(n):
            Ja = J[a]
            JTr[a] = sum(Ja[i] * cur_r[i] for i in range(len(y)))
            for b in range(a, n):
                Jb = J[b]
                t = sum(Ja[i] * Jb[i] for i in range(len(y)))
                JTJ[a][b] = JTJ[b][a] = t
        improved = False
        for _try in range(25):
            A = [list(row) for row in JTJ]
            for ii in range(n):
                A[ii][ii] += lam * (JTJ[ii][ii] if JTJ[ii][ii] != 0.0 else 1e-12)
            dp = _solve_linear(A, JTr)
            if dp is None:
                lam *= 10.0
                continue
            pn = [p[ii] + dp[ii] for ii in range(n)]
            nr, ns = eval_res(pn)
            if math.isfinite(ns) and ns < cur_s:
                rel = (cur_s - ns) / (cur_s if cur_s != 0.0 else 1.0)
                p, cur_r, cur_s = pn, nr, ns
                lam = max(lam / 10.0, 1e-12)
                improved = True
                if rel < 1e-12:
                    return p
                break
            lam *= 10.0
        if not improved:
            break
    return p


def compute_naa_fwhm(d):
    """FID-A op_getLW on 8x zero-padded unapodised difference spectrum (1.9-2.1 ppm)."""
    N = d["n"] * 8
    sr, _ = _raw_spec(d, 8)
    nat = _ppm_axis(d, d["n"])
    dppm = (nat[-1] - nat[0]) / (d["n"] - 1) * d["n"] / N
    x, y = [], []
    for i in range(N):
        p = 4.65 + (i - N / 2.0) * dppm
        if 1.9 < p < 2.1:
            x.append(p)
            y.append(sr[i])
    if len(x) < 5:
        return float("nan")
    k = max(range(len(y)), key=lambda i: abs(y[i]))
    max_ref = y[k]
    thresh = 0.5 * abs(max_ref)
    hits = [i for i, v in enumerate(y) if abs(v) >= thresh]
    if len(hits) < 2:
        return float("nan")
    f1 = abs(x[hits[0]] - x[hits[-1]]) * d["sf"]
    f2 = float("nan")
    try:
        p = _levmar(x, y, [max_ref, 5.0 / 3.0 / d["sf"], x[k], 0.0, 0.0])
        f2 = abs(p[1]) * d["sf"]
    except Exception:
        pass
    return 0.5 * (f1 + f2) if math.isfinite(f2) else f1


def compute_corr_spectrum(d, ppm_lim):
    """Real unapodised difference spectrum within ppm_lim (FSL-MRS limit_to_range)."""
    _, y = to_spectrum(d, 0.0)
    ax = _ppm_axis(d, d["n"])
    a = min(range(len(ax)), key=lambda i: abs(ax[i] - ppm_lim[0]))
    b = min(range(len(ax)), key=lambda i: abs(ax[i] - ppm_lim[1]))
    if a > b:
        a, b = b, a
    return y[a:b]


def pearson_r(a, b):
    n = min(len(a), len(b))
    if n < 3:
        return float("nan")
    ma = sum(a[:n]) / n
    mb = sum(b[:n]) / n
    num = sum((a[i] - ma) * (b[i] - mb) for i in range(n))
    da = math.sqrt(sum((a[i] - ma) ** 2 for i in range(n)))
    db = math.sqrt(sum((b[i] - mb) ** 2 for i in range(n)))
    return num / (da * db) if (da > 0 and db > 0) else float("nan")


# -----------------------------------------------------------------------------
# CSV & FSL-MRS Parameter Parsing
# -----------------------------------------------------------------------------

def _to_float(val):
    try:
        v = float(str(val).strip())
        return v if math.isfinite(v) else float("nan")
    except Exception:
        return float("nan")


def parse_concentrations_csv(path: str):
    """Parse FSL-MRS two-header-row concentrations.csv."""
    with open(path, "r", encoding="utf-8-sig", newline="") as f:
        rows = list(csv.reader(f))
    if len(rows) < 3:
        raise ValueError("concentrations.csv has fewer than 3 rows")
    h1 = [c.strip().lower() for c in rows[0]]
    h2 = [c.strip().lower() for c in rows[1]]
    cols = {}
    for i in range(1, max(len(h1), len(h2))):
        k1 = h1[i] if i < len(h1) else ""
        k2 = h2[i] if i < len(h2) else ""
        if k1 and k2:
            cols[f"{k1}|{k2}"] = i
    out = {}
    for r in rows[2:]:
        if not r or not r[0].strip():
            continue
        name = r[0].strip()
        out[name] = {k: _to_float(r[idx]) if idx < len(r) else float("nan") for k, idx in cols.items()}
    return out


def parse_parameters_csv(path: str):
    with open(path, "r", encoding="utf-8-sig", newline="") as f:
        rows = list(csv.reader(f))
    if not rows:
        raise ValueError("all_parameters.csv is empty")
    hdr = [c.strip().lower() for c in rows[0]]
    mi = hdr.index("mean") if "mean" in hdr else 1
    out = {}
    for r in rows[1:]:
        if r and r[0].strip():
            out[r[0].strip()] = _to_float(r[mi]) if mi < len(r) else float("nan")
    return out


def parse_quantification_info(path: str):
    out = {}
    try:
        with open(path, "r", encoding="utf-8-sig", newline="") as f:
            rows = list(csv.reader(f))
        if len(rows) < 2:
            return out
        hdr = [c.strip().lower() for c in rows[0]]
        fi = next((i for i, h in enumerate(hdr) if "fraction" in h), 2)
        for r in rows[1:]:
            if r and r[0].strip() in ("GM", "WM", "CSF") and fi < len(r):
                out[r[0].strip()] = _to_float(r[fi])
    except Exception:
        pass
    return out


def compute_nuisance(params: dict, sf_mhz: float):
    """FSL-MRS unit conversion for linewidth (Hz), shift (ppm), static phase (deg), linear phase (deg/ppm)."""
    g = params.get("gamma_0", float("nan"))
    s = params.get("sigma_0", float("nan"))
    lw = float("nan")
    if math.isfinite(g):
        G = g / math.pi
        if math.isfinite(s):
            S = 0.0 if s == 0.0 else 2.335 / (2.0 * math.pi * (math.sqrt(0.5) / s))
            lw = 0.5346 * G + math.sqrt(0.2166 * G * G + S * S)
        else:
            lw = G
    eps = params.get("eps_0", float("nan"))
    phi0 = params.get("Phi0", float("nan"))
    phi1 = params.get("Phi1", float("nan"))
    return {
        "lw": lw,
        "shift": eps / (2.0 * math.pi * sf_mhz) if math.isfinite(eps) else float("nan"),
        "p0": phi0 * 180.0 / math.pi if math.isfinite(phi0) else float("nan"),
        "p1": -phi1 * 180.0 / math.pi * sf_mhz if math.isfinite(phi1) else float("nan"),
    }




def _pick_metab(conc_dict, candidates):
    if not conc_dict:
        return None, None
    for name in candidates:
        if name in conc_dict:
            return name, conc_dict[name]
    lower_map = {k.lower(): k for k in conc_dict}
    for name in candidates:
        if name.lower() in lower_map:
            real_k = lower_map[name.lower()]
            return real_k, conc_dict[real_k]
    return None, None


def _pick_gaba(conc_dict, candidates):
    """Detect GABA+ (any GABA+<something> combination) before falling back to plain GABA."""
    if not conc_dict:
        return None, None
    non_plain = [c for c in (candidates or ()) if c.lower() != "gaba"]
    name, row = _pick_metab(conc_dict, non_plain)
    if row is not None:
        return name, row
    # Generic match for any GABA+<something> (e.g. GABA+MM30, GABA+MM3co, GABA+MM, GABA+Mac)
    for k in conc_dict:
        if re.match(r"^gaba\+.+", k, re.IGNORECASE):
            return k, conc_dict[k]
    return _pick_metab(conc_dict, candidates or ("GABA",))


def _pct_crlb(entry):
    if not entry:
        return float("nan")
    mu = entry.get("mean|raw", float("nan"))
    sd = entry.get("std|raw", float("nan"))
    if math.isfinite(mu) and math.isfinite(sd) and mu != 0.0:
        return 100.0 * sd / abs(mu)
    return float("nan")


# -----------------------------------------------------------------------------
# Scan-Level QC Evaluation (R1-R2 + Fit Nuisance Parameters)
# -----------------------------------------------------------------------------

def compute_final_decision(flags: dict, manual: dict):
    pre = (manual or {}).get("QC_preproc", "")
    fit = (manual or {}).get("QC_FIT", "")
    hard_fail = any(flags.get(k) == "Fail" for k in HARD_RULE_IDS)
    vis_fail = (pre == "Fail") or (fit == "Fail")
    out_fail = any(flags.get(k) == "Fail" for k in OUTLIER_RULE_IDS)
    any_info = bool(pre or fit or any(flags.get(k) in ("Pass", "Fail") for k in HARD_RULE_IDS + OUTLIER_RULE_IDS))
    if hard_fail and vis_fail:
        return "Fail"
    if hard_fail ^ vis_fail:
        return "Needs attention"
    if out_fail:
        return "Outlier"
    return "Pass" if any_info else ""


def _compute_raw_scan_metrics(sc, cfg):
    """Compute per-scan file-derived metrics (cacheable across ratings and group changes)."""
    errs = []
    raw = {
        "sf_MHz": float("nan"),
        "NAA_SNR": float("nan"),
        "NAA_FWHM_Hz": float("nan"),
        "corr_spec": None,
        "diff_lw_Hz": float("nan"),
        "diff_shift_ppm": float("nan"),
        "diff_phase0_deg": float("nan"),
        "diff_phase1_deg_ppm": float("nan"),
        "off_lw_Hz": float("nan"),
        "off_shift_ppm": float("nan"),
        "off_phase0_deg": float("nan"),
        "off_phase1_deg_ppm": float("nan"),
        "GABA_label": "",
        "GABA_tCr": float("nan"),
        "Glx_tCr": float("nan"),
        "GABA_H2O_mM": float("nan"),
        "Glx_H2O_mM": float("nan"),
        "CRLB_GABA_pct": float("nan"),
        "CRLB_Glx_pct": float("nan"),
        "CRLB_tCr_OFF_pct": float("nan"),
        "GM": float("nan"),
        "WM": float("nan"),
        "CSF": float("nan"),
        "errors": errs,
    }

    if sc["diff_nii"]:
        try:
            diff_d = _read_scan_nifti(sc, "diff")
            raw["sf_MHz"] = diff_d["sf"]
            raw["corr_spec"] = compute_corr_spectrum(diff_d, cfg["corr_ppm"])
            raw["NAA_SNR"] = compute_naa_snr(diff_d)
            raw["NAA_FWHM_Hz"] = compute_naa_fwhm(diff_d)
        except Exception as e:
            errs.append(f"diff NIfTI: {e}")
    else:
        errs.append("diff.nii.gz not found (R1/R2 skipped)")

    if not math.isfinite(raw["sf_MHz"]) and sc["off_nii"]:
        try:
            off_d = _read_scan_nifti(sc, "off")
            raw["sf_MHz"] = off_d["sf"]
        except Exception:
            pass

    dc, oc = None, None
    if sc["diff_conc"]:
        try:
            dc = parse_concentrations_csv(sc["diff_conc"])
        except Exception as e:
            errs.append(f"diff concentrations.csv: {e}")
    else:
        errs.append("diff concentrations.csv not found")

    if sc["off_conc"]:
        try:
            oc = parse_concentrations_csv(sc["off_conc"])
        except Exception as e:
            errs.append(f"off concentrations.csv: {e}")
    else:
        errs.append("off concentrations.csv not found")

    g_name, g_row = _pick_gaba(dc, cfg["gaba_candidates"])
    x_name, x_row = _pick_metab(dc, cfg["glx_candidates"])
    t_name, t_row = _pick_metab(oc, cfg["tcr_candidates"])
    raw["GABA_label"] = g_name or ""
    if dc and not g_row:
        errs.append(f"no GABA+ or {cfg['gaba_candidates']} in diff concentrations.csv")
    if dc and not x_row:
        errs.append(f"none of {cfg['glx_candidates']} in diff concentrations.csv")
    if oc and not t_row:
        errs.append(f"none of {cfg['tcr_candidates']} in off concentrations.csv")

    raw["CRLB_GABA_pct"] = _pct_crlb(g_row)
    raw["CRLB_Glx_pct"] = _pct_crlb(x_row)
    raw["CRLB_tCr_OFF_pct"] = _pct_crlb(t_row)

    g_m = g_row.get("mean|molarity", float("nan")) if g_row else float("nan")
    x_m = x_row.get("mean|molarity", float("nan")) if x_row else float("nan")
    t_m = t_row.get("mean|molarity", float("nan")) if t_row else float("nan")
    raw["GABA_H2O_mM"] = g_m
    raw["Glx_H2O_mM"] = x_m
    if math.isfinite(g_m) and math.isfinite(t_m) and t_m != 0.0:
        raw["GABA_tCr"] = g_m / t_m
    if math.isfinite(x_m) and math.isfinite(t_m) and t_m != 0.0:
        raw["Glx_tCr"] = x_m / t_m

    for kind, key in (("diff", "diff_par"), ("off", "off_par")):
        pfile = sc.get(key)
        if not pfile:
            errs.append(f"{kind} all_parameters.csv not found")
            continue
        if not (math.isfinite(raw["sf_MHz"]) and raw["sf_MHz"] > 0):
            errs.append(f"{kind} nuisance skipped (spectrometer frequency unknown)")
            continue
        try:
            nu = compute_nuisance(parse_parameters_csv(pfile), raw["sf_MHz"])
            raw[f"{kind}_lw_Hz"] = nu["lw"]
            raw[f"{kind}_shift_ppm"] = nu["shift"]
            raw[f"{kind}_phase0_deg"] = nu["p0"]
            raw[f"{kind}_phase1_deg_ppm"] = nu["p1"]
        except Exception as e:
            errs.append(f"{kind} all_parameters.csv: {e}")

    qinfo = sc.get("diff_qinfo") or sc.get("off_qinfo")
    if qinfo:
        tf = parse_quantification_info(qinfo)
        raw["GM"], raw["WM"], raw["CSF"] = tf["GM"], tf["WM"], tf["CSF"]
    elif sc.get("seg_json"):
        try:
            sj = json.loads(Path(sc["seg_json"]).read_text(encoding="utf-8"))
            raw["GM"] = _to_float(sj.get("GM"))
            raw["WM"] = _to_float(sj.get("WM"))
            raw["CSF"] = _to_float(sj.get("CSF"))
        except Exception:
            pass

    return raw


def evaluate_all_scans(scans, cfg, manual_state, raw_cache=None):
    """Compute per-scan metrics, group statistics, rule flags, and final decisions."""
    criteria = build_criteria(cfg)
    per_scan = {}
    corr_specs = {}
    custom_groups = cfg.get("custom_groups") or []
    scan_groups = cfg.get("scan_groups") or {}

    for sc in scans:
        sid = sc["scan_id"]
        cache_key = (sid, tuple(cfg["corr_ppm"]))
        if raw_cache is not None and cache_key in raw_cache:
            raw = raw_cache[cache_key]
        else:
            raw = _compute_raw_scan_metrics(sc, cfg)
            if raw_cache is not None:
                raw_cache[cache_key] = raw

        if raw["corr_spec"] is not None:
            corr_specs[sid] = raw["corr_spec"]

        m = {
            "scan_id": sid,
            "sub": sc["sub"],
            "ses": sc["ses"],
            "acq": sc["acq"],
            "group": assign_group(sc, cfg["group_by"], custom_groups, scan_groups),
            "sf_MHz": raw["sf_MHz"],
            "NAA_SNR": raw["NAA_SNR"],
            "NAA_FWHM_Hz": raw["NAA_FWHM_Hz"],
            "diff_corr_r": float("nan"),
            "diff_lw_Hz": raw["diff_lw_Hz"],
            "diff_shift_ppm": raw["diff_shift_ppm"],
            "diff_phase0_deg": raw["diff_phase0_deg"],
            "diff_phase1_deg_ppm": raw["diff_phase1_deg_ppm"],
            "off_lw_Hz": raw["off_lw_Hz"],
            "off_shift_ppm": raw["off_shift_ppm"],
            "off_phase0_deg": raw["off_phase0_deg"],
            "off_phase1_deg_ppm": raw["off_phase1_deg_ppm"],
            "GABA_label": raw["GABA_label"],
            "GABA_tCr": raw["GABA_tCr"],
            "Glx_tCr": raw["Glx_tCr"],
            "GABA_H2O_mM": raw["GABA_H2O_mM"],
            "Glx_H2O_mM": raw["Glx_H2O_mM"],
            "CRLB_GABA_pct": raw["CRLB_GABA_pct"],
            "CRLB_Glx_pct": raw["CRLB_Glx_pct"],
            "CRLB_tCr_OFF_pct": raw["CRLB_tCr_OFF_pct"],
            "GM": raw["GM"],
            "WM": raw["WM"],
            "CSF": raw["CSF"],
            "flags": {c["id"]: "" for c in criteria},
            "errors": list(raw["errors"]),
        }

        if math.isfinite(m["NAA_SNR"]):
            m["flags"]["R2_a"] = "Fail" if m["NAA_SNR"] < cfg["snr_min"] else "Pass"
        if math.isfinite(m["NAA_FWHM_Hz"]):
            m["flags"]["R2_b"] = "Fail" if m["NAA_FWHM_Hz"] > cfg["fwhm_max"] else "Pass"

        per_scan[sid] = m

    groups = {}
    for sc in scans:
        sid = sc["scan_id"]
        g = per_scan[sid]["group"]
        groups.setdefault(g, []).append(sid)

    group_stats = {}
    for gname, sids in sorted(groups.items()):
        if gname == "":
            # Unassigned scans: only fixed-threshold rules (R2_a, R2_b) apply
            continue

        def _in_stats(sid):
            if cfg["exclude_preproc_fail"]:
                return (manual_state.get(sid, {}).get("QC_preproc") or "") != "Fail"
            return True

        stat_sids = [sid for sid in sids if _in_stats(sid)]
        gstat = {"group": gname, "n_total": len(sids), "n_stats": len(stat_sids), "metrics": {}}

        spec_sids = [sid for sid in stat_sids if sid in corr_specs and len(corr_specs[sid]) >= 3]
        if len(spec_sids) >= 2:
            for sid in sids:
                if sid not in corr_specs or not len(corr_specs[sid]):
                    continue
                sp = corr_specs[sid]
                others = [o for o in spec_sids if o != sid and len(corr_specs[o]) == len(sp)]
                if not others:
                    continue
                n_pts = len(sp)
                inv_k = 1.0 / len(others)
                mean_other = [0.0] * n_pts
                for o in others:
                    osp = corr_specs[o]
                    for i in range(n_pts):
                        mean_other[i] += osp[i] * inv_k
                r = pearson_r(sp, mean_other)
                per_scan[sid]["diff_corr_r"] = r
                if math.isfinite(r):
                    per_scan[sid]["flags"]["R1_a"] = "Fail" if r < cfg["corr_min"] else "Pass"

            r_vals = [per_scan[sid]["diff_corr_r"] for sid in stat_sids if math.isfinite(per_scan[sid]["diff_corr_r"])]
            if len(r_vals) >= cfg["min_group"]:
                rm, rsd = _mean(r_vals), _sdev(r_vals)
                rcut = rm - cfg["corr_sd"] * rsd
                gstat["metrics"]["diff_corr_r"] = {"n": len(r_vals), "mean": rm, "sd": rsd, "cutoff_low": rcut}
                for sid in sids:
                    r = per_scan[sid]["diff_corr_r"]
                    if math.isfinite(r):
                        per_scan[sid]["flags"]["R1_b"] = "Fail" if r < rcut else "Pass"

        nu_defs = [
            ("R4_e", "lw_Hz"),
            ("R4_f", "shift_ppm"),
            ("R4_g", "phase0_deg"),
            ("R4_h", "phase1_deg_ppm"),
        ]
        for rule_id, suffix in nu_defs:
            per_kind_fail = {sid: [] for sid in sids}
            for kind in ("diff", "off"):
                key = f"{kind}_{suffix}"
                vals = [per_scan[sid][key] for sid in stat_sids if math.isfinite(per_scan[sid][key])]
                if len(vals) >= cfg["min_group"]:
                    mu, sd = _mean(vals), _sdev(vals)
                    lo, hi = mu - cfg["nuisance_sd"] * sd, mu + cfg["nuisance_sd"] * sd
                    gstat["metrics"][key] = {"n": len(vals), "mean": mu, "sd": sd, "cutoff_low": lo, "cutoff_high": hi}
                    for sid in sids:
                        v = per_scan[sid][key]
                        if math.isfinite(v):
                            per_kind_fail[sid].append(abs(v - mu) > cfg["nuisance_sd"] * sd)
            for sid in sids:
                checks = per_kind_fail[sid]
                if checks:
                    per_scan[sid]["flags"][rule_id] = "Fail" if any(checks) else "Pass"

        group_stats[gname] = gstat

    results = []
    for sc in scans:
        sid = sc["scan_id"]
        m = per_scan[sid]
        man = manual_state.get(sid, {})
        m["QC_preproc"] = man.get("QC_preproc", "")
        m["QC_FIT"] = man.get("QC_FIT", "")
        m["final_decision_manual"] = man.get("final_decision_manual", "")
        m["notes"] = man.get("notes", "")
        m["final_decision"] = compute_final_decision(m["flags"], man)
        results.append(m)

    return results, group_stats


# -----------------------------------------------------------------------------
# Metabolite-Level QC ("Quantify metabolites" stage: R3_a, R3_b, R4_a)
# -----------------------------------------------------------------------------

def _median(vals):
    if not vals:
        return None
    s = sorted(vals)
    n = len(s)
    return s[n // 2] if (n % 2 == 1) else 0.5 * (s[n // 2 - 1] + s[n // 2])


def _mad_band(vals, k):
    med = _median(vals)
    if med is None:
        return {"med": None, "mad": None, "lo": None, "hi": None}
    mad = _median([abs(x - med) for x in vals])
    return {"med": med, "mad": mad, "lo": med - k * mad, "hi": med + k * mad}


def _in_band(v, lo, hi):
    return v >= lo - 1e-12 and v <= hi + 1e-12


def _is_combined_metab(name: str) -> bool:
    return ("+" in name) or name in ("tNAA", "tCr", "tCho", "Glx", "GABA")


def _is_mm_metab(name: str) -> bool:
    return bool(re.match(r"^(?:MM\d|Lip\d)", name, re.IGNORECASE))


def _combined_priority_key(name: str):
    fixed = {
        "NAA+NAAG": 0, "Cr+PCr": 1, "GPC+PCh": 2, "Glu+Gln": 3,
        "GABA+": 5, "GABA": 6, "tNAA": 7, "tCr": 8, "tCho": 9, "Glx": 10,
    }
    if name in fixed:
        return (0, fixed[name], name.lower())
    if re.match(r"^gaba\+.+", name, re.IGNORECASE):
        return (0, 4, name.lower())
    return (1, 0, name.lower())


def parse_metab_concentrations_csv(path: str):
    """Parse FSL-MRS concentrations.csv for metabolite-level QC (molality, internal ratio, CRLB % of ref)."""
    with open(path, "r", encoding="utf-8-sig", newline="") as f:
        rows = [r for r in csv.reader(f) if any(cell.strip() for cell in r)]
    if len(rows) < 3:
        return None
    h0 = [x.strip().lower() for x in rows[0]]
    h1 = [x.strip().lower() for x in rows[1]]
    idx = {}
    for c in range(1, max(len(h0), len(h1))):
        g = h0[c] if c < len(h0) else ""
        s = h1[c] if c < len(h1) else ""
        if g and s and f"{g}.{s}" not in idx:
            idx[f"{g}.{s}"] = c
    if "mean.molality" not in idx and "mean.internal" not in idx:
        return None

    def _val(cols, key):
        ci = idx.get(key)
        if ci is None or ci >= len(cols):
            return None
        v = _to_float(cols[ci])
        return v if math.isfinite(v) else None

    order = []
    by_name = {}
    for r in rows[2:]:
        name = (r[0] if r else "").strip()
        if not name:
            continue
        entry = {
            "name": name,
            "raw": _val(r, "mean.raw"),
            "internal": _val(r, "mean.internal"),
            "mmol_kg": _val(r, "mean.molality"),
            "mM": _val(r, "mean.molarity"),
            "std_raw": _val(r, "std.raw"),
            "std_internal": _val(r, "std.internal"),
            "crlb_mmol_kg": _val(r, "std.molality"),
            "std_mM": _val(r, "std.molarity"),
            "crlb_pct_ref": None,
            "per_cr": None,
        }
        if name not in by_name:
            order.append(name)
        by_name[name] = entry

    if not order:
        return None

    # Auto-detect internal reference metabolite (mean.internal == 1.0 and positive molality)
    ref_name = None
    cands = [
        n for n in order
        if by_name[n]["internal"] is not None
        and abs(by_name[n]["internal"] - 1.0) < 1e-5
        and by_name[n]["mmol_kg"] is not None
        and by_name[n]["mmol_kg"] > 0
    ]
    pref = ("Cr+PCr", "NAA+NAAG", "Cr", "NAA")
    if len(cands) == 1:
        ref_name = cands[0]
    elif len(cands) > 1:
        for p in pref:
            if p in cands:
                ref_name = p
                break
        if not ref_name:
            plus = [n for n in cands if "+" in n]
            ref_name = plus[0] if plus else cands[0]
    else:
        for p in pref:
            if p in by_name and by_name[p]["mmol_kg"] is not None and by_name[p]["mmol_kg"] > 0:
                ref_name = p
                break

    ref_molality = by_name[ref_name]["mmol_kg"] if (ref_name and ref_name in by_name) else None
    if ref_molality is not None and ref_molality > 0:
        for n in order:
            m = by_name[n]
            if m["crlb_mmol_kg"] is not None:
                m["crlb_pct_ref"] = (m["crlb_mmol_kg"] / ref_molality) * 100.0

    return {
        "order": order,
        "by_name": by_name,
        "ref_name": ref_name,
        "ref_molality": ref_molality,
        "tCr_mmol": None,
    }


def _order_metabolites(recs):
    seen = set()
    all_m = []
    for r in recs:
        p = r.get("parsed")
        if not p:
            continue
        for n in p["order"]:
            if n not in seen:
                seen.add(n)
                all_m.append(n)
    comb, indiv, mm = [], [], []
    for n in all_m:
        if _is_combined_metab(n):
            comb.append(n)
        elif _is_mm_metab(n):
            mm.append(n)
        else:
            indiv.append(n)
    comb.sort(key=_combined_priority_key)
    indiv.sort(key=lambda s: s.lower())
    mm.sort(key=lambda s: s.lower())
    return comb + indiv + mm


def _detect_set_ref(recs):
    counts = {}
    best, best_n = None, 0
    for r in recs:
        rn = r["parsed"]["ref_name"] if r.get("parsed") else None
        if not rn:
            continue
        counts[rn] = counts.get(rn, 0) + 1
        if counts[rn] > best_n:
            best_n = counts[rn]
            best = rn
    return best


def _is_scan_failed_for_metabs(res_row):
    """Match original viewer isScanFailedForMetabs: manual override wins; else Preproc/Fit/auto Fail."""
    man_d = (res_row.get("final_decision_manual") or "").strip()
    if man_d:
        return man_d == "Fail"
    if (res_row.get("QC_preproc") or "") == "Fail":
        return True
    if (res_row.get("QC_FIT") or "") == "Fail":
        return True
    return (res_row.get("final_decision") or "") == "Fail"


def _compute_metab_rules(recs, metabs, r3b_mad, r4a_mad):
    rules = {}
    for m in metabs:
        cr, cc, ic = [], [], []
        for r in recs:
            p = r.get("parsed")
            d = p["by_name"].get(m) if p else None
            if not d:
                continue
            if d["crlb_pct_ref"] is not None:
                cr.append(d["crlb_pct_ref"])
            if d["mmol_kg"] is not None:
                cc.append(d["mmol_kg"])
            if d["per_cr"] is not None:
                ic.append(d["per_cr"])
        med = _median(cr)
        mad = _median([abs(x - med) for x in cr]) if med is not None else None
        wb = _mad_band(cc, r4a_mad)
        cb = _mad_band(ic, r4a_mad)
        rules[m] = {
            "r3b_med": med,
            "r3b_mad": mad,
            "r3b_limit": (med + r3b_mad * mad) if (med is not None and mad is not None) else None,
            "r4a_med": wb["med"],
            "r4a_mad": wb["mad"],
            "r4a_lo": wb["lo"],
            "r4a_hi": wb["hi"],
            "r4a_cr_med": cb["med"],
            "r4a_cr_mad": cb["mad"],
            "r4a_cr_lo": cb["lo"],
            "r4a_cr_hi": cb["hi"],
        }
    return rules


def _eval_r3b(rm, d):
    if not rm or not d or d["crlb_pct_ref"] is None or rm["r3b_limit"] is None:
        return None
    return "Pass" if d["crlb_pct_ref"] <= rm["r3b_limit"] + 1e-12 else "Fail"


def _eval_r4a_detail(rm, d):
    if not rm or not d:
        return {"flag": None, "water": False, "cr": False}
    w_ok = _in_band(d["mmol_kg"], rm["r4a_lo"], rm["r4a_hi"]) if (d["mmol_kg"] is not None and rm["r4a_lo"] is not None) else None
    c_ok = _in_band(d["per_cr"], rm["r4a_cr_lo"], rm["r4a_cr_hi"]) if (d["per_cr"] is not None and rm["r4a_cr_lo"] is not None) else None
    if w_ok is None and c_ok is None:
        return {"flag": None, "water": False, "cr": False}
    return {
        "flag": "Outlier" if (w_ok is False or c_ok is False) else "Pass",
        "water": (w_ok is False),
        "cr": (c_ok is False),
    }


def _count_r3b_fails(rec, rules, kept_metabs):
    p = rec.get("parsed")
    n_fail, n_miss = 0, 0
    fail_names, miss_names = [], []
    for m in kept_metabs:
        d = p["by_name"].get(m) if p else None
        v3 = _eval_r3b(rules.get(m), d)
        if v3 == "Fail":
            n_fail += 1
            fail_names.append(m)
        elif v3 is None:
            n_miss += 1
            miss_names.append(m)
    return {
        "n_fail": n_fail,
        "n_kept": len(kept_metabs),
        "n_miss": n_miss,
        "fail_names": fail_names,
        "miss_names": miss_names,
    }


def evaluate_metabolites(scans, scan_results, cfg, metab_cache=None):
    """Run the Quantify metabolites stage (R3_a, R3_b, R4_a, exclude failed scans, full exclusion) for DIFF and OFF."""
    res_by_id = {r["scan_id"]: r for r in scan_results}
    r3a_max = float(cfg.get("metab_r3a_crlb_max", METAB_R3A_CRLB_MAX))
    r3b_mad = float(cfg.get("metab_r3b_mad", METAB_R3B_MAD))
    r4a_mad = float(cfg.get("metab_r4a_mad", METAB_R4A_MAD))
    exclude_failed = bool(cfg.get("metab_exclude_failed", METAB_EXCLUDE_FAILED_SCANS))
    excluded_map = cfg.get("metab_excluded") or {}

    # Parse DIFF and OFF concentrations.csv (cached across UI interactions)
    parsed_by_kind = {"diff": {}, "off": {}}
    for kind, key in (("diff", "diff_conc"), ("off", "off_conc")):
        for sc in scans:
            sid = sc["scan_id"]
            cpath = sc.get(key)
            ckey = (kind, sid, cpath)
            if metab_cache is not None and ckey in metab_cache:
                p = metab_cache[ckey]
            else:
                p = None
                if cpath:
                    try:
                        p = parse_metab_concentrations_csv(cpath)
                    except Exception:
                        p = None
                if metab_cache is not None:
                    metab_cache[ckey] = p
            parsed_by_kind[kind][sid] = p

    # Attach OFF tCr (mmol/kg) to both DIFF and OFF records for /tCr ratios
    off_tcr = {}
    for sc in scans:
        sid = sc["scan_id"]
        op = parsed_by_kind["off"].get(sid)
        tcr_val = None
        if op:
            bn = op["by_name"]
            for cname in cfg.get("tcr_candidates", TCR_CANDIDATES):
                d = bn.get(cname)
                if d and d["mmol_kg"] is not None and d["mmol_kg"] > 0:
                    tcr_val = d["mmol_kg"]
                    break
        off_tcr[sid] = tcr_val

    sets_out = {}
    for kind in ("diff", "off"):
        recs = []
        for sc in scans:
            sid = sc["scan_id"]
            rr = res_by_id.get(sid, {})
            p_raw = parsed_by_kind[kind].get(sid)
            p = None
            if p_raw is not None:
                tcr = off_tcr.get(sid)
                by_copy = {}
                for mn, md in p_raw["by_name"].items():
                    mc = dict(md)
                    if tcr is not None and tcr > 0 and mc["mmol_kg"] is not None:
                        mc["per_cr"] = mc["mmol_kg"] / tcr
                    else:
                        mc["per_cr"] = None
                    by_copy[mn] = mc
                p = {
                    "order": list(p_raw["order"]),
                    "by_name": by_copy,
                    "ref_name": p_raw["ref_name"],
                    "ref_molality": p_raw["ref_molality"],
                    "tCr_mmol": tcr,
                }
            recs.append({
                "scan_id": sid,
                "sub": sc["sub"],
                "ses": sc["ses"],
                "acq": sc["acq"],
                "group": rr.get("group", ""),
                "is_failed": _is_scan_failed_for_metabs(rr),
                "parsed": p,
            })

        metabs = _order_metabolites(recs)
        ref_name = _detect_set_ref(recs)
        excl_list = [m for m in (excluded_map.get(kind) or []) if m in metabs]
        kept_metabs = [m for m in metabs if m not in excl_list]

        failed_recs = [r for r in recs if r["is_failed"]]
        failed_ids = {r["scan_id"] for r in failed_recs}
        active_recs = [r for r in recs if not r["is_failed"]] if exclude_failed else list(recs)

        # Pass 1: R3_b / R4_a on active scans
        rules0 = _compute_metab_rules(active_recs, metabs, r3b_mad, r4a_mad)

        # Full exclusion: scans failing R3_b in ALL kept metabolites
        all_fail_ids = []
        all_fail_set = set()
        for r in active_recs:
            c0 = _count_r3b_fails(r, rules0, kept_metabs)
            if kept_metabs and c0["n_miss"] == 0 and c0["n_fail"] == len(kept_metabs):
                all_fail_ids.append(r["scan_id"])
                all_fail_set.add(r["scan_id"])

        # Pass 2: recompute R3_b / R4_a excluding fully-excluded scans
        stats_active = [r for r in active_recs if r["scan_id"] not in all_fail_set]
        rules = _compute_metab_rules(stats_active, metabs, r3b_mad, r4a_mad) if (all_fail_set and stats_active) else rules0

        # R3_a: cohort mean %CRLB over stats_active (conc > 1e-6)
        r3a = {}
        for m in metabs:
            s_val, n_ok, n_zero, n_all = 0.0, 0, 0, 0
            for r in stats_active:
                p = r["parsed"]
                d = p["by_name"].get(m) if p else None
                if not d:
                    continue
                n_all += 1
                if d["mmol_kg"] is not None and d["mmol_kg"] > 1e-6 and d["crlb_mmol_kg"] is not None:
                    s_val += (d["crlb_mmol_kg"] / d["mmol_kg"]) * 100.0
                    n_ok += 1
                else:
                    n_zero += 1
            mean_v = (s_val / n_ok) if n_ok > 0 else None
            r3a[m] = {
                "mean": mean_v,
                "flag": "n/a" if mean_v is None else ("Fail" if mean_v > r3a_max else "Pass"),
                "n": n_ok,
                "n_zero": n_zero,
                "n_all": n_all,
                "decision": "excluded" if m in excl_list else "kept",
            }

        # Per-scan evaluated rows (retaining ALL scans for workbook, flagging exclusion status)
        rows_out = []
        for r in recs:
            sid = r["scan_id"]
            p = r["parsed"]
            info = _count_r3b_fails(r, rules, kept_metabs)
            is_earlier_excl = exclude_failed and (sid in failed_ids)
            is_full_excl = (not is_earlier_excl) and (sid in all_fail_set)
            in_stats = "no (failed)" if is_earlier_excl else ("no (all kept metabs failed)" if is_full_excl else "yes")
            mq_status = "Excluded (earlier QC)" if is_earlier_excl else ("Fully excluded" if is_full_excl else "Included")
            fails_str = (
                f"{info['n_fail']}/{info['n_kept']}" + (f" ({info['n_miss']} n/a)" if info["n_miss"] else "")
                if (p and kept_metabs) else ""
            )
            m_cells = {}
            for m in metabs:
                d = p["by_name"].get(m) if p else None
                v3 = _eval_r3b(rules.get(m), d)
                v4d = _eval_r4a_detail(rules.get(m), d)
                m_cells[m] = {
                    "internal": d["internal"] if d else None,
                    "mmol_kg": d["mmol_kg"] if d else None,
                    "per_cr": d["per_cr"] if d else None,
                    "crlb_mmol_kg": d["crlb_mmol_kg"] if d else None,
                    "crlb_pct_ref": d["crlb_pct_ref"] if d else None,
                    "r3b": v3,
                    "r4a": v4d["flag"],
                    "r4a_water": v4d["water"],
                    "r4a_cr": v4d["cr"],
                }
            rows_out.append({
                "scan_id": sid,
                "sub": r["sub"],
                "ses": r["ses"],
                "acq": r["acq"],
                "group": r["group"],
                "has_data": p is not None,
                "is_failed": r["is_failed"],
                "is_earlier_excl": is_earlier_excl,
                "is_full_excl": is_full_excl,
                "in_stats": in_stats,
                "metab_qc_status": mq_status,
                "r3b_fails_kept": fails_str,
                "r3b_n_fail": info["n_fail"],
                "r3b_n_kept": info["n_kept"],
                "r3b_n_miss": info["n_miss"],
                "r3b_fail_names": info["fail_names"],
                "ref_name": (p["ref_name"] if p else "") or "",
                "ref_molality": p["ref_molality"] if p else None,
                "tCr_mmol": p["tCr_mmol"] if p else None,
                "metabs": m_cells,
            })

        sets_out[kind] = {
            "kind": kind,
            "label": f"{kind.upper()} spectrum",
            "sheet": f"Metabolites_{kind}",
            "ref_name": ref_name or "",
            "metabs": metabs,
            "excluded": excl_list,
            "kept_metabs": kept_metabs,
            "exclude_failed": exclude_failed,
            "failed_scans": [r["scan_id"] for r in failed_recs],
            "fully_excluded_scans": all_fail_ids,
            "n_active": len(active_recs),
            "n_stats": len(stats_active),
            "r3a_max": r3a_max,
            "r3b_mad": r3b_mad,
            "r4a_mad": r4a_mad,
            "r3a": r3a,
            "rules": rules,
            "rows": rows_out,
        }

    return sets_out



# -----------------------------------------------------------------------------
# Pure-Stdlib Excel (.xlsx) & CSV Exporter + State Persistence
# -----------------------------------------------------------------------------

def _col_letter(idx_1based: int) -> str:
    s = ""
    n = idx_1based
    while n > 0:
        n, r = divmod(n - 1, 26)
        s = chr(65 + r) + s
    return s


def _csv_num(v):
    """Format finite float for CSV without heavy rounding."""
    if v is None or isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v):
        return ""
    return f"{v:.10g}"


def _xlsx_num(v):
    """Return full-precision float for Excel numeric cells, or empty string if non-finite."""
    if v is None or isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v):
        return ""
    return float(v)


def write_csv_report(path: Path, results, cfg=None):
    criteria = build_criteria(cfg)
    headers = (
        ["scan_id", "sub", "ses", "acq", "group", "QC_preproc", "QC_FIT"]
        + [c["header"] for c in criteria]
        + [
            "final_decision", "final_decision_manual", "notes",
            "sf_MHz", "diff_corr_r", "NAA_SNR", "NAA_FWHM_Hz",
            "diff_lw_Hz", "diff_shift_ppm", "diff_phase0_deg", "diff_phase1_deg_ppm",
            "off_lw_Hz", "off_shift_ppm", "off_phase0_deg", "off_phase1_deg_ppm",
            "GABA_label", "GABA+/tCr", "Glx/tCr", "GABA+/H2O_mM", "Glx/H2O_mM",
            "CRLB_GABA+_%", "CRLB_Glx_%", "CRLB_tCr_OFF_%", "GM", "WM", "CSF", "errors",
        ]
    )
    with open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(headers)
        for r in results:
            w.writerow(
                [r["scan_id"], r["sub"], r["ses"], r["acq"], r["group"], r["QC_preproc"], r["QC_FIT"]]
                + [r["flags"].get(c["id"], "") for c in criteria]
                + [
                    r["final_decision"], r["final_decision_manual"], r["notes"],
                    _csv_num(r["sf_MHz"]), _csv_num(r["diff_corr_r"]),
                    _csv_num(r["NAA_SNR"]), _csv_num(r["NAA_FWHM_Hz"]),
                    _csv_num(r["diff_lw_Hz"]), _csv_num(r["diff_shift_ppm"]),
                    _csv_num(r["diff_phase0_deg"]), _csv_num(r["diff_phase1_deg_ppm"]),
                    _csv_num(r["off_lw_Hz"]), _csv_num(r["off_shift_ppm"]),
                    _csv_num(r["off_phase0_deg"]), _csv_num(r["off_phase1_deg_ppm"]),
                    r["GABA_label"], _csv_num(r["GABA_tCr"]), _csv_num(r["Glx_tCr"]),
                    _csv_num(r["GABA_H2O_mM"]), _csv_num(r["Glx_H2O_mM"]),
                    _csv_num(r["CRLB_GABA_pct"]), _csv_num(r["CRLB_Glx_pct"]),
                    _csv_num(r["CRLB_tCr_OFF_pct"]),
                    _csv_num(r["GM"]), _csv_num(r["WM"]), _csv_num(r["CSF"]),
                    "; ".join(r["errors"]),
                ]
            )


def write_xlsx_report(path: Path, results, group_stats, cfg=None, metab_sets=None):
    """Write a color-coded OOXML .xlsx workbook with conditional formatting using stdlib only."""
    criteria = build_criteria(cfg)
    stamp = datetime.now().strftime("%Y-%m-%d %H:%M")

    # Styles:
    #   cellXfs: 0=default, 1=header, 2=pass(green), 3=fail(red), 4=outlier(orange), 5=needs(purple), 6=section title, 7=note/banner
    #   dxfs (for conditionalFormatting so colours follow edits in Excel):
    #     0=green(Pass/kept/Included), 1=red(Fail/excluded/Fully excluded), 2=orange(Outlier/outlier-Fail), 3=purple(Needs attention)
    styles_xml = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">
  <fonts count="8">
    <font><sz val="10"/><name val="Calibri"/></font>
    <font><b/><sz val="10"/><color rgb="FFFFFFFF"/><name val="Calibri"/></font>
    <font><b/><sz val="10"/><color rgb="FF274E13"/><name val="Calibri"/></font>
    <font><b/><sz val="10"/><color rgb="FF990000"/><name val="Calibri"/></font>
    <font><b/><sz val="10"/><color rgb="FFB45F06"/><name val="Calibri"/></font>
    <font><b/><sz val="10"/><color rgb="FF351C75"/><name val="Calibri"/></font>
    <font><b/><sz val="10"/><color rgb="FF1F3A5F"/><name val="Calibri"/></font>
    <font><i/><sz val="9"/><color rgb="FF475569"/><name val="Calibri"/></font>
  </fonts>
  <fills count="8">
    <fill><patternFill patternType="none"/></fill>
    <fill><patternFill patternType="gray125"/></fill>
    <fill><patternFill patternType="solid"><fgColor rgb="FF1F3A5F"/></patternFill></fill>
    <fill><patternFill patternType="solid"><fgColor rgb="FFD9EAD3"/></patternFill></fill>
    <fill><patternFill patternType="solid"><fgColor rgb="FFF4CCCC"/></patternFill></fill>
    <fill><patternFill patternType="solid"><fgColor rgb="FFFCE5CD"/></patternFill></fill>
    <fill><patternFill patternType="solid"><fgColor rgb="FFD9D2E9"/></patternFill></fill>
    <fill><patternFill patternType="solid"><fgColor rgb="FFF1F5F9"/></patternFill></fill>
  </fills>
  <borders count="2">
    <border><left/><right/><top/><bottom/><diagonal/></border>
    <border>
      <left style="thin"><color rgb="FFD0D7DE"/></left>
      <right style="thin"><color rgb="FFD0D7DE"/></right>
      <top style="thin"><color rgb="FFD0D7DE"/></top>
      <bottom style="thin"><color rgb="FFD0D7DE"/></bottom>
    </border>
  </borders>
  <cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>
  <cellXfs count="8">
    <xf numFmtId="0" fontId="0" fillId="0" borderId="1" xfId="0"/>
    <xf numFmtId="0" fontId="1" fillId="2" borderId="1" xfId="0"><alignment wrapText="1" vertical="center"/></xf>
    <xf numFmtId="0" fontId="2" fillId="3" borderId="1" xfId="0"><alignment horizontal="center"/></xf>
    <xf numFmtId="0" fontId="3" fillId="4" borderId="1" xfId="0"><alignment horizontal="center"/></xf>
    <xf numFmtId="0" fontId="4" fillId="5" borderId="1" xfId="0"><alignment horizontal="center"/></xf>
    <xf numFmtId="0" fontId="5" fillId="6" borderId="1" xfId="0"><alignment horizontal="center"/></xf>
    <xf numFmtId="0" fontId="6" fillId="0" borderId="0" xfId="0"/>
    <xf numFmtId="0" fontId="7" fillId="7" borderId="0" xfId="0"/>
  </cellXfs>
  <dxfs count="4">
    <dxf><font><b/><color rgb="FF274E13"/></font><fill><patternFill patternType="solid"><bgColor rgb="FFD9EAD3"/></patternFill></fill></dxf>
    <dxf><font><b/><color rgb="FF990000"/></font><fill><patternFill patternType="solid"><bgColor rgb="FFF4CCCC"/></patternFill></fill></dxf>
    <dxf><font><b/><color rgb="FFB45F06"/></font><fill><patternFill patternType="solid"><bgColor rgb="FFFCE5CD"/></patternFill></fill></dxf>
    <dxf><font><b/><color rgb="FF351C75"/></font><fill><patternFill patternType="solid"><bgColor rgb="FFD9D2E9"/></patternFill></fill></dxf>
  </dxfs>
</styleSheet>"""

    def _status_style(val, is_outlier_rule=False):
        if val in ("Pass", "kept", "Included"):
            return 2
        if val in ("Fail", "excluded", "Fully excluded", "Excluded (earlier QC)"):
            return 4 if is_outlier_rule else 3
        if val == "Outlier":
            return 4
        if val == "Needs attention":
            return 5
        return 0

    def _cf_block(sqref, rules_spec):
        """Build OOXML <conditionalFormatting> block. rules_spec: list of (exact_text, dxf_id)."""
        parts = []
        for prio, (txt, dxf_id) in enumerate(rules_spec, start=1):
            esc_txt = xml_escape(txt)
            parts.append(
                f'<cfRule type="cellIs" dxfId="{dxf_id}" priority="{prio}" operator="equal">'
                f'<formula>"{esc_txt}"</formula></cfRule>'
            )
        return f'<conditionalFormatting sqref="{sqref}">{"".join(parts)}</conditionalFormatting>'

    def _cell_xml(r_idx, c_idx, val, style=0, formula=None):
        ref = f"{_col_letter(c_idx)}{r_idx}"
        if formula is not None:
            return f'<c r="{ref}" s="{style}" t="str"><f>{xml_escape(formula)}</f><v>{xml_escape(str(val))}</v></c>'
        if val == "" or val is None:
            return f'<c r="{ref}" s="{style}"/>'
        if isinstance(val, (int, float)) and not isinstance(val, bool) and math.isfinite(val):
            return f'<c r="{ref}" s="{style}"><v>{val}</v></c>'
        return f'<c r="{ref}" s="{style}" t="inlineStr"><is><t>{xml_escape(str(val))}</t></is></c>'

    def _build_sheet(rows_spec, col_widths, freeze_row=1, cf_blocks=None):
        cols_xml = "".join(
            f'<col min="{i+1}" max="{i+1}" width="{w}" customWidth="1"/>'
            for i, w in enumerate(col_widths)
        )
        body = []
        for r_idx, row in enumerate(rows_spec, start=1):
            cells = []
            for c_idx, item in enumerate(row, start=1):
                if isinstance(item, tuple):
                    val = item[0]
                    st = item[1]
                    fm = item[2] if len(item) > 2 else None
                else:
                    val, st, fm = item, 0, None
                cells.append(_cell_xml(r_idx, c_idx, val, st, fm))
            body.append(f'<row r="{r_idx}">{"".join(cells)}</row>')
        pane_xml = (
            f'<pane ySplit="{freeze_row}" topLeftCell="A{freeze_row+1}" activePane="bottomLeft" state="frozen"/>'
            if freeze_row > 0 else ""
        )
        cf_xml = "".join(cf_blocks or [])
        return (
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
            f'<sheetViews><sheetView workbookViewId="0">{pane_xml}</sheetView></sheetViews>'
            f"<cols>{cols_xml}</cols>"
            f"<sheetData>{''.join(body)}</sheetData>"
            f"{cf_xml}"
            "</worksheet>"
        )

    # 1. QC sheet (plain Excel formula without XOR -> zero _xlfn.XOR / #NAME? errors)
    qc_headers = (
        ["scan_id", "sub", "ses", "acq", "group", "QC_preproc", "QC_FIT"]
        + [c["header"] for c in criteria]
        + ["final_decision", "final_decision_manual", "notes"]
    )
    qc_rows = [[(h, 1) for h in qc_headers]]
    for idx, r in enumerate(results, start=2):
        # Plain equivalent of XOR: inside the else-branch of AND(A,B), OR(A,B) is true iff exactly one of A,B is true.
        formula = (
            f'IF(AND(COUNTIF(H{idx}:J{idx},"Fail")>0,OR(F{idx}="Fail",G{idx}="Fail")),"Fail",'
            f'IF(OR(COUNTIF(H{idx}:J{idx},"Fail")>0,F{idx}="Fail",G{idx}="Fail"),"Needs attention",'
            f'IF(COUNTIF(K{idx}:O{idx},"Fail")>0,"Outlier",'
            f'IF(COUNTA(F{idx}:O{idx})>0,"Pass",""))))'
        )
        row = [
            r["scan_id"], r["sub"], r["ses"], r["acq"], r["group"],
            (r["QC_preproc"], 0),
            (r["QC_FIT"], 0),
        ]
        for c in criteria:
            row.append((r["flags"].get(c["id"], ""), 0))
        row.append((r["final_decision"], 0, formula))
        row.append((r["final_decision_manual"], 0))
        row.append(r["notes"])
        qc_rows.append(row)
    qc_widths = [38, 10, 8, 22, 16, 12, 10] + [20] * len(criteria) + [16, 20, 32]
    n_qc = max(2, len(results) + 1)
    qc_cf = [
        _cf_block(f"F2:J{n_qc}", [("Pass", 0), ("Fail", 1)]),
        _cf_block(f"K2:O{n_qc}", [("Pass", 0), ("Fail", 2)]),
        _cf_block(f"P2:Q{n_qc}", [("Pass", 0), ("Fail", 1), ("Outlier", 2), ("Needs attention", 3)]),
    ]

    # 2. QC_metrics sheet (full float precision)
    m_headers = [
        "scan_id", "group", "sf_MHz", "diff_corr_r", "NAA_SNR", "NAA_FWHM_Hz",
        "diff_lw_Hz", "diff_shift_ppm", "diff_phase0_deg", "diff_phase1_deg_ppm",
        "off_lw_Hz", "off_shift_ppm", "off_phase0_deg", "off_phase1_deg_ppm",
        "GABA_label", "GABA+/tCr", "Glx/tCr", "GABA+/H2O_mM", "Glx/H2O_mM",
        "CRLB_GABA+_%", "CRLB_Glx_%", "CRLB_tCr_OFF_%", "GM", "WM", "CSF", "errors",
    ]
    m_rows = [[(h, 1) for h in m_headers]]
    for r in results:
        m_rows.append([
            r["scan_id"], r["group"], _xlsx_num(r["sf_MHz"]),
            _xlsx_num(r["diff_corr_r"]), _xlsx_num(r["NAA_SNR"]), _xlsx_num(r["NAA_FWHM_Hz"]),
            _xlsx_num(r["diff_lw_Hz"]), _xlsx_num(r["diff_shift_ppm"]), _xlsx_num(r["diff_phase0_deg"]), _xlsx_num(r["diff_phase1_deg_ppm"]),
            _xlsx_num(r["off_lw_Hz"]), _xlsx_num(r["off_shift_ppm"]), _xlsx_num(r["off_phase0_deg"]), _xlsx_num(r["off_phase1_deg_ppm"]),
            r["GABA_label"], _xlsx_num(r["GABA_tCr"]), _xlsx_num(r["Glx_tCr"]),
            _xlsx_num(r["GABA_H2O_mM"]), _xlsx_num(r["Glx_H2O_mM"]),
            _xlsx_num(r["CRLB_GABA_pct"]), _xlsx_num(r["CRLB_Glx_pct"]), _xlsx_num(r["CRLB_tCr_OFF_pct"]),
            _xlsx_num(r["GM"]), _xlsx_num(r["WM"]), _xlsx_num(r["CSF"]),
            "; ".join(r["errors"]),
        ])
    m_rows.append([])
    m_rows.append([("Group summary statistics", 6)])
    m_rows.append([(h, 1) for h in ["group", "metric", "n", "mean", "sd", "cutoff_low", "cutoff_high"]])
    for gname, gs in group_stats.items():
        for mname, st in gs["metrics"].items():
            m_rows.append([
                gname, mname, st.get("n", ""),
                _xlsx_num(st.get("mean")), _xlsx_num(st.get("sd")),
                _xlsx_num(st.get("cutoff_low")), _xlsx_num(st.get("cutoff_high")),
            ])
    m_widths = [38, 16, 12] + [15] * 22 + [40]

    sheets = [
        ("QC", _build_sheet(qc_rows, qc_widths, freeze_row=1, cf_blocks=qc_cf)),
        ("QC_metrics", _build_sheet(m_rows, m_widths, freeze_row=1)),
    ]

    # 3-5. Metabolite_QC, Metabolites_diff, Metabolites_off sheets
    if metab_sets:
        any_set = next(iter(metab_sets.values()))
        lim_str = _fmt_thr(any_set["r3a_max"])
        excl_on = any_set["exclude_failed"]
        mq_note = (
            f"Metabolite QC decisions (R3_a: cohort mean %CRLB <= {lim_str}%; %CRLB = CRLB / concentration * 100, "
            f"fits with concentration ~0 left out) - saved {stamp}. "
            f"Exclude failed scans: {'ON' if excl_on else 'OFF'}. "
            "Full exclusion: scans failing R3_b in all kept metabolites are marked Fully excluded and left out of R3_a/R3_b/R4_a statistics (data retained in Metabolites sheets)."
        )
        mq_headers = [
            "fit_set", "sheet", "metabolite", "mean_pct_CRLB", "R3_a",
            "n_scans", "n_excluded_zero", "exclude_failed_scans", "n_failed_excluded",
            "excluded_failed_scans", "n_kept_metabs", "n_fully_excluded_all_r3b",
            "fully_excluded_scans", "user_decision",
        ]
        mq_rows = [[(mq_note, 7)], [(h, 1) for h in mq_headers]]
        for kind in ("diff", "off"):
            ms = metab_sets.get(kind)
            if not ms or not ms["metabs"]:
                continue
            ex_ids = ", ".join(ms["failed_scans"]) if ms["exclude_failed"] else ""
            full_ids = ", ".join(ms["fully_excluded_scans"])
            for m in ms["metabs"]:
                x = ms["r3a"][m]
                mq_rows.append([
                    ms["label"], ms["sheet"], m, _xlsx_num(x["mean"]),
                    (x["flag"], 0),
                    x["n"], x["n_zero"],
                    "yes" if ms["exclude_failed"] else "no",
                    len(ms["failed_scans"]) if ms["exclude_failed"] else 0,
                    ex_ids,
                    len(ms["kept_metabs"]),
                    len(ms["fully_excluded_scans"]),
                    full_ids,
                    (x["decision"], 0),
                ])
        mq_widths = [18, 18, 14, 15, 8, 9, 16, 18, 16, 34, 14, 22, 34, 14]
        n_mq = max(3, len(mq_rows))
        mq_cf = [
            _cf_block(f"E3:E{n_mq}", [("Pass", 0), ("Fail", 1)]),
            _cf_block(f"N3:N{n_mq}", [("kept", 0), ("excluded", 1)]),
        ]
        sheets.append(("Metabolite_QC", _build_sheet(mq_rows, mq_widths, freeze_row=2, cf_blocks=mq_cf)))

        for kind in ("diff", "off"):
            ms = metab_sets.get(kind)
            if not ms or not ms["metabs"]:
                continue
            ref = ms["ref_name"] or "ref"
            r3b_str = _fmt_thr(ms["r3b_mad"])
            r4a_str = _fmt_thr(ms["r4a_mad"])
            note1 = (
                f"{ms['label']} metabolite concentrations & CRLB (reference: {ref}; "
                f"R3_b fail if CRLB % of {ref} > median + {r3b_str} MAD; "
                f"R4_a outlier if mmol/kg or /tCr outside median +/- {r4a_str} MAD) - saved {stamp}."
            )
            hdr = [
                "scan_id", "sub", "ses", "acq", "group",
                "in_stats", "metab_qc_status", "r3b_fails_kept",
                "ref_metab", "ref_mmol_kg", "tCr_mmol_kg",
            ]
            r3b_cols = []
            r4a_cols = []
            for m in ms["metabs"]:
                base_col = len(hdr) + 1
                hdr.extend([
                    f"{m} (/{ref})",
                    f"{m} (mmol/kg)",
                    f"{m} (/tCr)",
                    f"{m} CRLB (mmol/kg)",
                    f"{m} CRLB (% of {ref})",
                    f"{m} R3_b",
                    f"{m} R4_a",
                ])
                r3b_cols.append(_col_letter(base_col + 5))
                r4a_cols.append(_col_letter(base_col + 6))
            s_rows = [[(note1, 7)], [(h, 1) for h in hdr]]
            for row_d in ms["rows"]:
                r_out = [
                    row_d["scan_id"], row_d["sub"], row_d["ses"], row_d["acq"], row_d["group"],
                    row_d["in_stats"], (row_d["metab_qc_status"], 0), row_d["r3b_fails_kept"],
                    row_d["ref_name"], _xlsx_num(row_d["ref_molality"]), _xlsx_num(row_d["tCr_mmol"]),
                ]
                for m in ms["metabs"]:
                    mc = row_d["metabs"][m]
                    r_out.extend([
                        _xlsx_num(mc["internal"]),
                        _xlsx_num(mc["mmol_kg"]),
                        _xlsx_num(mc["per_cr"]),
                        _xlsx_num(mc["crlb_mmol_kg"]),
                        _xlsx_num(mc["crlb_pct_ref"]),
                        (mc["r3b"] or "", 0),
                        (mc["r4a"] or "", 0),
                    ])
                s_rows.append(r_out)
            s_widths = [38, 10, 8, 20, 14, 24, 20, 14, 12, 14, 14] + [16] * (len(ms["metabs"]) * 7)
            n_sr = max(3, len(s_rows))
            s_cf = [
                _cf_block(f"G3:G{n_sr}", [("Included", 0), ("Fully excluded", 1), ("Excluded (earlier QC)", 1)]),
            ]
            if r3b_cols:
                sq_r3b = " ".join(f"{col}3:{col}{n_sr}" for col in r3b_cols)
                s_cf.append(_cf_block(sq_r3b, [("Pass", 0), ("Fail", 1)]))
            if r4a_cols:
                sq_r4a = " ".join(f"{col}3:{col}{n_sr}" for col in r4a_cols)
                s_cf.append(_cf_block(sq_r4a, [("Pass", 0), ("Outlier", 2)]))
            sheets.append((ms["sheet"], _build_sheet(s_rows, s_widths, freeze_row=2, cf_blocks=s_cf)))

    # 6. QC_groups sheet
    grp_rows = [[("group", 1), ("scan_id", 1), ("grouping_mode", 1)]]
    gmode = (cfg or {}).get("group_by", GROUP_BY)
    for r in results:
        grp_rows.append([r["group"] or "(unassigned)", r["scan_id"], gmode])
    if gmode == "custom" and (cfg or {}).get("custom_groups"):
        grp_rows.append([])
        grp_rows.append([("Custom group rules", 6)])
        grp_rows.append([("group", 1), ("patterns", 1)])
        for rule in cfg["custom_groups"]:
            grp_rows.append([rule["name"], ", ".join(rule.get("patterns", []))])
    sheets.append(("QC_groups", _build_sheet(grp_rows, [20, 40, 18], freeze_row=1)))

    # 7. Legend sheet
    r3a_t = _fmt_thr((cfg or {}).get("metab_r3a_crlb_max", METAB_R3A_CRLB_MAX))
    r3b_t = _fmt_thr((cfg or {}).get("metab_r3b_mad", METAB_R3B_MAD))
    r4a_t = _fmt_thr((cfg or {}).get("metab_r4a_mad", METAB_R4A_MAD))
    leg_rows = [
        [("Column / Rule", 1), ("Category", 1), ("Meaning", 1)],
        ["QC_preproc", "Visual inspection", "Manual Pass/Fail rating of preprocessing spectra and mergedReports.html"],
        ["QC_FIT", "Visual inspection", "Manual Pass/Fail rating of FSL-MRS diff and off fit reports"],
    ]
    for c in criteria:
        cat = "Outlier rule (orange)" if c["outlier"] else "Hard rule (red)"
        leg_rows.append([c["header"], cat, c["text"] + ". Pass/Fail computed automatically; empty = could not be computed."])
    leg_rows.extend([
        ["final_decision", "Combined scan decision", "Excel formula (auto-updates with edits). Fail (red): hard rule Fail AND visual Fail; Needs attention (purple): hard rule Fail OR visual Fail, not both; Outlier (orange): only outlier rule(s) Fail; Pass (green): no rule failed."],
        ["GABA+/tCr, Glx/tCr", "Stored metric (scan QC)", "Water-scaled molarity ratio: auto-detected GABA+ (any GABA+<something> or GABA) or Glx (diff) divided by tCr (Cr+PCr, off)."],
        ["Metabolite_QC (R3_a)", "Metabolite reporting rule", f"Cohort mean %CRLB <= {r3a_t}% over scans with concentration > 0 (decides whether to report a metabolite, not scan exclusion)."],
        ["Metabolites_* (R3_b)", "Metabolite fail rule (red)", f"CRLB as % of spectrum reference metabolite (NAA+NAAG on DIFF, Cr+PCr on OFF) <= group median + {r3b_t} MAD. Scans failing R3_b in all kept metabolites are Fully excluded from metabolite statistics (data retained)."],
        ["Metabolites_* (R4_a)", "Metabolite outlier rule (orange)", f"Water-referenced concentration (mmol/kg) and OFF-tCr-referenced concentration (/tCr) each within that metabolite's group median +/- {r4a_t} MAD."],
    ])
    sheets.append(("Legend", _build_sheet(leg_rows, [28, 28, 96], freeze_row=1)))

    content_types = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
        '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
        '<Default Extension="xml" ContentType="application/xml"/>'
        '<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>'
        '<Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>'
        + "".join(
            f'<Override PartName="/xl/worksheets/sheet{i}.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>'
            for i in range(1, len(sheets) + 1)
        )
        + "</Types>"
    )
    rels_root = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>'
        "</Relationships>"
    )
    wb_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
        'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"><sheets>'
        + "".join(
            f'<sheet name="{xml_escape(name)}" sheetId="{i}" r:id="rId{i}"/>'
            for i, (name, _) in enumerate(sheets, start=1)
        )
        + "</sheets></workbook>"
    )
    wb_rels = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        + "".join(
            f'<Relationship Id="rId{i}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet{i}.xml"/>'
            for i in range(1, len(sheets) + 1)
        )
        + f'<Relationship Id="rId{len(sheets)+1}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>'
        + "</Relationships>"
    )

    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("[Content_Types].xml", content_types)
        zf.writestr("_rels/.rels", rels_root)
        zf.writestr("xl/workbook.xml", wb_xml)
        zf.writestr("xl/_rels/workbook.xml.rels", wb_rels)
        zf.writestr("xl/styles.xml", styles_xml)
        for i, (_, xml_body) in enumerate(sheets, start=1):
            zf.writestr(f"xl/worksheets/sheet{i}.xml", xml_body)


def load_qc_state(state_path: Path, csv_path: Path):
    """Load persisted manual ratings, custom groups, and metabolite QC choices (supports v1 & v2 files)."""
    meta = {}
    scans_state = {}
    if state_path.is_file():
        try:
            raw = json.loads(state_path.read_text(encoding="utf-8"))
            if isinstance(raw, dict) and "_meta" in raw and "scans" in raw:
                meta = raw.get("_meta") or {}
                scans_state = raw.get("scans") or {}
                return scans_state, meta
            if isinstance(raw, dict):
                return raw, {}
        except Exception:
            pass
    if csv_path.is_file():
        try:
            with open(csv_path, "r", encoding="utf-8-sig", newline="") as f:
                for row in csv.DictReader(f):
                    sid = row.get("scan_id", "").strip()
                    if sid:
                        scans_state[sid] = {
                            "QC_preproc": row.get("QC_preproc", "").strip(),
                            "QC_FIT": row.get("QC_FIT", "").strip(),
                            "final_decision_manual": row.get("final_decision_manual", "").strip(),
                            "notes": row.get("notes", ""),
                        }
        except Exception:
            pass
    return scans_state, meta


def save_qc_state(state_path: Path, scans_state: dict, cfg: dict):
    payload = {
        "_meta": {
            "version": 2,
            "group_by": cfg.get("group_by", GROUP_BY),
            "custom_groups": cfg.get("custom_groups", []),
            "scan_groups": cfg.get("scan_groups", {}),
            "metab_exclude_failed": bool(cfg.get("metab_exclude_failed", False)),
            "metab_excluded": cfg.get("metab_excluded", {"diff": [], "off": []}),
        },
        "scans": scans_state,
    }
    state_path.write_text(json.dumps(payload, indent=2, sort_keys=True), encoding="utf-8")


# -----------------------------------------------------------------------------
# Preproc Spectra Payload for Interactive Browser Plots
# -----------------------------------------------------------------------------

def get_scan_spectra_payload(scan: dict, lb_hz: float):
    out = {"scan_id": scan["scan_id"], "lb_hz": lb_hz, "off_lb_hz": PLOT_OFF_LB_HZ, "panels": {}}

    def _slice_panel(spec, lo, hi):
        ppm, y = spec
        px, py = [], []
        for p, v in zip(ppm, y):
            if lo <= p <= hi:
                px.append(float(p))
                py.append(float(v))
        if not px:
            raise ValueError(f"spectrum has no points between {lo:g} and {hi:g} ppm")
        return {"ppm": px, "y": py}

    for kind, panels in (
        ("diff", (("diff_zoom", 2.6, 4.2), ("diff_full", 1.8, 4.2))),
        ("off", (("off", 0.5, 4.2),)),
    ):
        try:
            d = _read_scan_nifti(scan, kind)
            sp = to_spectrum(d, lb_hz if kind == "diff" else PLOT_OFF_LB_HZ)
            for name, lo, hi in panels:
                try:
                    out["panels"][name] = _slice_panel(sp, lo, hi)
                except Exception as ex:
                    out[kind + "_error"] = str(ex)
        except Exception as ex:
            out[kind + "_error"] = str(ex)

    return out


def spectrum_warnings(scans, results):
    """Describe missing spectra and missing R1/R2 metrics for the terminal and viewer."""
    warnings = []

    def finite(v):
        return isinstance(v, (int, float)) and math.isfinite(v)

    missing_diff = [
        r["scan_id"] for r in results
        if not finite(r.get("NAA_SNR")) or not finite(r.get("NAA_FWHM_Hz"))
    ]
    by_id = {sc["scan_id"]: sc for sc in scans}
    for sid, sc in by_id.items():
        if not sc.get("diff_nii") and sid not in missing_diff:
            missing_diff.append(sid)
    if missing_diff:
        warnings.append(
            f"Difference spectra or NAA metrics are missing or unreadable for {len(missing_diff)} of {len(scans)} scan(s). "
            "R1 (correlation) and R2 (NAA SNR and linewidth) depend on these spectra. "
            "Check PREPROC/<scan>/diff.nii.gz or use --preproc-dir. "
            f"Affected scans: {', '.join(missing_diff[:5])}" + (" ..." if len(missing_diff) > 5 else "")
        )
    missing_off = [sc["scan_id"] for sc in scans if not sc.get("off_nii")]
    if missing_off:
        warnings.append(
            f"Edit-OFF spectra are missing or unreadable for {len(missing_off)} of {len(scans)} scan(s). "
            "Check PREPROC/<scan>/edit_0.nii.gz or use --preproc-dir. "
            f"Affected scans: {', '.join(missing_off[:5])}" + (" ..." if len(missing_off) > 5 else "")
        )
    return warnings


# -----------------------------------------------------------------------------
# Embedded Self-Contained HTML/JS Browser Viewer (Zero External Dependencies)
# -----------------------------------------------------------------------------

VIEWER_HTML = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>MEGA-PRESS FSL-MRS Quality Control</title>
<style>
  * { box-sizing: border-box; }
  html, body { margin: 0; height: 100%; font: 13px/1.45 -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; color: #1f2937; background: #f3f5f8; }
  #app { display: flex; flex-direction: column; height: 100%; }
  header { display: flex; align-items: center; gap: 10px; padding: 10px 14px; background: #1f3a5f; color: #fff; flex-wrap: wrap; }
  header h1 { margin: 0; font-size: 16px; font-weight: 700; letter-spacing: .2px; }
  header .sub { font-size: 11px; opacity: .82; }
  header .path { flex: 1; min-width: 180px; font-family: ui-monospace, SFMono-Regular, Consolas, monospace; font-size: 12px; background: rgba(255,255,255,.12); padding: 4px 8px; border-radius: 4px; overflow: hidden; text-overflow: ellipsis; white-space: nowrap; }
  header select, header button { font: inherit; padding: 5px 10px; border-radius: 4px; border: 1px solid rgba(255,255,255,.3); background: rgba(255,255,255,.15); color: #fff; cursor: pointer; font-weight: 600; }
  header select option { color: #111; }
  header button.primary { background: #2e9d4f; border-color: #248240; }
  header button:hover { filter: brightness(1.08); }
  #toast { font-size: 12px; background: #10b981; color: #fff; padding: 4px 10px; border-radius: 4px; display: none; }
  #grpDrawer { display: none; background: #fff; border-bottom: 2px solid #1f3a5f; padding: 10px 14px; box-shadow: 0 2px 6px rgba(0,0,0,.08); }
  #grpDrawer.open { display: block; }
  .grp-row { display: flex; gap: 8px; align-items: center; flex-wrap: wrap; margin-bottom: 6px; }
  .grp-row input { padding: 4px 8px; border: 1px solid #cbd5e1; border-radius: 4px; font: inherit; }
  .grp-chip { display: inline-flex; align-items: center; gap: 6px; background: #eef3fa; border: 1px solid #bfd1e8; border-radius: 14px; padding: 2px 10px; font-size: 12px; }
  .grp-chip button { border: none; background: transparent; color: #991b1b; cursor: pointer; font-weight: 700; padding: 0 2px; }
  main { flex: 1; display: flex; min-height: 0; }
  #left { width: 290px; min-width: 230px; background: #fff; border-right: 1px solid #dce2e8; display: flex; flex-direction: column; }
  #filters { padding: 8px; border-bottom: 1px solid #e5e9ef; display: flex; flex-direction: column; gap: 6px; }
  #filters input, #filters select { width: 100%; padding: 5px 8px; border: 1px solid #cbd5e1; border-radius: 4px; font: inherit; }
  #list { flex: 1; overflow-y: auto; }
  .item { padding: 8px 10px; border-bottom: 1px solid #eef1f5; cursor: pointer; display: flex; flex-direction: column; gap: 3px; }
  .item:hover { background: #f5f8fc; }
  .item.sel { background: #e8f0fe; border-left: 3px solid #1f3a5f; padding-left: 7px; }
  .item .sid { font-weight: 600; font-size: 12.5px; word-break: break-all; }
  .item .meta { display: flex; gap: 5px; flex-wrap: wrap; align-items: center; font-size: 11px; color: #64748b; }
  .pill { display: inline-block; padding: 1px 6px; border-radius: 10px; font-size: 10.5px; font-weight: 700; }
  .pill.Pass { background: #d9ead3; color: #274e13; }
  .pill.Fail { background: #f4cccc; color: #990000; }
  .pill.Outlier { background: #fce5cd; color: #b45f06; }
  .pill.Needs { background: #d9d2e9; color: #351c75; }
  .pill.Empty { background: #e2e8f0; color: #475569; }
  #center { flex: 1; display: flex; flex-direction: column; min-width: 0; }
  #tabs { display: flex; gap: 4px; padding: 8px 12px 0; background: #e9eef4; border-bottom: 1px solid #cfd8e3; }
  #tabs button { border: 1px solid transparent; border-bottom: none; background: transparent; padding: 7px 14px; font: inherit; font-weight: 600; color: #334155; cursor: pointer; border-radius: 6px 6px 0 0; }
  #tabs button.on { background: #fff; color: #1f3a5f; border-color: #cfd8e3; position: relative; top: 1px; }
  #stage { flex: 1; overflow: auto; background: #fff; padding: 14px; }
  #rail { width: 250px; min-width: 230px; background: #f8fafc; border-left: 1px solid #dce2e8; padding: 12px; display: flex; flex-direction: column; gap: 10px; overflow-y: auto; }
  .card { background: #fff; border: 1px solid #dde3ea; border-radius: 6px; padding: 9px; display: flex; flex-direction: column; gap: 6px; }
  .card h3 { margin: 0; font-size: 12px; text-transform: uppercase; letter-spacing: .4px; color: #475569; }
  .btnpair { display: flex; gap: 6px; }
  .btnpair button { flex: 1; padding: 7px; border-radius: 5px; border: 1px solid #cbd5e1; background: #fff; cursor: pointer; font-weight: 700; }
  .btnpair button.p.on { background: #2e9d4f; color: #fff; border-color: #248240; }
  .btnpair button.f.on { background: #d93636; color: #fff; border-color: #b42323; }
  .btnpair button.clr { flex: 0 0 32px; color: #64748b; }
  textarea { width: 100%; min-height: 62px; padding: 6px; border: 1px solid #cbd5e1; border-radius: 4px; font: inherit; resize: vertical; }
  .rulelist { display: flex; flex-direction: column; gap: 4px; font-size: 12px; }
  .rulerow { display: flex; justify-content: space-between; align-items: center; gap: 6px; }
  #stage.viewer-full { padding: 0; overflow: hidden; }
  .preproc-wrap, .fit-wrap { display: flex; flex-direction: column; height: 100%; min-height: 0; }
  .preproc-bar { padding: 4px 6px 0; flex: none; }
  .preproc-wrap:not(:has(.preproc-bar)) { padding-top: 6px; }
  .specgrid { flex: 1; min-height: 0; display: grid; grid-template-columns: 1.25fr 1fr; grid-template-rows: minmax(230px, 1fr) minmax(230px, 1fr); gap: 6px; padding: 6px; overflow: auto; }
  .specbox { border: 1px solid #e1e6ec; border-radius: 4px; min-height: 0; min-width: 0; position: relative; background: #fff; overflow: hidden; }
  .specbox.wide { grid-column: 1; grid-row: 1 / span 2; }
  .specbox:nth-child(2) { grid-column: 2; grid-row: 1; }
  .specbox:nth-child(3) { grid-column: 2; grid-row: 2; }
  canvas.spec { position: absolute; inset: 0; width: 100%; height: 100%; display: block; cursor: crosshair; touch-action: none; }
  .spectools { position: absolute; top: 3px; right: 4px; display: flex; gap: 2px; opacity: 0; transition: opacity .12s; z-index: 2; }
  .specbox:hover .spectools, .spectools:focus-within { opacity: 1; }
  .spectools button { font: 11px sans-serif; padding: 1px 5px; border: 1px solid #dce2e8; border-radius: 3px; background: rgba(255,255,255,.9); color: #64748b; cursor: pointer; }
  .spectip { display: none; position: absolute; z-index: 3; pointer-events: none; color: #fff; padding: 3px 6px; border-radius: 3px; font-size: 12px; white-space: nowrap; }
  .fit-toggle-bar { display: flex; align-items: center; gap: 8px; padding: 6px 10px; background: #fff; border-bottom: 1px solid #dde3ea; flex: none; }
  .fit-toggle-bar button { font: 12px -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; padding: 3px 8px; border: 1px solid #9aa8b8; background: #fff; color: #1d2733; cursor: pointer; border-radius: 0; }
  .fit-toggle-bar button:first-child { border-radius: 3px 0 0 3px; }
  .fit-toggle-bar button:last-child { border-radius: 0 3px 3px 0; }
  .fit-toggle-bar button + button { margin-left: -9px; }
  .fit-toggle-bar button:only-child { border-radius: 3px; }
  .fit-toggle-bar button.on { background: #1f3a5f; color: #fff; position: relative; z-index: 1; }
  iframe.fitrep { flex: 1; width: 100%; min-height: 0; border: 0; background: #fff; display: block; }
  .fit-fallback { flex: 1; overflow: auto; padding: 10px; }
  .fit-fallback img { max-width: 100%; height: auto; display: block; }
  .fitbar { display: flex; gap: 8px; align-items: center; margin-bottom: 10px; flex-wrap: wrap; }
  .fitbar button { padding: 5px 10px; border: 1px solid #cbd5e1; background: #f8fafc; border-radius: 4px; cursor: pointer; font-weight: 600; }
  .fitbar button.on { background: #1f3a5f; color: #fff; border-color: #1f3a5f; }
  .imggrid { display: grid; grid-template-columns: repeat(auto-fit, minmax(340px, 1fr)); gap: 12px; }
  .imgcard { border: 1px solid #dce2e8; border-radius: 6px; padding: 8px; background: #fff; }
  .imgcard img { width: 100%; height: auto; display: block; border-radius: 4px; }
  iframe.rep { width: 100%; height: 78vh; border: 1px solid #dce2e8; border-radius: 6px; background: #fff; }
  table { border-collapse: collapse; width: 100%; font-size: 12px; }
  th, td { border: 1px solid #dce2e8; padding: 5px 7px; text-align: left; white-space: nowrap; }
  th { background: #1f3a5f; color: #fff; position: sticky; top: 0; z-index: 1; }
  td.Pass { background: #d9ead3; color: #274e13; font-weight: 700; text-align: center; }
  td.Fail { background: #f4cccc; color: #990000; font-weight: 700; text-align: center; }
  td.Outlier { background: #fce5cd; color: #b45f06; font-weight: 700; text-align: center; }
  td.Needs { background: #d9d2e9; color: #351c75; font-weight: 700; text-align: center; }
  .summarybar { display: flex; gap: 10px; flex-wrap: wrap; margin-bottom: 12px; }
  .sbox { padding: 8px 12px; border-radius: 6px; border: 1px solid #dce2e8; background: #f8fafc; font-weight: 700; }
  .muted { color: #64748b; font-size: 12px; }
  label.autonext { display: flex; gap: 6px; align-items: center; font-size: 12px; color: #334155; cursor: pointer; }
  /* Metabolite QC styles */
  .r3a { margin: 8px 0 10px; padding: 8px 10px; border: 1px solid #cbd5e1; border-radius: 6px; background: #f8fafc; }
  .r3achips { display: flex; flex-wrap: wrap; gap: 6px; margin-top: 6px; }
  .r3chip { display: inline-flex; flex-direction: column; align-items: center; min-width: 66px; padding: 4px 7px; border-radius: 6px; cursor: pointer; font: inherit; font-size: 12px; border: 2px solid; }
  .r3chip.on { background: #e3f6e3; border-color: #2e8b2e; color: #185c18; }
  .r3chip.off { background: #fbe1e1; border-color: #c62828; color: #8b1a1a; text-decoration: line-through; }
  .r3chip .r3n { font-weight: 700; }
  .r3chip .r3v { font-size: 11px; padding: 0 4px; border-radius: 3px; }
  .r3chip .r3v.bad { background: #c62828; color: #fff; text-decoration: none; }
  .mruleleg { display: flex; flex-wrap: wrap; gap: 8px; margin: 6px 0 10px; font-size: 12px; }
  .rl-fail { background: #fdeaea; color: #9b1c1c; border: 1px solid #f5b7b1; border-radius: 4px; padding: 3px 8px; font-weight: 600; }
  .rl-outl { background: #fff0df; color: #9a4a00; border: 1px solid #f3c892; border-radius: 4px; padding: 3px 8px; font-weight: 600; }
  .rl-fullexcl { background: #c62828; color: #fff; border: 1px solid #9b1c1c; border-radius: 4px; padding: 3px 8px; font-weight: 600; }
  .rl-fullexcl-none { background: #f1f5f9; color: #475569; border: 1px solid #cbd5e1; border-radius: 4px; padding: 3px 8px; font-weight: 600; }
  .excl-btn { padding: 4px 10px; border-radius: 4px; border: 1px solid #94a3b8; background: #fff; color: #1f3a5f; font: inherit; font-size: 12px; font-weight: 700; cursor: pointer; }
  .excl-btn.on { background: #c62828; border-color: #9b1c1c; color: #fff; }
  tr.row-fullexcl td { background: #fff5f5; }
  tr.row-fullexcl td.sticky-col { background: #fde2e2; color: #9b1c1c; text-decoration: line-through; font-weight: 700; }
  td.sticky-col, th.sticky-col { position: sticky; left: 0; z-index: 2; }
  td.sticky-col { background: #fff; font-weight: 600; }
  th.sticky-col { z-index: 3; }
</style>
</head>
<body>
<div id="app">
  <header>
    <div>
      <h1>MEGA-PRESS FSL-MRS QC</h1>
      <div class="sub">Generic BIDS-friendly viewer &amp; exporter</div>
    </div>
    <div class="path" id="fitDirLbl"></div>
    <label style="font-size:12px;">Group by:
      <select id="groupBy">
        <option value="all">All scans together</option>
        <option value="custom">Custom groups</option>
        <option value="acq">BIDS acq-</option>
        <option value="ses">BIDS ses-</option>
        <option value="sub">BIDS sub-</option>
        <option value="task">BIDS task-</option>
        <option value="run">BIDS run-</option>
        <option value="folder">Parent folder</option>
      </select>
    </label>
    <button id="btnGroups">Custom Groups</button>
    <button id="btnRecompute">Recompute QC</button>
    <button id="btnExport" class="primary">Save &amp; Export (.xlsx / .csv)</button>
    <span id="toast"></span>
  </header>
  <div id="spectrumWarning" role="alert" style="display:none;background:#fff3cd;color:#713f12;border-bottom:1px solid #e0c36c;padding:8px 14px;font-weight:600;"></div>
  <div id="grpDrawer">
    <div class="grp-row">
      <strong>Custom group rules</strong>
      <span class="muted">(matches scan ID using wildcards like <code>*left*</code> or plain text like <code>left</code>; first matching rule wins)</span>
    </div>
    <div class="grp-row">
      <input id="grpName" placeholder="Group name (e.g. Left)" style="width:180px;">
      <input id="grpPat" placeholder="Pattern(s), comma-separated (e.g. *left*)" style="width:280px;">
      <button id="btnAddGrp" style="padding:5px 10px;border:1px solid #1f3a5f;background:#1f3a5f;color:#fff;border-radius:4px;cursor:pointer;font-weight:600;">Add group</button>
      <button id="btnClearGrp" style="padding:5px 10px;border:1px solid #cbd5e1;background:#fff;border-radius:4px;cursor:pointer;">Clear all</button>
      <button id="btnCloseGrp" style="margin-left:auto;padding:5px 10px;border:1px solid #cbd5e1;background:#fff;border-radius:4px;cursor:pointer;">Close</button>
    </div>
    <div id="grpList" class="grp-row" style="margin-bottom:0;"></div>
  </div>
  <main>
    <aside id="left">
      <div id="filters">
        <input id="q" placeholder="Filter scan ID, sub-, acq-, group...">
        <select id="show">
          <option value="all">All scans</option>
          <option value="unrated">Unrated (Preproc or Fit)</option>
          <option value="Fail">Final: Fail</option>
          <option value="Needs attention">Final: Needs attention</option>
          <option value="Outlier">Final: Outlier</option>
          <option value="Pass">Final: Pass</option>
        </select>
      </div>
      <div id="list"></div>
    </aside>
    <section id="center">
      <div id="tabs">
        <button data-tab="preproc" class="on">Preproc</button>
        <button data-tab="fit">Fit</button>
        <button data-tab="metrics">QC Metrics</button>
        <button data-tab="metabs">Quantify Metabolites</button>
      </div>
      <div id="stage">Loading dataset...</div>
    </section>
    <aside id="rail">
      <div class="card">
        <h3>Selected scan</h3>
        <div id="railId" style="font-weight:700;word-break:break-all;">None</div>
        <div id="railMeta" class="muted"></div>
        <div id="railFinal"></div>
      </div>
      <label class="autonext"><input type="checkbox" id="autoNext"> Auto-next after rating</label>
      <div class="card">
        <h3>QC_preproc (Visual)</h3>
        <div class="btnpair">
          <button class="p" id="prePass">Pass</button>
          <button class="f" id="preFail">Fail</button>
          <button class="clr" id="preClr">&times;</button>
        </div>
      </div>
      <div class="card">
        <h3>QC_FIT (Visual)</h3>
        <div class="btnpair">
          <button class="p" id="fitPass">Pass</button>
          <button class="f" id="fitFail">Fail</button>
          <button class="clr" id="fitClr">&times;</button>
        </div>
      </div>
      <div class="card">
        <h3>Manual override</h3>
        <select id="manualOverride" style="padding:5px;border:1px solid #cbd5e1;border-radius:4px;">
          <option value="">(Use automatic decision)</option>
          <option value="Pass">Pass</option>
          <option value="Outlier">Outlier</option>
          <option value="Needs attention">Needs attention</option>
          <option value="Fail">Fail</option>
        </select>
      </div>
      <div class="card">
        <h3>Notes</h3>
        <textarea id="notes" placeholder="Per-scan notes..."></textarea>
      </div>
      <div class="card">
        <h3>Automatic rules</h3>
        <div class="rulelist" id="railRules"></div>
      </div>
    </aside>
  </main>
</div>
<script>
var STATE = null;
var SELECTED = null;
var TAB = "preproc";
var FIT_VIEW = "diff";
var METAB_KIND = "diff";
var METAB_FILTER = "all";
var METAB_QUERY = "";
var NOTE_TIMER = null;

function esc(s) {
  return String(s == null ? "" : s).replace(/&/g,"&amp;").replace(/</g,"&lt;").replace(/>/g,"&gt;").replace(/"/g,"&quot;");
}
function toast(msg) {
  var t = document.getElementById("toast");
  t.textContent = msg; t.style.display = "inline-block";
  clearTimeout(t._tm); t._tm = setTimeout(function(){ t.style.display = "none"; }, 2600);
}
function pillCls(v) {
  if (v === "Pass") return "Pass";
  if (v === "Fail") return "Fail";
  if (v === "Outlier") return "Outlier";
  if (v === "Needs attention") return "Needs";
  return "Empty";
}
function fmt(v, d) { return (v == null || isNaN(v)) ? "-" : Number(v).toFixed(d); }

function loadData(groupBy) {
  var q = groupBy ? ("?group_by=" + encodeURIComponent(groupBy)) : "";
  return fetch("/api/data" + q).then(function(r){ return r.json(); }).then(function(data) {
    STATE = data;
    document.getElementById("fitDirLbl").textContent = data.fit_dir;
    document.getElementById("groupBy").value = data.group_by;
    if (!SELECTED && data.results.length) SELECTED = data.results[0].scan_id;
    var hashTab = (location.hash || "").replace("#", "");
    if (["preproc","fit","metrics","metabs"].indexOf(hashTab) >= 0) {
      TAB = hashTab;
      document.querySelectorAll("#tabs button").forEach(function(x){ x.classList.toggle("on", x.dataset.tab === TAB); });
    }
    renderGroupsDrawer();
    renderList(); renderRail(); renderStage();
  });
}

function renderGroupsDrawer() {
  if (!STATE) return;
  var rules = STATE.custom_groups || [];
  var counts = {};
  (STATE.results || []).forEach(function(r) {
    var g = r.group || "(unassigned)";
    counts[g] = (counts[g] || 0) + 1;
  });
  var html = "";
  if (!rules.length) {
    html = "<span class='muted'>No custom group rules yet. Add one above to group scans by name pattern.</span>";
  } else {
    html = rules.map(function(ru, i) {
      var n = counts[ru.name] || 0;
      return "<span class='grp-chip'><strong>" + esc(ru.name) + "</strong>: <code>" + esc((ru.patterns || []).join(", ")) + "</code> (" + n + " scans) <button data-rm-grp='" + i + "' title='Remove'>&times;</button></span>";
    }).join("");
    if (STATE.group_by === "custom" && counts["(unassigned)"]) {
      html += "<span class='muted'>Unassigned: " + counts["(unassigned)"] + " scan(s)</span>";
    }
  }
  var el = document.getElementById("grpList");
  el.innerHTML = html;
  el.querySelectorAll("[data-rm-grp]").forEach(function(btn) {
    btn.onclick = function() {
      var idx = Number(btn.dataset.rmGrp);
      var next = (STATE.custom_groups || []).filter(function(_, i){ return i !== idx; });
      saveCustomGroups(next, next.length ? "custom" : "all");
    };
  });
}

function saveCustomGroups(rules, groupBy) {
  return fetch("/api/groups", {
    method: "POST",
    headers: {"Content-Type": "application/json"},
    body: JSON.stringify({custom_groups: rules, group_by: groupBy})
  }).then(function(r){ return r.json(); }).then(function(data) {
    STATE.group_by = data.group_by;
    STATE.custom_groups = data.custom_groups;
    STATE.results = data.results;
    STATE.group_stats = data.group_stats;
    STATE.metab_sets = data.metab_sets;
    document.getElementById("groupBy").value = data.group_by;
    renderGroupsDrawer(); renderList(); renderRail(); renderStage();
    toast("Groups updated");
  });
}

function filteredResults() {
  var q = document.getElementById("q").value.trim().toLowerCase();
  var sh = document.getElementById("show").value;
  return STATE.results.filter(function(r) {
    if (q && r.scan_id.toLowerCase().indexOf(q) < 0 && (r.group || "").toLowerCase().indexOf(q) < 0) return false;
    if (sh === "unrated") return !r.QC_preproc || !r.QC_FIT;
    if (sh !== "all") return r.final_decision === sh;
    return true;
  });
}

function renderList() {
  var el = document.getElementById("list");
  var rows = filteredResults();
  el.innerHTML = rows.map(function(r) {
    var sel = r.scan_id === SELECTED ? " sel" : "";
    var fd = r.final_decision || "Unrated";
    var pre = r.QC_preproc ? "<span class='pill " + pillCls(r.QC_preproc) + "'>Pre:" + r.QC_preproc[0] + "</span>" : "";
    var fit = r.QC_FIT ? "<span class='pill " + pillCls(r.QC_FIT) + "'>Fit:" + r.QC_FIT[0] + "</span>" : "";
    return "<div class='item" + sel + "' data-id='" + esc(r.scan_id) + "'>" +
      "<div class='sid'>" + esc(r.scan_id) + "</div>" +
      "<div class='meta'><span>" + esc(r.group || "(unassigned)") + "</span><span class='pill " + pillCls(r.final_decision) + "'>" + esc(fd) + "</span>" + pre + fit + "</div></div>";
  }).join("") || "<div class='muted' style='padding:12px;'>No scans match filter.</div>";
  el.querySelectorAll(".item").forEach(function(node) {
    node.onclick = function() { SELECTED = node.dataset.id; renderList(); renderRail(); renderStage(); };
  });
}

function currentResult() { return STATE ? STATE.results.find(function(r){ return r.scan_id === SELECTED; }) : null; }
function currentScan() { return STATE ? STATE.scans.find(function(s){ return s.scan_id === SELECTED; }) : null; }

function renderRail() {
  var r = currentResult();
  if (!r) return;
  document.getElementById("railId").textContent = r.scan_id;
  document.getElementById("railMeta").textContent = "Group: " + (r.group || "(unassigned)") + " | SNR: " + fmt(r.NAA_SNR, 1) + " | FWHM: " + fmt(r.NAA_FWHM_Hz, 2) + " Hz | r: " + fmt(r.diff_corr_r, 3);
  document.getElementById("railFinal").innerHTML = "<span class='pill " + pillCls(r.final_decision) + "'>Auto: " + esc(r.final_decision || "Unrated") + "</span>" +
    (r.final_decision_manual ? " <span class='pill " + pillCls(r.final_decision_manual) + "'>Manual: " + esc(r.final_decision_manual) + "</span>" : "");
  document.getElementById("prePass").classList.toggle("on", r.QC_preproc === "Pass");
  document.getElementById("preFail").classList.toggle("on", r.QC_preproc === "Fail");
  document.getElementById("fitPass").classList.toggle("on", r.QC_FIT === "Pass");
  document.getElementById("fitFail").classList.toggle("on", r.QC_FIT === "Fail");
  document.getElementById("manualOverride").value = r.final_decision_manual || "";
  if (document.activeElement !== document.getElementById("notes")) document.getElementById("notes").value = r.notes || "";
  document.getElementById("railRules").innerHTML = STATE.criteria.map(function(c) {
    var v = r.flags[c.id] || "";
    var cls = (v === "Fail" && c.outlier) ? "Outlier" : pillCls(v);
    return "<div class='rulerow'><span title='" + esc(c.text) + "'>" + esc(c.header) + "</span><span class='pill " + cls + "'>" + esc(v || "-") + "</span></div>";
  }).join("");
}

function saveRating(patch, advance) {
  if (!SELECTED) return;
  patch.scan_id = SELECTED;
  fetch("/api/rate", {
    method: "POST",
    headers: {"Content-Type": "application/json"},
    body: JSON.stringify(patch)
  }).then(function(r){ return r.json(); }).then(function(res) {
    STATE.results = res.results;
    STATE.group_stats = res.group_stats;
    STATE.metab_sets = res.metab_sets;
    if (advance && document.getElementById("autoNext").checked) {
      var rows = filteredResults();
      var idx = rows.findIndex(function(x){ return x.scan_id === SELECTED; });
      if (idx >= 0 && idx + 1 < rows.length) SELECTED = rows[idx + 1].scan_id;
    }
    renderList(); renderRail();
    if (TAB === "metrics" || TAB === "metabs") renderStage();
    toast("Saved");
  });
}

var SPECTRUM_OBSERVERS = [];
var SPECTRUM_MARKS = {
  diff: [[3.75, "Glx 3.75"], [3.2, "3.2"], [3.0, "GABA+ 3.0"], [2.0, "NAA 2.0"]],
  off: [[3.75, "Glx"], [3.2, "Cho"], [3.027, "Cr"], [2.01, "NAA"], [1.5, "lipid"]]
};

function drawSpectrum(canvas, data, color, opts) {
  var pane = canvas.parentNode;
  var ppm = data && data.ppm ? data.ppm : [];
  var y = data && data.y ? data.y : [];
  var lo = opts.lo, hi = opts.hi;
  var initial = null, view = null;
  if (ppm.length) {
    var mn = Math.min.apply(null, y), mx = Math.max.apply(null, y), pad = 0.08 * (mx - mn || 1);
    initial = {hi: hi, lo: lo, top: mx + pad, bottom: mn - pad};
    view = Object.assign({}, initial);
  }
  var L = 14, R = 14, T = 62, B = 40;
  var tools = document.createElement("div"), tip = document.createElement("div");
  tools.className = "spectools"; tip.className = "spectip";
  tools.innerHTML = "<button type='button' data-a='save' title='Save PNG'>Save PNG</button><button type='button' data-a='reset' title='Reset zoom (or double-click)'>Reset</button>";
  pane.appendChild(tools); pane.appendChild(tip);
  var hover = null, drag = null;

  function dims() {
    var w = pane.clientWidth || 500, h = pane.clientHeight || 300;
    return {w: w, h: h, pw: Math.max(1, w - L - R), ph: Math.max(1, h - T - B)};
  }
  function draw() {
    if (!canvas.isConnected) return;
    var z = dims(), w = z.w, h = z.h, pw = z.pw, ph = z.ph;
    var dpr = window.devicePixelRatio || 1;
    canvas.width = Math.round(w * dpr); canvas.height = Math.round(h * dpr);
    var ctx = canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.fillStyle = "#fff"; ctx.fillRect(0, 0, w, h);
    ctx.fillStyle = "#444"; ctx.font = "12px -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, Arial, sans-serif";
    ctx.textAlign = "left"; ctx.textBaseline = "middle";
    var titleX = Math.max(10, w * 0.01);
    var avail = w - titleX - 8;
    var titleWidth = ctx.measureText(opts.title).width;
    if (titleWidth > avail) {
      var fontSize = Math.max(9, 12 * avail / titleWidth);
      ctx.font = fontSize.toFixed(1) + "px -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, Arial, sans-serif";
      ctx.fillText(opts.title, titleX, Math.max(15, h * 0.03 + 3), avail);
    } else ctx.fillText(opts.title, titleX, Math.max(15, h * 0.03 + 3));
    ctx.textBaseline = "alphabetic";
    if (!view) {
      ctx.fillStyle = "#667"; ctx.textAlign = "center"; ctx.font = "13px sans-serif";
      ctx.fillText("Spectrum not available", w / 2, h / 2); return;
    }
    var sx = function(p){ return L + (view.hi - p) / (view.hi - view.lo) * pw; };
    var sy = function(v){ return T + (view.top - v) / (view.top - view.bottom) * ph; };

    ctx.save(); ctx.beginPath(); ctx.rect(L, T, pw, ph); ctx.clip();
    ctx.strokeStyle = "#888"; ctx.lineWidth = 1; ctx.setLineDash([1, 2]);
    opts.marks.forEach(function(m) {
      if (m[0] > view.lo && m[0] < view.hi) {
        var x = Math.round(sx(m[0])) + 0.5;
        ctx.beginPath(); ctx.moveTo(x, T); ctx.lineTo(x, T + ph); ctx.stroke();
      }
    });
    if (0 >= view.bottom && 0 <= view.top) {
      ctx.setLineDash([]); ctx.strokeStyle = "#bbb";
      var zy = Math.round(sy(0)) + 0.5;
      ctx.beginPath(); ctx.moveTo(L, zy); ctx.lineTo(L + pw, zy); ctx.stroke();
    }
    ctx.setLineDash([]); ctx.strokeStyle = color; ctx.lineWidth = 1.3; ctx.lineJoin = "round";
    ctx.beginPath();
    for (var i = 0; i < ppm.length; i++) {
      if (i === 0) ctx.moveTo(sx(ppm[i]), sy(y[i])); else ctx.lineTo(sx(ppm[i]), sy(y[i]));
    }
    ctx.stroke();
    if (drag) {
      var sel = selection(drag);
      if (sel) {
        ctx.fillStyle = "rgba(100,149,237,0.18)"; ctx.strokeStyle = "rgba(80,110,170,0.7)";
        ctx.fillRect(Math.min(sel.x0, sel.x1), Math.min(sel.y0, sel.y1), Math.abs(sel.x1-sel.x0), Math.abs(sel.y1-sel.y0));
        ctx.strokeRect(Math.min(sel.x0, sel.x1), Math.min(sel.y0, sel.y1), Math.abs(sel.x1-sel.x0), Math.abs(sel.y1-sel.y0));
      }
    }
    if (hover !== null) {
      ctx.fillStyle = color; ctx.strokeStyle = "#fff"; ctx.lineWidth = 1;
      ctx.beginPath(); ctx.arc(sx(ppm[hover]), sy(y[hover]), 3.5, 0, 2 * Math.PI); ctx.fill(); ctx.stroke();
    }
    ctx.restore();

    ctx.fillStyle = "#555"; ctx.font = "10px -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, Arial, sans-serif";
    ctx.textAlign = "center";
    var labels = opts.marks.filter(function(m){return m[0] > view.lo && m[0] < view.hi;})
      .map(function(m){return {text:m[1], x:sx(m[0]), width:ctx.measureText(m[1]).width};})
      .sort(function(a,b){return a.x-b.x;});
    for (var j=1;j<labels.length;j++) {
      var prev=labels[j-1], cur=labels[j];
      var gap=(prev.width+cur.width)/2+4;
      if(cur.x-prev.x<gap){
        var mid=(cur.x+prev.x)/2;
        prev.x=mid-gap/2;cur.x=mid+gap/2;
      }
    }
    labels.forEach(function(m){ctx.fillText(m.text,m.x,T-8);});

    var span = view.hi - view.lo;
    var rawStep = span / Math.max(2, Math.floor(pw / 45));
    var mag = Math.pow(10, Math.floor(Math.log10(rawStep)));
    var norm = rawStep / mag;
    var step = (norm <= 1 ? 1 : norm <= 2 ? 2 : norm <= 5 ? 5 : 10) * mag;
    ctx.fillStyle = "#444"; ctx.font = "12px -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, Arial, sans-serif";
    for (var k = Math.ceil((view.lo - 1e-10) / step); k * step <= view.hi + 1e-10; k++) {
      var p = k * step, x = sx(p);
      ctx.fillText(String(Number(p.toFixed(6))), x, T + ph + 16);
    }
    ctx.font = "13px -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, Arial, sans-serif";
    ctx.fillText("ppm", L + pw / 2, h - 6);
  }

  function pos(e) {
    var r = canvas.getBoundingClientRect();
    return {x: e.clientX - r.left, y: e.clientY - r.top};
  }
  function clamp(v, a, b) { return Math.max(a, Math.min(b, v)); }
  function selection(d) {
    var z = dims();
    var x1 = clamp(d.x1, L, L+z.pw), y1 = clamp(d.y1, T, T+z.ph);
    var wholeY = Math.abs(y1 - d.y0) < 8;
    return {x0:d.x0, x1:x1, y0:wholeY ? T : d.y0, y1:wholeY ? T+z.ph : y1};
  }
  function reset() { if (initial) view = Object.assign({}, initial); hover = null; tip.style.display = "none"; draw(); }
  tools.querySelector("[data-a=reset]").onclick = reset;
  tools.querySelector("[data-a=save]").onclick = function() {
    hover = null; tip.style.display = "none"; draw();
    canvas.toBlob(function(blob) {
      if (!blob) return;
      var a = document.createElement("a"), u = URL.createObjectURL(blob);
      a.href = u; a.download = opts.filename; document.body.appendChild(a); a.click(); a.remove();
      setTimeout(function(){ URL.revokeObjectURL(u); }, 1000);
    }, "image/png");
  };
  canvas.ondblclick = reset;
  canvas.onpointerdown = function(e) {
    if (!view || e.button !== 0) return;
    var p = pos(e), z = dims();
    if (p.x < L || p.x > L+z.pw || p.y < T || p.y > T+z.ph) return;
    drag = {x0:p.x, y0:p.y, x1:p.x, y1:p.y};
    canvas.setPointerCapture(e.pointerId);
    hover = null; tip.style.display = "none"; e.preventDefault();
  };
  canvas.onpointermove = function(e) {
    if (!view) return;
    var p = pos(e), z = dims();
    if (drag) { drag.x1 = p.x; drag.y1 = p.y; draw(); return; }
    if (p.x < L || p.x > L+z.pw || p.y < T || p.y > T+z.ph) {
      hover = null; tip.style.display = "none"; draw(); return;
    }
    var best = -1, dist = Infinity;
    var sx = function(q){ return L + (view.hi-q)/(view.hi-view.lo)*z.pw; };
    var sy = function(v){ return T + (view.top-v)/(view.top-view.bottom)*z.ph; };
    for (var i=0; i<ppm.length; i++) {
      if (ppm[i] < view.lo || ppm[i] > view.hi || y[i] < view.bottom || y[i] > view.top) continue;
      var dx = sx(ppm[i])-p.x, dy = sy(y[i])-p.y, d = dx*dx + dy*dy;
      if (d < dist) { dist=d; best=i; }
    }
    hover = best >= 0 ? best : null;
    if (hover !== null) {
      tip.textContent = ppm[hover].toFixed(3) + " ppm";
      tip.style.background = color; tip.style.display = "block";
      tip.style.left = clamp(sx(ppm[hover]) + 10, 4, Math.max(4, z.w - 95)) + "px";
      tip.style.top = clamp(sy(y[hover]) - 28, 4, z.h - 28) + "px";
    } else tip.style.display = "none";
    draw();
  };
  canvas.onpointerup = function(e) {
    if (!drag) return;
    var p=pos(e); drag.x1=p.x; drag.y1=p.y;
    var s=selection(drag), z=dims(); drag=null;
    if (Math.abs(s.x1-s.x0) >= 5) {
      var xp=function(x){return view.hi-(x-L)/z.pw*(view.hi-view.lo);};
      var yp=function(yy){return view.top-(yy-T)/z.ph*(view.top-view.bottom);};
      view={hi:xp(Math.min(s.x0,s.x1)),lo:xp(Math.max(s.x0,s.x1)),top:yp(Math.min(s.y0,s.y1)),bottom:yp(Math.max(s.y0,s.y1))};
    }
    hover=null; draw();
  };
  canvas.onpointercancel=function(){drag=null;draw();};
  canvas.onpointerleave=function(){if(!drag){hover=null;tip.style.display="none";draw();}};
  if (window.ResizeObserver) {
    var ro=new ResizeObserver(draw); ro.observe(pane); SPECTRUM_OBSERVERS.push(ro);
  }
  draw();
}


function updateMetabChoice(payload) {
  return fetch("/api/metabs", {
    method: "POST",
    headers: {"Content-Type": "application/json"},
    body: JSON.stringify(payload)
  }).then(function(r){ return r.json(); }).then(function(res) {
    STATE.metab_sets = res.metab_sets;
    renderStage();
  });
}

function isCombM(n) { return n.indexOf("+") >= 0 || ["tNAA","tCr","tCho","Glx","GABA"].indexOf(n) >= 0; }
function isMmM(n) { return /^(?:MM\d|Lip\d)/i.test(n); }
function filterMetabsList(list) {
  var out = list.slice();
  if (METAB_FILTER === "combined") out = out.filter(isCombM);
  else if (METAB_FILTER === "individual") out = out.filter(function(n){ return !isCombM(n) && !isMmM(n); });
  else if (METAB_FILTER === "nomm") out = out.filter(function(n){ return !isMmM(n); });
  var q = METAB_QUERY.trim().toLowerCase();
  if (q) {
    var toks = q.split(/[\s,;]+/).filter(Boolean);
    if (toks.length) out = out.filter(function(n){ return toks.some(function(t){ return n.toLowerCase().indexOf(t) >= 0; }); });
  }
  return out;
}

function renderMetabsTab(st) {
  var msets = STATE.metab_sets || {};
  var ms = msets[METAB_KIND] || msets.diff || msets.off;
  if (!ms || !ms.metabs || !ms.metabs.length) {
    st.innerHTML = "<p class='muted'>No concentrations.csv files found for metabolite QC.</p>";
    return;
  }
  METAB_KIND = ms.kind;
  var ref = ms.ref_name || "ref";
  var exclSet = {};
  (ms.excluded || []).forEach(function(m){ exclSet[m] = true; });
  var shown = filterMetabsList(ms.metabs).filter(function(m){ return !exclSet[m]; });

  var h = "<div class='fitbar'>" +
    "<button class='" + (METAB_KIND === "diff" ? "on" : "") + "' data-mk='diff'>DIFF spectrum</button>" +
    "<button class='" + (METAB_KIND === "off" ? "on" : "") + "' data-mk='off'>OFF spectrum</button>" +
    "<select id='mFiltMode' style='padding:4px 8px;border:1px solid #cbd5e1;border-radius:4px;'>" +
      "<option value='all'" + (METAB_FILTER==="all"?" selected":"") + ">All metabolites</option>" +
      "<option value='combined'" + (METAB_FILTER==="combined"?" selected":"") + ">Combined only</option>" +
      "<option value='individual'" + (METAB_FILTER==="individual"?" selected":"") + ">Individual only</option>" +
      "<option value='nomm'" + (METAB_FILTER==="nomm"?" selected":"") + ">Exclude MM/Lip</option>" +
    "</select>" +
    "<input id='mFiltQ' value='" + esc(METAB_QUERY) + "' placeholder='Filter metabolite...' style='padding:4px 8px;border:1px solid #cbd5e1;border-radius:4px;width:160px;'>" +
    "<button class='excl-btn" + (ms.exclude_failed ? " on" : "") + "' id='btnExclFail'>Exclude failed scans: " + (ms.exclude_failed ? "ON" : "OFF") + " (" + ms.failed_scans.length + ")</button>" +
    "<span class='muted'>Ref: <strong>" + esc(ref) + "</strong> &middot; " + ms.kept_metabs.length + "/" + ms.metabs.length + " kept &middot; " + ms.n_stats + " scans in stats</span>" +
  "</div>";

  h += "<div class='r3a'><div><strong>R3_a</strong> &middot; Cohort mean %CRLB &le; " + esc(ms.r3a_max) + "% <span class='muted'>(click a metabolite to exclude/restore it from reporting; red badge = fails R3_a)</span></div><div class='r3achips'>";
  ms.metabs.forEach(function(m) {
    var x = ms.r3a[m];
    var off = !!exclSet[m];
    var bad = x.mean != null && x.mean > ms.r3a_max;
    h += "<button type='button' class='r3chip " + (off ? "off" : "on") + "' data-toggle-m='" + esc(m) + "' title='" + esc(m + ": mean %CRLB " + (x.mean != null ? x.mean.toFixed(1) + "%" : "n/a") + " over " + x.n + " scans") + "'>" +
      "<span class='r3n'>" + esc(m) + "</span><span class='r3v" + (bad ? " bad" : "") + "'>" + (x.mean != null ? x.mean.toFixed(1) + "%" : "n/a") + "</span></button>";
  });
  h += "</div></div>";

  var fullPill = ms.fully_excluded_scans.length
    ? "<span class='rl-fullexcl'>Full exclusion (all " + ms.kept_metabs.length + " kept R3_b Fail): " + ms.fully_excluded_scans.length + " scan(s) (" + esc(ms.fully_excluded_scans.join(", ")) + ")</span>"
    : "<span class='rl-fullexcl-none'>Full exclusion (all " + ms.kept_metabs.length + " kept R3_b Fail): 0 scans</span>";
  h += "<div class='mruleleg'>" +
    "<span class='rl-fail'>R3_b (fail): CRLB (% of " + esc(ref) + ") &le; median + " + esc(ms.r3b_mad) + " MAD</span>" +
    "<span class='rl-outl'>R4_a (outlier): mmol/kg &amp; /tCr within median &plusmn; " + esc(ms.r4a_mad) + " MAD</span>" +
    fullPill + "</div>";

  if (!shown.length) {
    h += "<p class='muted'>No metabolites match the current filter.</p>";
    st.innerHTML = h;
  } else {
    var activeRows = ms.rows.filter(function(r){ return !r.is_earlier_excl; });
    var th = "<tr><th class='sticky-col'>scan_id</th><th>Status (R3_b/" + ms.kept_metabs.length + ")</th>";
    shown.forEach(function(m) {
      th += "<th>" + esc(m) + " (/" + esc(ref) + ")</th><th>" + esc(m) + " (mmol/kg)</th><th>" + esc(m) + " (/tCr)</th>" +
        "<th>" + esc(m) + " CRLB (mmol/kg)</th><th>" + esc(m) + " CRLB (% ref)</th><th>" + esc(m) + " R3_b</th><th>" + esc(m) + " R4_a</th>";
    });
    th += "</tr>";
    var tb = activeRows.map(function(r) {
      var cls = r.is_full_excl ? " class='row-fullexcl'" : "";
      var stCls = r.is_full_excl ? "Fail" : (r.r3b_n_fail > 0 ? "Outlier" : "Pass");
      var row = "<tr" + cls + "><td class='sticky-col'><a href='#' data-sel='" + esc(r.scan_id) + "' style='color:inherit;text-decoration:none;'>" + esc(r.scan_id) + "</a></td>" +
        "<td class='" + stCls + "'>" + esc(r.metab_qc_status) + (r.r3b_fails_kept ? " (" + esc(r.r3b_fails_kept) + ")" : "") + "</td>";
      shown.forEach(function(m) {
        var mc = r.metabs[m] || {};
        row += "<td>" + fmt(mc.internal, 3) + "</td><td>" + fmt(mc.mmol_kg, 3) + "</td><td>" + fmt(mc.per_cr, 3) + "</td>" +
          "<td>" + fmt(mc.crlb_mmol_kg, 3) + "</td><td>" + fmt(mc.crlb_pct_ref, 2) + "</td>" +
          "<td class='" + pillCls(mc.r3b) + "'>" + esc(mc.r3b || "-") + "</td>" +
          "<td class='" + pillCls(mc.r4a) + "'>" + esc(mc.r4a || "-") + "</td>";
      });
      return row + "</tr>";
    }).join("");
    st.innerHTML = h + "<div style='overflow:auto;max-height:58vh;'><table><thead>" + th + "</thead><tbody>" + tb + "</tbody></table></div>";
  }

  st.querySelectorAll("[data-mk]").forEach(function(b){ b.onclick = function(){ METAB_KIND = b.dataset.mk; renderStage(); }; });
  var fm = document.getElementById("mFiltMode"); if (fm) fm.onchange = function(){ METAB_FILTER = fm.value; renderStage(); };
  var fq = document.getElementById("mFiltQ");
  if (fq) fq.oninput = function(){
    var pos = fq.selectionStart; METAB_QUERY = fq.value; renderStage();
    var el2 = document.getElementById("mFiltQ"); if (el2) { el2.focus(); try { el2.setSelectionRange(pos, pos); } catch(e){} }
  };
  var ef = document.getElementById("btnExclFail");
  if (ef) ef.onclick = function(){ updateMetabChoice({exclude_failed: !ms.exclude_failed}); };
  st.querySelectorAll("[data-toggle-m]").forEach(function(b){
    b.onclick = function(){
      var m = b.dataset.toggleM;
      var cur = (ms.excluded || []).slice();
      var idx = cur.indexOf(m);
      if (idx >= 0) cur.splice(idx, 1); else cur.push(m);
      updateMetabChoice({kind: ms.kind, excluded: cur});
    };
  });
  st.querySelectorAll("[data-sel]").forEach(function(a){
    a.onclick = function(e){ e.preventDefault(); SELECTED = a.dataset.sel; TAB = "preproc";
      document.querySelectorAll("#tabs button").forEach(function(x){ x.classList.toggle("on", x.dataset.tab === "preproc"); });
      renderList(); renderRail(); renderStage();
    };
  });
}

function renderStage() {
  var st = document.getElementById("stage");
  var sc = currentScan();
  if (!STATE) return;
  SPECTRUM_OBSERVERS.forEach(function(o){ o.disconnect(); });
  SPECTRUM_OBSERVERS = [];
  st.classList.toggle("viewer-full", !!sc && (TAB === "preproc" || TAB === "fit"));
  var warnEl = document.getElementById("spectrumWarning");
  var warnings = STATE.warnings || [];
  warnEl.style.display = warnings.length ? "block" : "none";
  warnEl.innerHTML = warnings.map(function(w){ return "<div>Warning: " + esc(w) + "</div>"; }).join("");
  if (TAB === "preproc") {
    if (!sc) { st.innerHTML = "No scan selected."; return; }
    var mergedBtn = sc.merged_report ? "<div class='preproc-bar'><button id='openMerged' style='padding:3px 8px;border:1px solid #cbd5e1;border-radius:3px;background:#fff;cursor:pointer;font-size:12px;'>Open mergedReports.html</button></div>" : "";
    st.innerHTML = "<div class='preproc-wrap'>" + mergedBtn + "<div id='preprocError' style='display:none;margin:6px;padding:8px;background:#fff3cd;color:#713f12;border-radius:4px;'></div><div class='specgrid'>" +
      "<div class='specbox wide'><canvas class='spec' id='cZoom'></canvas></div>" +
      "<div class='specbox'><canvas class='spec' id='cFull'></canvas></div>" +
      "<div class='specbox'><canvas class='spec' id='cOff'></canvas></div></div></div>";
    if (sc.merged_report) {
      document.getElementById("openMerged").onclick = function() {
        window.open("/api/file?scan=" + encodeURIComponent(sc.scan_id) + "&kind=merged_report", "_blank");
      };
    }
    var errBox = document.getElementById("preprocError");
    var zCanvas = document.getElementById("cZoom"), fCanvas = document.getElementById("cFull"), oCanvas = document.getElementById("cOff");
    function showSpectra(sp) {
      if (!zCanvas.isConnected) return;
      var panels = sp.panels || {};
      var ents = sc.entities || {};
      var label = Object.keys(ents).map(function(k){ return k + "-" + ents[k]; }).join("  ") || sc.scan_id;
      var lb = STATE.plot_lb_hz;
      var lbTxt = lb ? "LB " + lb + " Hz" : "no apodisation";
      var offLb = sp.off_lb_hz || 0;
      var offTxt = offLb ? "LB " + offLb + " Hz" : "no extra LB";
      var offName = sc.off_nii ? String(sc.off_nii).split(/[\\/]/).pop().replace(/\.nii(\.gz)?$/i, "") : "edit_0";
      var safeId = sc.scan_id.replace(/[^A-Za-z0-9_.-]/g, "_");
      drawSpectrum(zCanvas, panels.diff_zoom, "#1f5fbf", {lo:2.6, hi:4.2, marks:SPECTRUM_MARKS.diff, title:label + " - difference (ON-OFF), " + lbTxt + ", 2.6-4.2 ppm", filename:safeId + "_diff_zoom.png"});
      drawSpectrum(fCanvas, panels.diff_full, "#1f5fbf", {lo:1.8, hi:4.2, marks:SPECTRUM_MARKS.diff, title:"difference (ON-OFF), " + lbTxt + ", 1.8-4.2 ppm", filename:safeId + "_diff_full.png"});
      drawSpectrum(oCanvas, panels.off, "#a33", {lo:0.5, hi:4.2, marks:SPECTRUM_MARKS.off, title:"OFF spectrum (" + offName + "), " + offTxt + ", 0.5-4.2 ppm", filename:safeId + "_off.png"});
      var msgs = [];
      if (sp.error) msgs.push("Could not load spectra: " + sp.error);
      if (sp.diff_error) msgs.push("Difference spectrum: " + sp.diff_error);
      if (sp.off_error) msgs.push("Edit-OFF spectrum: " + sp.off_error);
      if (msgs.length) {
        if (sp.error || sp.diff_error) msgs.push("R1 (correlation) and R2 (NAA SNR and linewidth) depend on the difference spectrum. Check the preprocessing folder.");
        errBox.style.display = "block";
        errBox.innerHTML = "<strong>Warning:</strong> " + msgs.map(esc).join("<br>");
      }
    }
    fetch("/api/spectra?scan=" + encodeURIComponent(sc.scan_id)).then(function(r){
      if (!r.ok) throw new Error("HTTP " + r.status);
      return r.json();
    }).then(showSpectra).catch(function(e){ showSpectra({error: String(e.message || e)}); });
  } else if (TAB === "fit") {
    if (!sc) { st.innerHTML = "No scan selected."; return; }
    var variants = ["diff", "off"].filter(function(v){ return sc[v + "_report"] || sc[v + "_png"] || sc[v + "_dir"]; });
    var fv = variants.indexOf(FIT_VIEW) >= 0 ? FIT_VIEW : variants[0];
    var fitBar = "<div class='fit-toggle-bar'>" + variants.map(function(v){
      return "<button type='button' class='" + (v === fv ? "on" : "") + "' data-fv='" + v + "'>" + v.toUpperCase() + "</button>";
    }).join("") + "</div>";
    var fitContent;
    var fileUrl = function(kind){ return "/api/file?scan=" + encodeURIComponent(sc.scan_id) + "&kind=" + kind; };
    var fallbackFit = function(v) {
      if (v && sc[v + "_png"]) return "<div class='fit-fallback'><p class='muted'>report.html not found; showing fit_summary.png.</p><img alt='" + v.toUpperCase() + " fit summary' src='" + fileUrl(v + "_png") + "'></div>";
      return "<div class='fit-fallback muted'>No fit report found for this scan" + (v ? " (" + v.toUpperCase() + ")" : "") + ".</div>";
    };
    if (fv && sc[fv + "_report"]) {
      fitContent = "<iframe id='fitReportFrame' class='fitrep' title='" + fv.toUpperCase() + " fit report' style='visibility:hidden' src='" + fileUrl(fv + "_report") + "'></iframe>";
    } else fitContent = fallbackFit(fv);
    st.innerHTML = "<div class='fit-wrap'>" + fitBar + fitContent + "</div>";
    var frame = document.getElementById("fitReportFrame");
    if (frame) {
      frame.onload = function() {
        try {
          var doc = frame.contentDocument;
          if (doc && doc.URL !== "about:blank") {
            var errorBody = doc.body && /Error code: 404/.test(doc.body.textContent || "") && !doc.querySelector("div.header");
            if (errorBody) {
              frame.parentNode.querySelector(".fit-toggle-bar").nextElementSibling.remove();
              st.querySelector(".fit-wrap").insertAdjacentHTML("beforeend", fallbackFit(fv));
              return;
            }
            var header = doc.querySelector("div.header");
            if (header) {
              header.style.display = "none";
              var n = header.nextElementSibling;
              while (n) {
                if (n.tagName === "H1" && /summary/i.test(n.textContent || "")) break;
                if (n.tagName === "HR" || n.tagName === "CENTER") n.style.display = "none";
                n = n.nextElementSibling;
              }
            }
            if (sc[fv + "_report"] && !doc.__qcNotice) {
              var plots = doc.getElementById("fit");
              if (plots && !frame.contentWindow.Plotly) {
                var notice = doc.createElement("div");
                notice.style.cssText = "margin:8px;padding:8px;background:#fff3cd;color:#713f12;font:13px sans-serif";
                notice.textContent = "The interactive plot library (Plotly) could not be loaded. Connect to the internet or set LOCAL_PLOTLY at the top of the QC script to a local plotly.min.js.";
                doc.body.insertBefore(notice, doc.body.firstChild);
              }
            }
          }
        } catch (e) {}
        frame.style.visibility = "visible";
      };
    }
    st.querySelectorAll("[data-fv]").forEach(function(b){ b.onclick = function(){ FIT_VIEW = b.dataset.fv; renderStage(); }; });
  } else if (TAB === "metrics") {
    var counts = {Pass:0, Outlier:0, "Needs attention":0, Fail:0, Unrated:0};
    STATE.results.forEach(function(x){ counts[x.final_decision || "Unrated"] = (counts[x.final_decision || "Unrated"] || 0) + 1; });
    var head = "<tr><th>Scan</th><th>Group</th><th>Preproc</th><th>Fit</th>" +
      STATE.criteria.map(function(c){ return "<th>" + esc(c.header) + "</th>"; }).join("") +
      "<th>Final</th><th>r</th><th>SNR</th><th>FWHM</th></tr>";
    var body = STATE.results.map(function(x) {
      var cells = STATE.criteria.map(function(c) {
        var v = x.flags[c.id] || "";
        var cls = (v === "Fail" && c.outlier) ? "Outlier" : pillCls(v);
        return "<td class='" + cls + "'>" + esc(v) + "</td>";
      }).join("");
      return "<tr><td>" + esc(x.scan_id) + "</td><td>" + esc(x.group || "(unassigned)") + "</td><td class='" + pillCls(x.QC_preproc) + "'>" + esc(x.QC_preproc) + "</td><td class='" + pillCls(x.QC_FIT) + "'>" + esc(x.QC_FIT) + "</td>" +
        cells + "<td class='" + pillCls(x.final_decision) + "'>" + esc(x.final_decision) + "</td><td>" + fmt(x.diff_corr_r, 3) + "</td><td>" + fmt(x.NAA_SNR, 1) + "</td><td>" + fmt(x.NAA_FWHM_Hz, 2) + "</td></tr>";
    }).join("");
    st.innerHTML = "<div class='summarybar'>" +
      "<div class='sbox'>Total: " + STATE.results.length + "</div>" +
      "<div class='sbox' style='background:#d9ead3;color:#274e13;'>Pass: " + counts.Pass + "</div>" +
      "<div class='sbox' style='background:#fce5cd;color:#b45f06;'>Outlier: " + counts.Outlier + "</div>" +
      "<div class='sbox' style='background:#d9d2e9;color:#351c75;'>Needs attention: " + counts["Needs attention"] + "</div>" +
      "<div class='sbox' style='background:#f4cccc;color:#990000;'>Fail: " + counts.Fail + "</div>" +
      "</div><div style='overflow:auto;'><table><thead>" + head + "</thead><tbody>" + body + "</tbody></table></div>";
  } else if (TAB === "metabs") {
    renderMetabsTab(st);
  }
}

document.querySelectorAll("#tabs button").forEach(function(b) {
  b.onclick = function() {
    document.querySelectorAll("#tabs button").forEach(function(x){ x.classList.remove("on"); });
    b.classList.add("on"); TAB = b.dataset.tab; renderStage();
  };
});
document.getElementById("q").oninput = renderList;
document.getElementById("show").onchange = renderList;
document.getElementById("groupBy").onchange = function(e){ loadData(e.target.value); };
document.getElementById("btnGroups").onclick = function(){ document.getElementById("grpDrawer").classList.toggle("open"); };
document.getElementById("btnCloseGrp").onclick = function(){ document.getElementById("grpDrawer").classList.remove("open"); };
document.getElementById("btnAddGrp").onclick = function() {
  var nm = document.getElementById("grpName").value.trim();
  var pat = document.getElementById("grpPat").value.trim();
  if (!nm || !pat) { toast("Enter group name and pattern"); return; }
  var pats = pat.split(",").map(function(s){ return s.trim(); }).filter(Boolean);
  var cur = (STATE.custom_groups || []).slice();
  var existing = cur.find(function(r){ return r.name === nm; });
  if (existing) existing.patterns = existing.patterns.concat(pats);
  else cur.push({name: nm, patterns: pats});
  document.getElementById("grpName").value = "";
  document.getElementById("grpPat").value = "";
  saveCustomGroups(cur, "custom");
};
document.getElementById("btnClearGrp").onclick = function(){ saveCustomGroups([], "all"); };
document.getElementById("btnRecompute").onclick = function(){ loadData(document.getElementById("groupBy").value).then(function(){ toast("QC metrics recomputed"); }); };
document.getElementById("btnExport").onclick = function() {
  fetch("/api/export", {method: "POST"}).then(function(r){ return r.json(); }).then(function(res){ toast("Saved: " + res.xlsx_name + " & " + res.csv_name); });
};
document.getElementById("prePass").onclick = function(){ saveRating({QC_preproc: "Pass"}, true); };
document.getElementById("preFail").onclick = function(){ saveRating({QC_preproc: "Fail"}, true); };
document.getElementById("preClr").onclick = function(){ saveRating({QC_preproc: ""}, false); };
document.getElementById("fitPass").onclick = function(){ saveRating({QC_FIT: "Pass"}, true); };
document.getElementById("fitFail").onclick = function(){ saveRating({QC_FIT: "Fail"}, true); };
document.getElementById("fitClr").onclick = function(){ saveRating({QC_FIT: ""}, false); };
document.getElementById("manualOverride").onchange = function(e){ saveRating({final_decision_manual: e.target.value}, false); };
document.getElementById("notes").oninput = function(e) {
  clearTimeout(NOTE_TIMER);
  NOTE_TIMER = setTimeout(function(){ saveRating({notes: e.target.value}, false); }, 450);
};
loadData();
</script>
</body>
</html>
"""



# -----------------------------------------------------------------------------
# Local HTTP Server
# -----------------------------------------------------------------------------

_PLOTLY_CDN_RE = re.compile(r'<script\b[^>]*\bsrc=["\']https?://cdn\.plot\.ly/plotly-[^"\']*?\.js["\'][^>]*>\s*</script>', re.IGNORECASE)
_LOCAL_PLOTLY_CACHE = []


def find_local_plotly():
    """Find a local Plotly JS file without importing optional packages."""
    if _LOCAL_PLOTLY_CACHE:
        return _LOCAL_PLOTLY_CACHE[0]
    candidates = []
    if LOCAL_PLOTLY:
        candidates.append(Path(LOCAL_PLOTLY).expanduser())
    try:
        import importlib.util
        spec = importlib.util.find_spec("plotly")
        if spec and spec.origin:
            candidates.append(Path(spec.origin).parent / "package_data" / "plotly.min.js")
    except Exception:
        pass
    roots = []
    if os.environ.get("FSLDIR"):
        roots.append(Path(os.environ["FSLDIR"]))
    exe = shutil.which("fsl_mrs")
    if exe:
        roots.append(Path(exe).resolve().parent.parent)
    roots.append(Path.home() / "fsl")
    for root in roots:
        try:
            candidates.extend(sorted(root.glob("lib/python*/site-packages/plotly/package_data/plotly.min.js")))
            candidates.append(root / "Lib" / "site-packages" / "plotly" / "package_data" / "plotly.min.js")
        except OSError:
            pass
    found = next((str(c) for c in candidates if _readable_file(c)), None)
    _LOCAL_PLOTLY_CACHE.append(found)
    return found


def report_with_local_plotly(data: bytes) -> bytes:
    if not find_local_plotly():
        return data
    try:
        html = data.decode("utf-8-sig")
    except UnicodeDecodeError:
        return data
    matches = list(_PLOTLY_CDN_RE.finditer(html))
    if not matches:
        return data
    pos = matches[0].start()
    html = _PLOTLY_CDN_RE.sub("", html)
    html = html[:pos] + '<script src="/api/plotly.js"></script>' + html[pos:]
    return html.encode("utf-8")


def _json_clean(obj):
    if isinstance(obj, float):
        return None if not math.isfinite(obj) else obj
    if isinstance(obj, dict):
        return {k: _json_clean(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_json_clean(v) for v in obj]
    return obj


def make_handler(ctx):
    class QCHandler(BaseHTTPRequestHandler):
        def log_message(self, fmt, *args):
            pass

        def _send_json(self, data, code=200):
            payload = json.dumps(_json_clean(data)).encode("utf-8")
            self.send_response(code)
            self.send_header("Content-Type", "application/json; charset=utf-8")
            self.send_header("Cache-Control", "no-store")
            self.send_header("Content-Length", str(len(payload)))
            self.end_headers()
            self.wfile.write(payload)

        def do_GET(self):
            parsed = urllib.parse.urlparse(self.path)
            qs = urllib.parse.parse_qs(parsed.query)

            if parsed.path in ("/", "/index.html"):
                body = VIEWER_HTML.encode("utf-8")
                self.send_response(200)
                self.send_header("Content-Type", "text/html; charset=utf-8")
                self.send_header("Content-Length", str(len(body)))
                self.end_headers()
                self.wfile.write(body)
                return

            if parsed.path == "/api/data":
                if "group_by" in qs and qs["group_by"][0]:
                    ctx["cfg"]["group_by"] = qs["group_by"][0]
                    save_qc_state(ctx["state_path"], ctx["manual_state"], ctx["cfg"])
                ctx["recompute"]()
                self._send_json({
                    "fit_dir": str(ctx["fit_dir"]),
                    "warnings": spectrum_warnings(ctx["scans"], ctx["results"]),
                    "group_by": ctx["cfg"]["group_by"],
                    "custom_groups": ctx["cfg"]["custom_groups"],
                    "plot_lb_hz": ctx["cfg"]["plot_lb_hz"],
                    "criteria": build_criteria(ctx["cfg"]),
                    "scans": ctx["scans"],
                    "results": ctx["results"],
                    "group_stats": ctx["group_stats"],
                    "metab_sets": ctx["metab_sets"],
                })
                return

            if parsed.path == "/api/spectra":
                sid = (qs.get("scan") or [""])[0]
                sc = ctx["scan_map"].get(sid)
                if not sc:
                    self._send_json({"error": "scan not found"}, 404)
                    return
                self._send_json(get_scan_spectra_payload(sc, ctx["cfg"]["plot_lb_hz"]))
                return

            if parsed.path == "/api/plotly.js":
                local = find_local_plotly()
                if not local:
                    self.send_error(404, "Local Plotly not found")
                    return
                data = Path(local).read_bytes()
                self.send_response(200)
                self.send_header("Content-Type", "application/javascript; charset=utf-8")
                self.send_header("Cache-Control", "private, max-age=3600")
                self.send_header("Content-Length", str(len(data)))
                self.end_headers()
                self.wfile.write(data)
                return

            if parsed.path == "/api/file":
                sid = (qs.get("scan") or [""])[0]
                kind = (qs.get("kind") or [""])[0]
                allowed = {"diff_png", "off_png", "voxel_png", "diff_report", "off_report", "merged_report"}
                sc = ctx["scan_map"].get(sid)
                if not sc or kind not in allowed or not sc.get(kind):
                    self.send_error(404, "File not found")
                    return
                fpath = Path(sc[kind])
                if not fpath.is_file():
                    self.send_error(404, "File missing on disk")
                    return
                ctype, _ = mimetypes.guess_type(str(fpath))
                data = fpath.read_bytes()
                if kind in ("diff_report", "off_report", "merged_report"):
                    ctype = "text/html; charset=utf-8"
                    data = report_with_local_plotly(data)
                self.send_response(200)
                self.send_header("Content-Type", ctype or "application/octet-stream")
                self.send_header("Content-Length", str(len(data)))
                self.end_headers()
                self.wfile.write(data)
                return

            self.send_error(404, "Not found")

        def do_POST(self):
            parsed = urllib.parse.urlparse(self.path)
            length = int(self.headers.get("Content-Length", "0") or 0)
            body = self.rfile.read(length) if length > 0 else b"{}"

            if parsed.path == "/api/rate":
                payload = json.loads(body.decode("utf-8"))
                sid = payload.get("scan_id", "")
                if sid in ctx["scan_map"]:
                    entry = ctx["manual_state"].setdefault(sid, {})
                    for k in ("QC_preproc", "QC_FIT", "final_decision_manual", "notes"):
                        if k in payload:
                            entry[k] = payload[k]
                    save_qc_state(ctx["state_path"], ctx["manual_state"], ctx["cfg"])
                    ctx["recompute"]()
                self._send_json({
                    "results": ctx["results"],
                    "group_stats": ctx["group_stats"],
                    "metab_sets": ctx["metab_sets"],
                })
                return

            if parsed.path == "/api/groups":
                payload = json.loads(body.decode("utf-8"))
                if "custom_groups" in payload:
                    ctx["cfg"]["custom_groups"] = normalize_custom_groups(payload["custom_groups"])
                if "scan_groups" in payload and isinstance(payload["scan_groups"], dict):
                    ctx["cfg"]["scan_groups"] = payload["scan_groups"]
                if "group_by" in payload and payload["group_by"]:
                    ctx["cfg"]["group_by"] = payload["group_by"]
                save_qc_state(ctx["state_path"], ctx["manual_state"], ctx["cfg"])
                ctx["recompute"]()
                self._send_json({
                    "group_by": ctx["cfg"]["group_by"],
                    "custom_groups": ctx["cfg"]["custom_groups"],
                    "results": ctx["results"],
                    "group_stats": ctx["group_stats"],
                    "metab_sets": ctx["metab_sets"],
                })
                return

            if parsed.path == "/api/metabs":
                payload = json.loads(body.decode("utf-8"))
                if "exclude_failed" in payload:
                    ctx["cfg"]["metab_exclude_failed"] = bool(payload["exclude_failed"])
                if "kind" in payload and "excluded" in payload:
                    k = payload["kind"]
                    if k in ("diff", "off") and isinstance(payload["excluded"], list):
                        ctx["cfg"]["metab_excluded"][k] = [str(m) for m in payload["excluded"]]
                save_qc_state(ctx["state_path"], ctx["manual_state"], ctx["cfg"])
                ctx["recompute"]()
                self._send_json({"metab_sets": ctx["metab_sets"]})
                return

            if parsed.path == "/api/export":
                ctx["recompute"]()
                write_xlsx_report(ctx["out_xlsx"], ctx["results"], ctx["group_stats"], ctx["cfg"], ctx["metab_sets"])
                write_csv_report(ctx["out_csv"], ctx["results"], ctx["cfg"])
                self._send_json({
                    "xlsx": str(ctx["out_xlsx"]),
                    "xlsx_name": ctx["out_xlsx"].name,
                    "csv": str(ctx["out_csv"]),
                    "csv_name": ctx["out_csv"].name,
                })
                return

            self.send_error(404, "Not found")

    return QCHandler


# -----------------------------------------------------------------------------
# Main Entry Point
# -----------------------------------------------------------------------------

def _parse_cli_groups(group_args):
    rules = []
    by_name = {}
    for spec in (group_args or []):
        if "=" not in spec:
            raise ValueError(f"Invalid --group value '{spec}' (expected NAME=PATTERN, e.g. Left=*left*)")
        name, pat = spec.split("=", 1)
        name = name.strip()
        pats = [p.strip() for p in pat.split(",") if p.strip()]
        if not name or not pats:
            raise ValueError(f"Invalid --group value '{spec}' (empty name or pattern)")
        if name in by_name:
            by_name[name]["patterns"].extend(pats)
        else:
            rule = {"name": name, "patterns": pats}
            by_name[name] = rule
            rules.append(rule)
    return rules


def parse_args(argv=None):
    p = argparse.ArgumentParser(
        description="Generic MEGA-PRESS FSL-MRS Quality Control Viewer & Exporter."
    )
    p.add_argument("fit_dir_pos", nargs="?", default="", help="Path to FSL-MRS FIT folder")
    p.add_argument("--fit-dir", default="", help="Path to FSL-MRS FIT folder")
    p.add_argument("--preproc-dir", default="", help="Optional path to PREPROC folder (auto-detected if omitted)")
    p.add_argument("--seg-dir", default="", help="Optional path to SEG folder (auto-detected if omitted)")
    p.add_argument("--output-xlsx", default="", help="Output .xlsx workbook path")
    p.add_argument("--output-csv", default="", help="Output .csv report path")
    p.add_argument(
        "--group-by",
        default=None,
        choices=("all", "custom", "acq", "ses", "sub", "task", "run", "folder"),
        help="Grouping strategy for group-based rules (default: all, or custom when --group is given)",
    )
    p.add_argument(
        "--group",
        action="append",
        default=[],
        metavar="NAME=PATTERN",
        help="Define a custom group by scan-ID pattern (repeatable, e.g. --group Left=*left* --group Right=*right*)",
    )
    p.add_argument("--port", type=int, default=PORT, help="Local HTTP port (0 = auto)")
    p.add_argument("--no-browser", action="store_true", help="Do not open web browser automatically")
    p.add_argument("--batch", action="store_true", help="Compute QC metrics and export .xlsx/.csv headlessly without launching the web viewer")
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    fit_path_str = args.fit_dir or args.fit_dir_pos or FIT_DIR
    if not fit_path_str:
        print("Error: please specify a FIT folder via --fit-dir / positional argument, or set FIT_DIR at the top of the script.", file=sys.stderr)
        sys.exit(1)

    fit_dir = Path(fit_path_str).expanduser().resolve()
    if not fit_dir.is_dir():
        print(f"Error: FIT folder does not exist: {fit_dir}", file=sys.stderr)
        sys.exit(1)

    preproc_arg = args.preproc_dir or PREPROC_DIR or None
    seg_arg = args.seg_dir or SEG_DIR or None
    scans, preproc_dir, seg_dir = discover_scans(fit_dir, preproc_arg, seg_arg)
    if not scans:
        print(f"Error: no FSL-MRS fit folders found under {fit_dir}", file=sys.stderr)
        sys.exit(1)

    out_xlsx = Path(args.output_xlsx or OUTPUT_XLSX or (fit_dir / "QC_FSL_MRS.xlsx")).expanduser().resolve()
    out_csv = Path(args.output_csv or OUTPUT_CSV or (fit_dir / "QC_FSL_MRS.csv")).expanduser().resolve()
    state_path = fit_dir / ".fsl_mrs_qc_state.json"

    manual_state, saved_meta = load_qc_state(state_path, out_csv)

    # Resolve custom groups & grouping mode (CLI --group > saved state > top-of-file CUSTOM_GROUPS)
    try:
        cli_groups = _parse_cli_groups(args.group)
    except ValueError as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(2)

    cfg_groups = normalize_custom_groups(CUSTOM_GROUPS)
    saved_groups = normalize_custom_groups(saved_meta.get("custom_groups"))
    if cli_groups:
        active_groups = cli_groups
        default_group_by = "custom"
    elif saved_groups:
        active_groups = saved_groups
        default_group_by = saved_meta.get("group_by") or GROUP_BY
    elif cfg_groups:
        active_groups = cfg_groups
        default_group_by = "custom" if GROUP_BY == "all" else GROUP_BY
    else:
        active_groups = []
        default_group_by = saved_meta.get("group_by") or GROUP_BY

    group_by = args.group_by if args.group_by is not None else default_group_by
    saved_excl = saved_meta.get("metab_excluded") if isinstance(saved_meta.get("metab_excluded"), dict) else {}
    metab_excluded = {
        "diff": list(saved_excl.get("diff", METAB_EXCLUDED.get("diff", []))),
        "off": list(saved_excl.get("off", METAB_EXCLUDED.get("off", []))),
    }
    metab_exclude_failed = bool(
        saved_meta["metab_exclude_failed"] if "metab_exclude_failed" in saved_meta else METAB_EXCLUDE_FAILED_SCANS
    )

    cfg = {
        "group_by": group_by,
        "custom_groups": active_groups,
        "scan_groups": dict(saved_meta.get("scan_groups") or {}),
        "min_group": MIN_GROUP_SIZE,
        "exclude_preproc_fail": EXCLUDE_PREPROC_FAIL_FROM_STATS,
        "corr_ppm": CORR_PPM_RANGE,
        "corr_min": CORR_MIN,
        "corr_sd": CORR_SD,
        "snr_min": NAA_SNR_MIN,
        "fwhm_max": NAA_FWHM_MAX_HZ,
        "nuisance_sd": NUISANCE_SD,
        "metab_r3a_crlb_max": METAB_R3A_CRLB_MAX,
        "metab_r3b_mad": METAB_R3B_MAD,
        "metab_r4a_mad": METAB_R4A_MAD,
        "metab_exclude_failed": metab_exclude_failed,
        "metab_excluded": metab_excluded,
        "gaba_candidates": GABA_CANDIDATES,
        "glx_candidates": GLX_CANDIDATES,
        "tcr_candidates": TCR_CANDIDATES,
        "plot_lb_hz": PLOT_LB_HZ,
    }

    if cli_groups:
        save_qc_state(state_path, manual_state, cfg)

    ctx = {
        "fit_dir": fit_dir,
        "scans": scans,
        "scan_map": {s["scan_id"]: s for s in scans},
        "cfg": cfg,
        "manual_state": manual_state,
        "state_path": state_path,
        "out_xlsx": out_xlsx,
        "out_csv": out_csv,
        "raw_cache": {},
        "metab_cache": {},
        "results": [],
        "group_stats": {},
        "metab_sets": {},
    }

    def recompute():
        res, gs = evaluate_all_scans(ctx["scans"], ctx["cfg"], ctx["manual_state"], ctx["raw_cache"])
        ms = evaluate_metabolites(ctx["scans"], res, ctx["cfg"], ctx["metab_cache"])
        ctx["results"] = res
        ctx["group_stats"] = gs
        ctx["metab_sets"] = ms

    ctx["recompute"] = recompute
    recompute()

    print(f"Discovered {len(scans)} scan(s) in {fit_dir}")
    print(f"  PREPROC folder: {preproc_dir or 'not found (degraded gracefully)'}")
    print(f"  SEG folder    : {seg_dir or 'not found'}")
    for warning in spectrum_warnings(scans, ctx["results"]):
        print("WARNING: " + warning, file=sys.stderr)
    print(f"  Grouping      : {cfg['group_by']}" + (f" ({len(cfg['custom_groups'])} custom rule(s))" if cfg["group_by"] == "custom" else ""))

    if args.batch:
        write_xlsx_report(out_xlsx, ctx["results"], ctx["group_stats"], ctx["cfg"], ctx["metab_sets"])
        write_csv_report(out_csv, ctx["results"], ctx["cfg"])
        counts = {}
        for r in ctx["results"]:
            k = r["final_decision"] or "Unrated"
            counts[k] = counts.get(k, 0) + 1
        print(f"Batch export complete -> {out_xlsx.name}, {out_csv.name}")
        print(f"Summary: {counts}")
        return

    server = ThreadingHTTPServer((HOST, args.port), make_handler(ctx))
    actual_port = server.server_address[1]
    url = f"http://{HOST}:{actual_port}/"
    print(f"QC Viewer running at {url}  (press Ctrl+C to stop)")
    if not args.no_browser:
        threading.Timer(0.4, lambda: webbrowser.open(url)).start()
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nStopping QC Viewer.")
    finally:
        server.server_close()


if __name__ == "__main__":
    main()
