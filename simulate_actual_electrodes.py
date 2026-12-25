#!/usr/bin/env python3
"""Post-hoc SimNIBS tDCS simulation at the recorded electrode positions.

Simulates the electric field of one stimulation session from
  - the electrode positions recorded with Brainsight (the "NFT_Exported
    Electrodes" text export, coordinate system NIfTI:Scanner, millimetres),
  - the applied currents in the participant's protocol file (mA, cathodal
    sign convention, as written by optimize_two_targets.m), and
  - the participant's charm head model built from the Session-1 T1- and
    T2-weighted images (SimNIBS default tissue conductivities).

The recorded points are labelled "Electrode N" rather than with 10-10 names,
so each recorded point is paired with one planned electrode of the protocol
by closest match (linear assignment on the distances to the planned 10-10
positions in the head model). A session is simulated when every planned
electrode is paired and every pair is within --max-distance mm. A missing
electrode whose current is below --small-current mA is added to the recorded
electrode nearest to that planned site, so that the currents still sum to
zero.

Electrodes are 12 x 12 mm ellipses, 4 mm thick, as in the leadfield. The
signed normal field (E_normal) is mapped to the cortical surface
(map_to_surf), which writes subject_overlays/*_central.msh for
roi_efield_metrics.py. The electrodes used are written to
<output-dir>/electrodes_used.csv.

With --planned-positions the protocol is simulated at the planned 10-10
positions instead (theoretical montage); the protocol file then only needs
the columns electrode,current_mA.

Usage
-----
    simnibs_python simulate_actual_electrodes.py \
        --m2m data/sub-01/ses-1/anat/m2m_sub-01 \
        --protocol data/sub-01/ses-1/anat/optimization/sub-01_protocol.csv \
        --brainsight "recordings/sub-01/ses-2/NFT_Exported Electrodes.txt" \
        --output-dir recordings/sub-01/ses-2/simulation

Run with the Python interpreter shipped with SimNIBS (simnibs_python).
"""

from __future__ import annotations

import argparse
import csv
import glob
import os
import sys

import numpy as np

# ---------------------------------------------------------------------------
# Defaults
# ---------------------------------------------------------------------------
EEG_CAP_FILE = "EEG10-10_UI_Jurak_2007.csv"  # planned 10-10 positions in m2m/eeg_positions
ELECTRODE_DIMENSIONS_MM = [12, 12]          # 12 x 12 mm electrodes, matching the HD electrodes
ELECTRODE_THICKNESS_MM = 4                  # SimNIBS default electrode thickness
MAX_DISTANCE_MM = 40.0                      # largest accepted distance recorded vs planned
SMALL_CURRENT_MA = 0.1                      # missing electrode below this current is folded in
CURRENT_SUM_TOLERANCE_MA = 1e-3


def read_brainsight(path):
    """Read (name, xyz) rows from a Brainsight tab-separated electrode export."""
    rows = []
    with open(path, encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("#") or line.startswith("Electrode Name"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6:
                continue
            rows.append((parts[0].strip(), np.array([float(parts[3]), float(parts[4]), float(parts[5])])))
    if not rows:
        raise ValueError(f"No electrode positions found in {path}")
    coordinate_system = ""
    with open(path, encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if "Coordinate system" in line:
                coordinate_system = line.split(":", 1)[1].strip()
                break
    if coordinate_system and "nifti" not in coordinate_system.lower():
        print(
            f"WARNING: {path} is in '{coordinate_system}' coordinates. "
            "The simulation expects NIfTI:Scanner coordinates of the Session-1 T1.",
            file=sys.stderr,
        )
    return rows


def read_eeg_positions(path):
    """Read planned electrode positions {name: xyz} from a SimNIBS EEG CSV."""
    points = {}
    with open(path, encoding="utf-8", errors="replace") as handle:
        for line in handle:
            parts = line.strip().split(",")
            if len(parts) < 5:
                continue
            points[parts[-1].strip()] = np.array([float(parts[1]), float(parts[2]), float(parts[3])])
    return points


def read_protocol(path):
    """Read (electrode, current_mA) from a protocol CSV.

    Accepts 'electrode,current_mA' or the electrodes_used layout, where the
    planned 10-10 name is in the column 'planned_site' or 'electrode'.
    """
    rows = []
    with open(path, newline="", encoding="utf-8", errors="replace") as handle:
        reader = csv.DictReader(handle)
        fields = [f.strip() for f in (reader.fieldnames or [])]
        if "current_mA" in fields:
            name_col = "planned_site" if "planned_site" in fields else "electrode"
            for row in reader:
                row = {k.strip(): (v or "").strip() for k, v in row.items() if k}
                if row.get(name_col) and row.get("current_mA"):
                    rows.append((row[name_col], float(row["current_mA"])))
        else:  # no header: first column name, second column current
            handle.seek(0)
            for row in csv.reader(handle):
                if len(row) >= 2 and row[0].strip():
                    try:
                        rows.append((row[0].strip(), float(row[1])))
                    except ValueError:
                        continue
    if not rows:
        raise ValueError(f"No electrodes found in protocol {path}")
    return rows


def pair_electrodes(recorded, protocol, eeg):
    """Pair recorded points with planned electrodes by closest match."""
    from scipy.optimize import linear_sum_assignment

    names = [name for name, _ in protocol]
    currents = dict(protocol)
    missing_names = [name for name in names if name not in eeg]
    if missing_names:
        raise ValueError("Planned electrodes not in the EEG cap file: " + ", ".join(missing_names))
    planned = np.vstack([eeg[name] for name in names])
    measured = np.vstack([point for _, point in recorded])
    cost = np.linalg.norm(measured[:, None, :] - planned[None, :, :], axis=2)
    row, col = linear_sum_assignment(cost)
    assigned = []
    for i, j in zip(row, col):
        assigned.append(
            {
                "electrode": recorded[i][0],
                "site": names[j],
                "current_mA": currents[names[j]],
                "xyz": measured[i],
                "distance_mm": float(cost[i, j]),
                "note": "",
            }
        )
    used_sites = {item["site"] for item in assigned}
    missing = [(name, currents[name]) for name in names if name not in used_sites]
    return assigned, missing


def check_pairing(assigned, missing, eeg, max_distance_mm, small_current_mA):
    """Decide whether a session can be simulated; fold tiny missing currents in."""
    far = [item for item in assigned if item["distance_mm"] > max_distance_mm]
    if far:
        detail = ", ".join(
            f"{item['electrode']} as {item['site']} is {item['distance_mm']:.0f} mm away" for item in far
        )
        return False, "too far from the planned electrodes: " + detail
    if not missing:
        return True, ""
    if any(abs(current) >= small_current_mA for _, current in missing):
        detail = ", ".join(f"{name} {current:+.3f} mA" for name, current in missing)
        return False, "recorded set is missing " + detail
    # Fold a tiny missing current onto the recorded electrode closest to that planned site.
    for name, current in missing:
        host = min(assigned, key=lambda item: np.linalg.norm(item["xyz"] - eeg[name]))
        gap = float(np.linalg.norm(host["xyz"] - eeg[name]))
        if gap > max_distance_mm:
            return False, f"{name} was not recorded and the nearest point is {gap:.0f} mm away"
        host["current_mA"] += current
        extra = f"includes {name} {current:+.3f} mA; that electrode was not in the export"
        host["note"] = extra if not host["note"] else host["note"] + "; " + extra
    return True, ""


def write_table(path, assigned):
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            ["digitized_electrode", "planned_site", "current_mA", "x", "y", "z",
             "distance_to_planned_mm", "note"]
        )
        for item in assigned:
            x, y, z = item["xyz"]
            writer.writerow(
                [item["electrode"], item["site"], f"{item['current_mA']:.6f}",
                 f"{x:.4f}", f"{y:.4f}", f"{z:.4f}", f"{item['distance_mm']:.2f}", item["note"]]
            )


def simulate(m2m, out_dir, assigned):
    """Run one tDCS simulation with the given electrodes (currents in mA)."""
    from simnibs import sim_struct

    session = sim_struct.SESSION()
    session.subpath = m2m
    session.pathfem = out_dir
    session.map_to_surf = True   # write the signed normal field on the central cortical surface
    session.open_in_gmsh = False
    # Tissue conductivities are left at the SimNIBS defaults.
    tdcs = session.add_tdcslist()
    tdcs.currents = [item["current_mA"] / 1000.0 for item in assigned]  # mA -> A, signs kept
    for number, item in enumerate(assigned, start=1):
        electrode = tdcs.add_electrode()
        electrode.channelnr = number
        centre = item["xyz"]
        electrode.centre = centre if isinstance(centre, str) else np.asarray(centre).tolist()
        electrode.shape = "ellipse"
        electrode.dimensions = ELECTRODE_DIMENSIONS_MM
        electrode.thickness = ELECTRODE_THICKNESS_MM
    session.run(cpus=1)


def build_parser():
    parser = argparse.ArgumentParser(
        description="Post-hoc SimNIBS tDCS simulation at recorded (Brainsight) electrode positions."
    )
    parser.add_argument("--m2m", required=True, help="charm head model folder m2m_<subjectID>.")
    parser.add_argument("--protocol", required=True,
                        help="Protocol CSV with planned electrode names and currents in mA.")
    parser.add_argument("--brainsight", help="Brainsight NFT electrode export (NIfTI:Scanner coordinates).")
    parser.add_argument("--output-dir", required=True, help="Folder for the simulation output.")
    parser.add_argument("--eeg-cap", default=None,
                        help=f"Planned electrode positions (default: <m2m>/eeg_positions/{EEG_CAP_FILE}).")
    parser.add_argument("--planned-positions", action="store_true",
                        help="Simulate at the planned 10-10 positions instead of recorded positions.")
    parser.add_argument("--max-distance", type=float, default=MAX_DISTANCE_MM,
                        help=f"Largest accepted recorded-to-planned distance in mm (default: {MAX_DISTANCE_MM:g}).")
    parser.add_argument("--small-current", type=float, default=SMALL_CURRENT_MA,
                        help=f"Missing electrode below this current (mA) is folded in (default: {SMALL_CURRENT_MA:g}).")
    parser.add_argument("--dry-run", action="store_true",
                        help="Pair electrodes and write electrodes_used.csv, but do not run SimNIBS.")
    parser.add_argument("--overwrite", action="store_true",
                        help="Run even if the output folder already contains a simulation.")
    return parser


def main():
    args = build_parser().parse_args()
    protocol = read_protocol(args.protocol)
    total = sum(current for _, current in protocol)
    if abs(total) > CURRENT_SUM_TOLERANCE_MA:
        raise SystemExit(f"Protocol currents sum to {total:.4f} mA, not zero. Not simulated.")

    if args.planned_positions:
        assigned = [
            {"electrode": name, "site": name, "current_mA": current, "xyz": name,
             "distance_mm": 0.0, "note": "planned position"}
            for name, current in protocol
        ]
    else:
        if not args.brainsight:
            raise SystemExit("--brainsight is required unless --planned-positions is used.")
        cap = args.eeg_cap or os.path.join(args.m2m, "eeg_positions", EEG_CAP_FILE)
        eeg = read_eeg_positions(cap)
        assigned, missing = pair_electrodes(read_brainsight(args.brainsight), protocol, eeg)
        ok, reason = check_pairing(assigned, missing, eeg, args.max_distance, args.small_current)
        if not ok:
            raise SystemExit(f"Not simulated: {reason}")
        total = sum(item["current_mA"] for item in assigned)
        if abs(total) > CURRENT_SUM_TOLERANCE_MA:
            raise SystemExit(f"Assigned currents sum to {total:.4f} mA, not zero. Not simulated.")

    done = glob.glob(os.path.join(args.output_dir, "*_TDCS_*scalar.msh"))
    if done and not args.overwrite and not args.dry_run:
        raise SystemExit(f"{args.output_dir} already contains a simulation. Use --overwrite to rerun.")

    os.makedirs(args.output_dir, exist_ok=True)
    write_table(os.path.join(args.output_dir, "electrodes_used.csv"), assigned)
    injected = sum(item["current_mA"] for item in assigned if item["current_mA"] > 0)
    print(f"{len(assigned)} electrodes, {injected:.2f} mA into the head")
    for item in assigned:
        print(f"  {item['electrode']:12s} {item['site']:6s} {item['current_mA']:+7.3f} mA  {item['distance_mm']:.0f} mm")
    if args.dry_run:
        print("Dry run: simulation not started.")
        return
    simulate(args.m2m, args.output_dir, assigned)
    print(f"Finished: {args.output_dir}")


if __name__ == "__main__":
    main()
