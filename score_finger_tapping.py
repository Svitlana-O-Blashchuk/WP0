#!/usr/bin/env python3
"""Score PsychoPy auditory-paced alternating finger-tapping logs.

Usage
-----
    python score_finger_tapping.py --input-dir ./raw_logs --output-dir ./scored
    python score_finger_tapping.py --input-dir ./raw_logs --output-dir ./scored --xlsx

The script requires only the Python standard library (plus ``openpyxl`` if
``--xlsx`` is requested).
"""

from __future__ import annotations

import argparse
import ast
import csv
import math
from pathlib import Path
from typing import Any


CUE_FIELDS = [
    "sound_play_times",
    "first_response",
    "first_response_button",
    "reaction_time",
    "additional_responses",
    "accuracy_per_sound",
]

BLOCK_SUMMARY_FIELDS = [
    "block",
    "button_press_order",
    "total_presses_sequence",
    "correct_presses_sequence",
    "sequence_accuracy_percent",
    "sound_accuracy_percent",
    "mean_rt_s",
]

BLOCK_TABLE_FIELDS = [
    "run_id",
    "block",
    "mean_rt_s",
    "sound_accuracy_percent",
    "sequence_accuracy_percent",
    "n_miss",
    "n_multiple",
]

RUN_SUMMARY_FIELDS = [
    "run_id",
    "n_blocks",
    "mean_rt_s",
    "sound_accuracy_percent",
    "sequence_accuracy_percent",
    "mean_n_miss",
    "mean_n_multiple",
    "mean_n_presses_sequence",
]

QC_FIELDS = [
    "run_id",
    "block",
    "n_cues",
    "n_presses_sequence",
    "n_missing_time",
    "n_before_first_cue",
    "n_assigned",
    "n_miss",
    "n_single",
    "n_multiple",
    "sound_accuracy_percent",
    "mean_rt_s",
]


# ---------------------------------------------------------------------------
# Parsing and formatting helpers
# ---------------------------------------------------------------------------

def parse_list(value: Any) -> list[Any]:
    """Parse a PsychoPy CSV list cell (e.g. '[0.1, 0.4]') into a Python list."""
    if value is None:
        return []
    text = str(value).strip()
    if text in ("", "None", "nan", "NaN", "[]"):
        return []
    parsed = ast.literal_eval(text)
    if parsed is None:
        return []
    return parsed if isinstance(parsed, list) else [parsed]


def is_missing(value: Any) -> bool:
    """Return True if a value is None or NaN."""
    return value is None or (isinstance(value, float) and math.isnan(value))


def fmt_float(value: float | None) -> str:
    """Format a float to 10 decimal places, or 'NaN' if missing."""
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return "NaN"
    return format(float(value), ".10f")


def fmt_time_list(times: list[float]) -> str:
    """Format a list of extra response timestamps."""
    if not times:
        return "[]"
    return "[" + " ".join(format(float(t), ".10f") for t in times) + "]"


def mean_finite(values: list[float]) -> float:
    """Return the arithmetic mean of finite floats, or NaN if none exist."""
    finite = [v for v in values if not math.isnan(v)]
    return sum(finite) / len(finite) if finite else float("nan")


# ---------------------------------------------------------------------------
# Core scoring functions
# ---------------------------------------------------------------------------

def extract_presses_on_routine_clock(
    row: dict[str, str],
    routine_start_col: str = "tapping.started",
    button_cols: tuple[tuple[str, int], ...] = (("resp_2.rt", 2), ("resp_3.rt", 3)),
) -> tuple[list[tuple[float, int]], int]:
    """Return chronologically sorted (time_s, button_id) presses and missing-time count."""
    routine_start = float(row[routine_start_col])
    presses: list[tuple[float, int]] = []
    n_missing = 0
    for col_name, button_id in button_cols:
        for raw_time in parse_list(row.get(col_name)):
            if is_missing(raw_time):
                n_missing += 1
                continue
            presses.append((float(raw_time) - routine_start, button_id))
    presses.sort(key=lambda item: (item[0], item[1]))
    return presses, n_missing


def assign_presses_to_cues(
    cues: list[float],
    presses: list[tuple[float, int]],
) -> list[list[tuple[float, int]]]:
    """Assign presses at/after the first cue to cue intervals, then apply the borrow rule."""
    usable = [press for press in presses if press[0] >= cues[0]]
    buckets: list[list[tuple[float, int]]] = [[] for _ in cues]
    last_idx = len(cues) - 1

    for press in usable:
        press_time = press[0]
        assigned_idx = last_idx
        for i in range(last_idx):
            if press_time < cues[i + 1]:
                assigned_idx = i
                break
        if press_time >= cues[assigned_idx]:
            buckets[assigned_idx].append(press)

    # Borrow rule: if cue i is empty and cue i+1 has >1 press, move earliest press back
    for i in range(last_idx):
        if len(buckets[i]) == 0 and len(buckets[i + 1]) > 1:
            buckets[i].append(buckets[i + 1].pop(0))

    return buckets


def compute_sequence_accuracy(
    presses: list[tuple[float, int]],
) -> tuple[str, int, int, float]:
    """Score finger alternation across chronologically ordered presses.

    Returns (button_sequence_str, total_presses, correct_presses, accuracy_percent).
    """
    buttons = [button for _, button in presses]
    total = len(buttons)
    if total == 0:
        return "", 0, 0, 0.0

    correct = sum(1 for i in range(total - 1) if buttons[i] != buttons[i + 1])
    if total >= 2 and buttons[-1] != buttons[-2]:
        correct += 1

    accuracy_percent = 100.0 * correct / total
    return "".join(str(b) for b in buttons), total, correct, accuracy_percent


def score_block(
    row: dict[str, str],
    cue_col: str = "sound3_5Hz_play_times",
    routine_start_col: str = "tapping.started",
    button_cols: tuple[tuple[str, int], ...] = (("resp_2.rt", 2), ("resp_3.rt", 3)),
) -> tuple[list[dict[str, Any]], dict[str, Any], dict[str, Any]]:
    """Score one tapping block and return (cue_rows, block_summary, qc_metrics)."""
    cues = sorted(float(t) for t in parse_list(row.get(cue_col)) if not is_missing(t))
    if not cues:
        raise ValueError(f"Tapping row has no cue timestamps in column '{cue_col}'.")

    presses, n_missing = extract_presses_on_routine_clock(row, routine_start_col, button_cols)
    n_before_first_cue = sum(1 for t, _ in presses if t < cues[0])
    buckets = assign_presses_to_cues(cues, presses)

    cue_rows: list[dict[str, Any]] = []
    reaction_times: list[float] = []
    n_miss = n_single = n_multiple = 0

    for cue_time, bucket in zip(cues, buckets):
        if len(bucket) == 0:
            n_miss += 1
            cue_rows.append(
                {
                    "sound_play_times": fmt_float(cue_time),
                    "first_response": "NaN",
                    "first_response_button": "NaN",
                    "reaction_time": "NaN",
                    "additional_responses": "[]",
                    "accuracy_per_sound": fmt_float(0.0),
                }
            )
            continue

        first_time, first_button = bucket[0]
        rt = first_time - cue_time
        if rt < -1e-9:
            raise ValueError(f"Negative reaction time encountered ({rt:.6f} s).")

        if len(bucket) == 1:
            cue_score = 1.0
            n_single += 1
            extra_times: list[float] = []
        else:
            cue_score = 0.5
            n_multiple += 1
            extra_times = [t for t, _ in bucket[1:]]

        reaction_times.append(rt)
        cue_rows.append(
            {
                "sound_play_times": fmt_float(cue_time),
                "first_response": fmt_float(first_time),
                "first_response_button": str(first_button),
                "reaction_time": fmt_float(rt),
                "additional_responses": fmt_time_list(extra_times),
                "accuracy_per_sound": fmt_float(cue_score),
            }
        )

    sound_accuracy = 100.0 * sum(float(r["accuracy_per_sound"]) for r in cue_rows) / len(cues)
    mean_rt = mean_finite(reaction_times)
    order_str, total_presses, correct_presses, seq_accuracy = compute_sequence_accuracy(presses)

    block_summary = {
        "block": None,
        "button_press_order": order_str,
        "total_presses_sequence": total_presses,
        "correct_presses_sequence": correct_presses,
        "sequence_accuracy_percent": seq_accuracy,
        "sound_accuracy_percent": sound_accuracy,
        "mean_rt_s": mean_rt,
    }
    qc = {
        "n_cues": len(cues),
        "n_presses_sequence": total_presses,
        "n_missing_time": n_missing,
        "n_before_first_cue": n_before_first_cue,
        "n_assigned": sum(len(b) for b in buckets),
        "n_miss": n_miss,
        "n_single": n_single,
        "n_multiple": n_multiple,
        "sound_accuracy_percent": sound_accuracy,
        "mean_rt_s": mean_rt,
    }
    return cue_rows, block_summary, qc


# ---------------------------------------------------------------------------
# File I/O
# ---------------------------------------------------------------------------

def load_tapping_blocks(csv_path: Path, cue_col: str) -> list[dict[str, str]]:
    """Read a PsychoPy CSV log and return only rows containing auditory cue times."""
    with csv_path.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.DictReader(handle))
    return [
        row
        for row in rows
        if [t for t in parse_list(row.get(cue_col)) if not is_missing(t)]
    ]


def write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, Any]]) -> None:
    """Write rows to a UTF-8 CSV file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            out = {}
            for key in fieldnames:
                val = row[key]
                if isinstance(val, float):
                    out[key] = "NaN" if math.isnan(val) else format(val, ".10f")
                else:
                    out[key] = val
            writer.writerow(out)


def write_xlsx(path: Path, fieldnames: list[str], rows: list[dict[str, Any]]) -> None:
    """Optionally write rows to an Excel workbook (requires openpyxl)."""
    from openpyxl import Workbook
    from openpyxl.styles import Font

    path.parent.mkdir(parents=True, exist_ok=True)
    wb = Workbook()
    ws = wb.active
    ws.append(fieldnames)
    for cell in ws[1]:
        cell.font = Font(bold=True)
    for row in rows:
        ws.append([
            None if (isinstance(row[k], float) and math.isnan(row[k])) else row[k]
            for k in fieldnames
        ])
    wb.save(path)


def parse_button_cols(spec: str) -> tuple[tuple[str, int], ...]:
    """Parse 'resp_2.rt:2,resp_3.rt:3' into (('resp_2.rt', 2), ('resp_3.rt', 3))."""
    pairs = []
    for item in spec.split(","):
        col, btn = item.split(":")
        pairs.append((col.strip(), int(btn.strip())))
    return tuple(pairs)


# ---------------------------------------------------------------------------
# Batch runner
# ---------------------------------------------------------------------------

def score_directory(
    input_dir: Path,
    output_dir: Path,
    cue_col: str = "sound3_5Hz_play_times",
    routine_start_col: str = "tapping.started",
    button_cols: tuple[tuple[str, int], ...] = (("resp_2.rt", 2), ("resp_3.rt", 3)),
    expected_cues: int = 105,
    export_xlsx: bool = False,
) -> None:
    """Score every PsychoPy CSV log in input_dir and write summary tables to output_dir."""
    csv_files = sorted(input_dir.glob("*.csv"))
    if not csv_files:
        raise FileNotFoundError(f"No .csv files found in {input_dir}")

    cue_dir = output_dir / "cue_level"
    summary_dir = output_dir / "block_summaries"

    all_block_rows: list[dict[str, Any]] = []
    all_run_rows: list[dict[str, Any]] = []
    all_qc_rows: list[dict[str, Any]] = []

    for csv_path in csv_files:
        run_id = csv_path.stem
        blocks = load_tapping_blocks(csv_path, cue_col)
        if not blocks:
            print(f"SKIP {csv_path.name}: no rows with cue timestamps in '{cue_col}'.")
            continue

        run_block_summaries: list[dict[str, Any]] = []
        run_qcs: list[dict[str, Any]] = []

        for block_idx, row in enumerate(blocks, start=1):
            cue_rows, summary, qc = score_block(row, cue_col, routine_start_col, button_cols)
            summary["block"] = block_idx
            run_block_summaries.append(summary)

            qc_row = {"run_id": run_id, "block": block_idx, **qc}
            run_qcs.append(qc_row)
            all_qc_rows.append(qc_row)

            all_block_rows.append(
                {
                    "run_id": run_id,
                    "block": block_idx,
                    "mean_rt_s": summary["mean_rt_s"],
                    "sound_accuracy_percent": summary["sound_accuracy_percent"],
                    "sequence_accuracy_percent": summary["sequence_accuracy_percent"],
                    "n_miss": qc["n_miss"],
                    "n_multiple": qc["n_multiple"],
                }
            )

            write_csv(cue_dir / f"{run_id}_block{block_idx:02d}_cues.csv", CUE_FIELDS, cue_rows)
            if expected_cues and qc["n_cues"] != expected_cues:
                print(
                    f"WARNING {run_id} block {block_idx}: "
                    f"{qc['n_cues']} cues (expected {expected_cues})"
                )

        write_csv(
            summary_dir / f"{run_id}_block_summary.csv",
            BLOCK_SUMMARY_FIELDS,
            run_block_summaries,
        )

        run_summary = {
            "run_id": run_id,
            "n_blocks": len(blocks),
            "mean_rt_s": mean_finite([s["mean_rt_s"] for s in run_block_summaries]),
            "sound_accuracy_percent": mean_finite([s["sound_accuracy_percent"] for s in run_block_summaries]),
            "sequence_accuracy_percent": mean_finite([s["sequence_accuracy_percent"] for s in run_block_summaries]),
            "mean_n_miss": mean_finite([float(q["n_miss"]) for q in run_qcs]),
            "mean_n_multiple": mean_finite([float(q["n_multiple"]) for q in run_qcs]),
            "mean_n_presses_sequence": mean_finite([float(s["total_presses_sequence"]) for s in run_block_summaries]),
        }
        all_run_rows.append(run_summary)

        rt_str = format(run_summary["mean_rt_s"], ".4f") if not math.isnan(run_summary["mean_rt_s"]) else "NaN"
        print(
            f"{run_id}: blocks={len(blocks)} | "
            f"sound_acc={run_summary['sound_accuracy_percent']:.2f}% | "
            f"seq_acc={run_summary['sequence_accuracy_percent']:.2f}% | "
            f"mean_RT={rt_str}s"
        )

    write_csv(output_dir / "block_level.csv", BLOCK_TABLE_FIELDS, all_block_rows)
    write_csv(output_dir / "run_summary.csv", RUN_SUMMARY_FIELDS, all_run_rows)
    write_csv(output_dir / "scoring_qc.csv", QC_FIELDS, all_qc_rows)

    if export_xlsx:
        write_xlsx(output_dir / "block_level.xlsx", BLOCK_TABLE_FIELDS, all_block_rows)
        write_xlsx(output_dir / "run_summary.xlsx", RUN_SUMMARY_FIELDS, all_run_rows)
        write_xlsx(output_dir / "scoring_qc.xlsx", QC_FIELDS, all_qc_rows)

    print(f"\nDone. Scored {len(all_run_rows)} logs ({len(all_block_rows)} blocks) -> {output_dir}")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Score PsychoPy auditory-paced alternating finger-tapping logs."
    )
    parser.add_argument(
        "--input-dir",
        type=Path,
        required=True,
        help="Directory containing raw PsychoPy .csv log files.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        required=True,
        help="Directory where scored CSV (and optional XLSX) tables will be written.",
    )
    parser.add_argument(
        "--cue-col",
        default="sound3_5Hz_play_times",
        help="Column containing auditory cue timestamps (default: sound3_5Hz_play_times).",
    )
    parser.add_argument(
        "--routine-start-col",
        default="tapping.started",
        help="Column containing tapping routine start time (default: tapping.started).",
    )
    parser.add_argument(
        "--button-cols",
        default="resp_2.rt:2,resp_3.rt:3",
        help="Comma-separated column:button_id pairs (default: resp_2.rt:2,resp_3.rt:3).",
    )
    parser.add_argument(
        "--expected-cues",
        type=int,
        default=105,
        help="Expected cues per block for QC warnings; 0 disables check (default: 105).",
    )
    parser.add_argument(
        "--xlsx",
        action="store_true",
        help="Also export Excel (.xlsx) copies of summary tables (requires openpyxl).",
    )
    return parser


def main() -> None:
    args = build_parser().parse_args()
    score_directory(
        input_dir=args.input_dir,
        output_dir=args.output_dir,
        cue_col=args.cue_col,
        routine_start_col=args.routine_start_col,
        button_cols=parse_button_cols(args.button_cols),
        expected_cues=args.expected_cues,
        export_xlsx=args.xlsx,
    )


if __name__ == "__main__":
    main()
