#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Validate a 6+24 output manifest and selected table."""

from __future__ import annotations

import argparse
from pathlib import Path
import pandas as pd

EXPECTED_ANCHORS = [1, 2, 9, 10, 14, 16]
EXPECTED_REPRESENTATIVES = [
    4, 6, 12, 13, 15, 17, 21, 24, 25, 28, 30, 31,
    34, 58, 84, 108, 127, 139, 156, 158, 200, 339, 360, 625,
]


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("output_dir", type=Path)
    p.add_argument("--require-locked-set", action="store_true")
    args = p.parse_args()

    manifest = pd.read_csv(args.output_dir / "selection_manifest.csv")
    selected = pd.read_csv(args.output_dir / "selected_conformers.csv")
    ids = manifest["MOE_Conformer_ID"].astype(int).tolist()

    problems = []
    if len(ids) != 30:
        problems.append(f"manifest contains {len(ids)} rows, expected 30")
    if len(set(ids)) != 30:
        problems.append("manifest contains duplicate MOE Conformer_ID values")
    anchor_ids = manifest.loc[
        manifest["selection_stage"] == "pair_aware_low_initial_dE_anchor",
        "MOE_Conformer_ID",
    ].astype(int).tolist()
    if anchor_ids != EXPECTED_ANCHORS:
        problems.append(f"anchor sequence differs: {anchor_ids}")
    if not ((selected["dE"] <= 5.0) & (selected["Clash_count"] == 0)).all():
        problems.append("one or more selected structures fail the locked prefilter")
    if args.require_locked_set and ids != EXPECTED_ANCHORS + EXPECTED_REPRESENTATIVES:
        problems.append("final ID sequence differs from the frozen manuscript set")

    if problems:
        print("Validation failed:")
        for item in problems:
            print(" -", item)
        return 1
    print("Validation passed.")
    print("30 unique structures; 6 anchors + 24 representatives; all pass dE/clash prefilter.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
