#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Run the rotigotine 6+24 pair-aware PCA-Tor conformer-selection workflow.

Two modes are provided.

1. ``locked`` (default)
   Reproduces and validates the frozen 30-conformer set used in the current
   manuscript. This is the correct mode for reproducing the reported dataset.

2. ``consensus``
   Re-runs an ECD-blind density-stratified K-means consensus selection from the
   complete prefiltered PCA-Tor feature table. Because this is a stochastic
   sensitivity-analysis mode, it is not expected to reproduce the locked set
   unless all historical implementation details and parameters are identical.

The complete selection space is standardized and contains PCA1-PCA9 plus the
sine/cosine encodings of T1-T6 (21 dimensions). Experimental or calculated
ECD/ORD agreement is never read or used.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Iterable, Sequence

import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from sklearn.preprocessing import StandardScaler
from joblib import Parallel, delayed


DEFAULT_ANCHORS = (1, 2, 9, 10, 14, 16)
DEFAULT_FINAL_REPRESENTATIVES = (
    4, 6, 12, 13, 15, 17, 21, 24, 25, 28, 30, 31,
    34, 58, 84, 108, 127, 139, 156, 158, 200, 339, 360, 625,
)
DEFAULT_SEEDS = tuple(range(2026, 2076))


@dataclass(frozen=True)
class Settings:
    mode: str
    de_max: float
    max_clash_count: int
    anchors: tuple[int, ...]
    n_representatives: int
    k_macro: int
    seeds: tuple[int, ...]
    density_power: float
    energy_scale: float
    energy_weight: float
    center_weight: float
    diversity_weight: float
    random_jitter: float
    n_init: int
    jobs: int


def parse_id_list(text: str) -> tuple[int, ...]:
    values = []
    for token in text.replace(";", ",").split(","):
        token = token.strip()
        if token:
            values.append(int(token))
    if not values:
        raise argparse.ArgumentTypeError("At least one conformer ID is required.")
    if len(values) != len(set(values)):
        raise argparse.ArgumentTypeError("Conformer IDs must be unique.")
    return tuple(values)


def parse_seed_spec(text: str) -> tuple[int, ...]:
    text = text.strip()
    if "-" in text and "," not in text:
        start, end = [int(x.strip()) for x in text.split("-", 1)]
        if end < start:
            raise argparse.ArgumentTypeError("Seed range end must be >= start.")
        return tuple(range(start, end + 1))
    return parse_id_list(text)


def feature_columns(df: pd.DataFrame) -> list[str]:
    cols = [f"PCA{i}" for i in range(1, 10)]
    cols += [f"T{i}_{part}" for i in range(1, 7) for part in ("sin", "cos")]
    missing = [c for c in cols if c not in df.columns]
    if missing:
        raise ValueError(
            "The feature table is missing required 21D PCA-Tor columns: "
            + ", ".join(missing)
        )
    return cols


def load_and_prefilter(path: Path, de_max: float, max_clash_count: int) -> tuple[pd.DataFrame, list[str]]:
    if not path.exists():
        raise FileNotFoundError(f"Feature table not found: {path}")
    df = pd.read_csv(path)
    required = {"Conformer_ID", "dE", "Clash_count"}
    missing = required.difference(df.columns)
    if missing:
        raise ValueError(f"Missing required columns: {sorted(missing)}")

    df = df.copy()
    df["Conformer_ID"] = pd.to_numeric(df["Conformer_ID"], errors="raise").astype(int)
    df["dE"] = pd.to_numeric(df["dE"], errors="raise")
    df["Clash_count"] = pd.to_numeric(df["Clash_count"], errors="raise").astype(int)
    if df["Conformer_ID"].duplicated().any():
        dup = df.loc[df["Conformer_ID"].duplicated(), "Conformer_ID"].tolist()
        raise ValueError(f"Duplicate Conformer_ID values found: {dup[:10]}")

    cols = feature_columns(df)
    for col in cols:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    if df[cols].isna().any().any():
        bad = df[cols].columns[df[cols].isna().any()].tolist()
        raise ValueError(f"NaN/non-numeric values found in PCA-Tor features: {bad}")

    filtered = df[(df["dE"] <= de_max) & (df["Clash_count"] <= max_clash_count)].copy()
    filtered = filtered.sort_values(["dE", "Conformer_ID"]).reset_index(drop=True)
    if filtered.empty:
        raise ValueError("No conformers remain after prefiltering.")
    return filtered, cols


def validate_ids(df: pd.DataFrame, ids: Sequence[int], label: str) -> None:
    available = set(df["Conformer_ID"].astype(int))
    missing = [x for x in ids if x not in available]
    if missing:
        raise ValueError(f"{label} are absent after prefiltering: {missing}")


def largest_remainder_quotas(
    labels: np.ndarray,
    energies: np.ndarray,
    n_slots: int,
    density_power: float,
    energy_scale: float,
) -> dict[int, int]:
    """Allocate slots to K-means regions using density and initial energy.

    Every non-empty region receives one slot when enough slots are available.
    Remaining slots are allocated by the largest-remainder method using:

        weight_j = occupancy_j ** density_power * exp(-median_dE_j / energy_scale)

    This is an operational sampling rule, not a thermodynamic population model.
    """
    clusters = sorted(set(int(x) for x in labels))
    if n_slots < len(clusters):
        # Select only the highest-weight regions if slots are fewer than regions.
        base = {c: 0 for c in clusters}
    else:
        base = {c: 1 for c in clusters}

    stats = {}
    for c in clusters:
        mask = labels == c
        n = int(mask.sum())
        median_de = float(np.median(energies[mask]))
        weight = (n ** density_power) * math.exp(-median_de / max(energy_scale, 1e-12))
        stats[c] = (n, median_de, weight)

    used = sum(base.values())
    remaining = n_slots - used
    if remaining < 0:
        ranked = sorted(clusters, key=lambda c: (-stats[c][2], c))
        return {c: int(c in ranked[:n_slots]) for c in clusters}
    if remaining == 0:
        return base

    total_weight = sum(stats[c][2] for c in clusters)
    if total_weight <= 0:
        raw = {c: remaining / len(clusters) for c in clusters}
    else:
        raw = {c: remaining * stats[c][2] / total_weight for c in clusters}

    floors = {c: int(math.floor(raw[c])) for c in clusters}
    quotas = {c: base[c] + floors[c] for c in clusters}
    left = n_slots - sum(quotas.values())
    ranked_remainders = sorted(clusters, key=lambda c: (-(raw[c] - floors[c]), -stats[c][2], c))
    for c in ranked_remainders[:left]:
        quotas[c] += 1

    # No cluster may receive more representatives than members.
    excess = 0
    for c in clusters:
        n = stats[c][0]
        if quotas[c] > n:
            excess += quotas[c] - n
            quotas[c] = n
    if excess:
        expandable = [c for c in clusters if quotas[c] < stats[c][0]]
        for c in sorted(expandable, key=lambda x: (-stats[x][2], x)):
            if excess == 0:
                break
            capacity = stats[c][0] - quotas[c]
            add = min(capacity, excess)
            quotas[c] += add
            excess -= add
    if sum(quotas.values()) != n_slots:
        raise RuntimeError("Failed to allocate the requested number of representatives.")
    return quotas


def minmax(values: np.ndarray) -> np.ndarray:
    values = np.asarray(values, dtype=float)
    lo = float(np.min(values))
    hi = float(np.max(values))
    if not np.isfinite(lo) or not np.isfinite(hi) or abs(hi - lo) < 1e-14:
        return np.zeros_like(values)
    return (values - lo) / (hi - lo)


def select_within_region(
    member_indices: np.ndarray,
    X_scaled: np.ndarray,
    center: np.ndarray,
    energies: np.ndarray,
    quota: int,
    already_selected_global: list[int],
    rng: np.random.Generator,
    energy_weight: float,
    center_weight: float,
    diversity_weight: float,
    random_jitter: float,
) -> list[int]:
    """Greedy low-energy/diversity selection of real conformers in one region."""
    remaining = list(int(i) for i in member_indices)
    selected_local: list[int] = []
    center_dist = np.linalg.norm(X_scaled[member_indices] - center[None, :], axis=1)
    center_norm = dict(zip(member_indices.tolist(), minmax(center_dist).tolist()))
    energy_norm_values = minmax(energies[member_indices])
    energy_norm = dict(zip(member_indices.tolist(), energy_norm_values.tolist()))

    for _ in range(quota):
        if not remaining:
            break
        references = already_selected_global + selected_local
        scores = []
        for idx in remaining:
            if references:
                d = np.linalg.norm(X_scaled[references] - X_scaled[idx][None, :], axis=1)
                min_diversity_distance = float(np.min(d))
            else:
                min_diversity_distance = 0.0
            # Normalize diversity locally against current remaining candidates.
            scores.append((idx, min_diversity_distance))
        diversity_map = dict(scores)
        div_norm_array = minmax(np.array([diversity_map[i] for i in remaining], dtype=float))
        div_norm = dict(zip(remaining, div_norm_array.tolist()))

        ranked = []
        for idx in remaining:
            score = (
                energy_weight * energy_norm[idx]
                + center_weight * center_norm[idx]
                - diversity_weight * div_norm[idx]
                + random_jitter * float(rng.random())
            )
            ranked.append((score, float(energies[idx]), idx))
        _, _, chosen = min(ranked)
        selected_local.append(chosen)
        remaining.remove(chosen)
    return selected_local


def one_consensus_run(
    candidates: pd.DataFrame,
    cols: Sequence[str],
    anchors: Sequence[int],
    n_representatives: int,
    k_macro: int,
    seed: int,
    density_power: float,
    energy_scale: float,
    energy_weight: float,
    center_weight: float,
    diversity_weight: float,
    random_jitter: float,
    n_init: int,
) -> tuple[list[int], pd.DataFrame]:
    anchor_set = set(int(x) for x in anchors)
    pool = candidates[~candidates["Conformer_ID"].isin(anchor_set)].copy().reset_index(drop=True)
    if len(pool) < n_representatives:
        raise ValueError("Not enough non-anchor candidates for the requested representatives.")
    if k_macro < 1 or k_macro > min(len(pool), n_representatives):
        raise ValueError("k_macro must be between 1 and the number of representative slots.")

    scaler = StandardScaler()
    X_scaled = scaler.fit_transform(pool[list(cols)].to_numpy(dtype=float))
    kmeans = KMeans(n_clusters=k_macro, random_state=seed, n_init=n_init)
    labels = kmeans.fit_predict(X_scaled)
    energies = pool["dE"].to_numpy(dtype=float)
    quotas = largest_remainder_quotas(
        labels, energies, n_representatives, density_power, energy_scale
    )

    rng = np.random.default_rng(seed)
    selected_global_indices: list[int] = []
    region_rows = []
    # Low-energy regions are processed first so that subsequent diversity scores
    # explicitly account for structures already retained elsewhere.
    region_order = sorted(
        quotas,
        key=lambda c: (float(np.median(energies[labels == c])), -int((labels == c).sum()), c),
    )
    for c in region_order:
        members = np.flatnonzero(labels == c)
        chosen = select_within_region(
            members,
            X_scaled,
            kmeans.cluster_centers_[c],
            energies,
            quotas[c],
            selected_global_indices,
            rng,
            energy_weight,
            center_weight,
            diversity_weight,
            random_jitter,
        )
        selected_global_indices.extend(chosen)
        region_rows.append({
            "seed": seed,
            "macro_region": c + 1,
            "occupancy": len(members),
            "median_initial_dE": float(np.median(energies[members])),
            "allocated_slots": quotas[c],
            "selected_ids": ";".join(str(int(pool.iloc[i]["Conformer_ID"])) for i in chosen),
        })

    selected_ids = [int(pool.iloc[i]["Conformer_ID"]) for i in selected_global_indices]
    if len(selected_ids) != n_representatives or len(set(selected_ids)) != n_representatives:
        raise RuntimeError("A consensus run did not produce the requested unique representatives.")
    return selected_ids, pd.DataFrame(region_rows)


def select_consensus(
    candidates: pd.DataFrame,
    cols: Sequence[str],
    settings: Settings,
) -> tuple[list[int], pd.DataFrame, pd.DataFrame]:
    validate_ids(candidates, settings.anchors, "Anchor IDs")
    frequency: Counter[int] = Counter()
    all_region_tables = []
    per_seed_sets: dict[int, set[int]] = {}

    def _run_seed(seed: int):
        selected_ids, region_table = one_consensus_run(
            candidates=candidates,
            cols=cols,
            anchors=settings.anchors,
            n_representatives=settings.n_representatives,
            k_macro=settings.k_macro,
            seed=seed,
            density_power=settings.density_power,
            energy_scale=settings.energy_scale,
            energy_weight=settings.energy_weight,
            center_weight=settings.center_weight,
            diversity_weight=settings.diversity_weight,
            random_jitter=settings.random_jitter,
            n_init=settings.n_init,
        )
        return seed, selected_ids, region_table

    results = Parallel(n_jobs=settings.jobs, prefer="processes")(
        delayed(_run_seed)(seed) for seed in settings.seeds
    )
    for seed, selected_ids, region_table in results:
        frequency.update(selected_ids)
        per_seed_sets[seed] = set(selected_ids)
        all_region_tables.append(region_table)

    pool = candidates[~candidates["Conformer_ID"].isin(settings.anchors)].copy()
    pool["selection_frequency"] = pool["Conformer_ID"].map(frequency).fillna(0).astype(int)
    pool["selection_fraction"] = pool["selection_frequency"] / len(settings.seeds)

    # Final consensus uses frequency first, then initial energy. A max-min
    # diversity tie-breaker is used only among equal-frequency candidates.
    scaler = StandardScaler()
    X = scaler.fit_transform(pool[list(cols)].to_numpy(dtype=float))
    id_to_pos = {int(cid): i for i, cid in enumerate(pool["Conformer_ID"])}
    selected: list[int] = []
    remaining_ids = set(int(x) for x in pool["Conformer_ID"])
    while len(selected) < settings.n_representatives:
        max_freq = max(frequency.get(cid, 0) for cid in remaining_ids)
        tied = [cid for cid in remaining_ids if frequency.get(cid, 0) == max_freq]
        if len(tied) == 1:
            chosen = tied[0]
        elif not selected:
            chosen = min(
                tied,
                key=lambda cid: (
                    float(pool.iloc[id_to_pos[cid]]["dE"]), cid
                ),
            )
        else:
            selected_positions = [id_to_pos[cid] for cid in selected]
            ranked = []
            for cid in tied:
                pos = id_to_pos[cid]
                min_distance = float(np.min(np.linalg.norm(X[selected_positions] - X[pos], axis=1)))
                ranked.append((
                    -min_distance,
                    float(pool.iloc[pos]["dE"]),
                    cid,
                ))
            chosen = min(ranked)[2]
        selected.append(chosen)
        remaining_ids.remove(chosen)

    consensus_table = pool.sort_values(
        ["selection_frequency", "dE", "Conformer_ID"],
        ascending=[False, True, True],
    ).reset_index(drop=True)
    return selected, consensus_table, pd.concat(all_region_tables, ignore_index=True)


def export_sdf_records(sdf_path: Path, selected_ids: Sequence[int], out_path: Path) -> None:
    if not sdf_path.exists():
        raise FileNotFoundError(f"SDF file not found: {sdf_path}")
    text = sdf_path.read_text(encoding="utf-8", errors="ignore")
    records = [x.strip() + "\n$$$$\n" for x in text.split("$$$$") if x.strip()]
    selected_records = []
    for cid in selected_ids:
        if cid < 1 or cid > len(records):
            raise ValueError(f"Conformer_ID {cid} is outside the SDF record range 1-{len(records)}")
        selected_records.append(records[cid - 1])
    out_path.write_text("".join(selected_records), encoding="utf-8")


def write_outputs(
    candidates: pd.DataFrame,
    anchors: Sequence[int],
    representatives: Sequence[int],
    outdir: Path,
    settings: Settings,
    consensus_table: pd.DataFrame | None = None,
    region_table: pd.DataFrame | None = None,
    source_sdf: Path | None = None,
) -> None:
    outdir.mkdir(parents=True, exist_ok=True)
    final_ids = list(anchors) + list(representatives)
    validate_ids(candidates, final_ids, "Final selected IDs")
    if len(final_ids) != 30 or len(set(final_ids)) != 30:
        raise ValueError("The final set must contain 30 unique conformers (6 anchors + 24 representatives).")

    indexed = candidates.set_index("Conformer_ID", drop=False)
    rows = []
    for order, cid in enumerate(final_ids, start=1):
        row = indexed.loc[cid].to_dict()
        row["Final_order"] = order
        row["Selection_stage"] = "paired_anchor" if cid in set(anchors) else "PCA_Tor_representative"
        if cid in anchors:
            row["Anchor_pair"] = anchors.index(cid) // 2 + 1
        else:
            row["Anchor_pair"] = ""
        rows.append(row)
    selected_df = pd.DataFrame(rows)

    preferred = [
        "Final_order", "Conformer_ID", "Selection_stage", "Anchor_pair", "dE",
        "Clash_count", "Clash_overlap_sum",
    ]
    preferred += [f"PCA{i}" for i in range(1, 10)]
    preferred += [f"T{i}_deg" for i in range(1, 7) if f"T{i}_deg" in selected_df.columns]
    remaining = [c for c in selected_df.columns if c not in preferred]
    selected_df[preferred + remaining].to_csv(outdir / "selected_conformers.csv", index=False)

    with (outdir / "selected_ids.txt").open("w", encoding="utf-8") as f:
        f.write("Anchors: " + ", ".join(map(str, anchors)) + "\n")
        f.write("Representatives: " + ", ".join(map(str, representatives)) + "\n")
        f.write("Final 30: " + ", ".join(map(str, final_ids)) + "\n")

    manifest_rows = []
    for order, cid in enumerate(final_ids, start=1):
        manifest_rows.append({
            "final_order": order,
            "output_name": f"conf_{order}",
            "MOE_Conformer_ID": cid,
            "selection_stage": "pair_aware_low_initial_dE_anchor" if cid in anchors else "density_stratified_PCA_Tor_fill",
            "anchor_pair": (anchors.index(cid) // 2 + 1) if cid in anchors else "",
            "initial_dE_kcal_mol": float(indexed.loc[cid, "dE"]),
        })
    pd.DataFrame(manifest_rows).to_csv(outdir / "selection_manifest.csv", index=False)

    (outdir / "run_parameters.json").write_text(
        json.dumps(asdict(settings), indent=2, ensure_ascii=False), encoding="utf-8"
    )
    if consensus_table is not None:
        consensus_table.to_csv(outdir / "selection_frequency.csv", index=False)
    if region_table is not None:
        region_table.to_csv(outdir / "macroregion_allocations.csv", index=False)
    if source_sdf is not None:
        export_sdf_records(source_sdf, final_ids, outdir / "selected_conformers.sdf")


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description="Run or reproduce the rotigotine 6+24 PCA-Tor conformer-selection workflow.",
    )
    p.add_argument("--feature-table", type=Path, required=True, help="PCA-Tor feature CSV.")
    p.add_argument("--output-dir", type=Path, default=Path("selection_output"))
    p.add_argument("--mode", choices=("locked", "consensus"), default="locked")
    p.add_argument("--sdf", type=Path, default=None, help="Optional original 1758-record SDF for selected-SDF export.")
    p.add_argument("--de-max", type=float, default=5.0)
    p.add_argument("--max-clash-count", type=int, default=0)
    p.add_argument("--anchors", type=parse_id_list, default=DEFAULT_ANCHORS)
    p.add_argument("--representative-count", type=int, default=24)
    p.add_argument("--k-macro", type=int, default=16)
    p.add_argument("--seeds", type=parse_seed_spec, default=DEFAULT_SEEDS, help="Range such as 2026-2075 or comma-separated seeds.")
    p.add_argument("--density-power", type=float, default=0.5)
    p.add_argument("--energy-scale", type=float, default=2.0, help="Operational initial-energy scale for regional slot allocation, kcal mol-1.")
    p.add_argument("--energy-weight", type=float, default=0.55)
    p.add_argument("--center-weight", type=float, default=0.45)
    p.add_argument("--diversity-weight", type=float, default=0.70)
    p.add_argument("--random-jitter", type=float, default=0.08)
    p.add_argument("--n-init", type=int, default=5, help="K-means initializations per seed.")
    p.add_argument("--jobs", type=int, default=1, help="Parallel seed jobs; use -1 for all available cores.")
    return p


def main() -> int:
    args = build_parser().parse_args()
    anchors = tuple(args.anchors)
    if len(anchors) != 6:
        raise SystemExit("Exactly six anchor IDs are required for the 6+24 workflow.")
    if args.representative_count != 24:
        raise SystemExit("The reported 6+24 workflow requires exactly 24 representatives.")

    settings = Settings(
        mode=args.mode,
        de_max=args.de_max,
        max_clash_count=args.max_clash_count,
        anchors=anchors,
        n_representatives=args.representative_count,
        k_macro=args.k_macro,
        seeds=tuple(args.seeds),
        density_power=args.density_power,
        energy_scale=args.energy_scale,
        energy_weight=args.energy_weight,
        center_weight=args.center_weight,
        diversity_weight=args.diversity_weight,
        random_jitter=args.random_jitter,
        n_init=args.n_init,
        jobs=args.jobs,
    )
    candidates, cols = load_and_prefilter(
        args.feature_table, args.de_max, args.max_clash_count
    )
    validate_ids(candidates, anchors, "Anchor IDs")

    if args.mode == "locked":
        representatives = list(DEFAULT_FINAL_REPRESENTATIVES)
        consensus_table = None
        region_table = None
    else:
        representatives, consensus_table, region_table = select_consensus(
            candidates, cols, settings
        )

    write_outputs(
        candidates=candidates,
        anchors=anchors,
        representatives=representatives,
        outdir=args.output_dir,
        settings=settings,
        consensus_table=consensus_table,
        region_table=region_table,
        source_sdf=args.sdf,
    )

    print(f"Prefiltered candidates: {len(candidates)}")
    print("Anchors:", ", ".join(map(str, anchors)))
    print("Representatives:", ", ".join(map(str, representatives)))
    print("Final set:", ", ".join(map(str, list(anchors) + list(representatives))))
    print(f"Outputs written to: {args.output_dir.resolve()}")
    if args.mode == "consensus":
        frozen = set(DEFAULT_FINAL_REPRESENTATIVES)
        rerun = set(representatives)
        intersection = len(frozen & rerun)
        union = len(frozen | rerun)
        print(f"Overlap with frozen 24 representatives: {intersection}/24")
        print(f"Jaccard similarity: {intersection / union:.3f}")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise
