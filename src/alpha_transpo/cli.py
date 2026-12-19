"""Unified CLI for the AlphaGenome Retrotransposon Regulatory Screen."""

from __future__ import annotations

import argparse
import json
import logging
import sys
from pathlib import Path

from alpha_transpo.aggregate import run_aggregation
from alpha_transpo.atlas_prescreen import run_atlas_prescreen
from alpha_transpo.catalog import build_hg38_catalog
from alpha_transpo.config import CACHE_DIR, PILOT_DIR, RESULTS_DIR
from alpha_transpo.dissect import run_dissection_and_report
from alpha_transpo.perturb import (
    probe_live_api,
    run_stage2_perturbations,
    run_two_pass_stage2,
)
from alpha_transpo.pilot import build_pilot_cohort
from alpha_transpo.tier5 import (
    TIER5_DIR,
    build_tier5_cohort,
    select_stage2_candidates_from_stage1,
)


def _setup_logging(verbose: bool) -> None:
    logging.basicConfig(
        level=logging.DEBUG if verbose else logging.INFO,
        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
        datefmt="%H:%M:%S",
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="alpha-transpo",
        description="AlphaGenome genome-wide regulatory screen for human retrotransposons.",
    )
    parser.add_argument("-v", "--verbose", action="store_true")
    sub = parser.add_subparsers(dest="command", required=True)

    sub.add_parser("probe-api", help="Verify AlphaGenome DNA + Atlas APIs and MNV length limits.")

    p_cat = sub.add_parser("build-catalog", help="Build full genome-wide hg38 retrotransposon catalog.")
    p_cat.add_argument("--force", action="store_true")

    p_pil = sub.add_parser("select-pilot", help="Select ~36-copy calibrated pilot cohort.")
    p_pil.add_argument("--seed", type=int, default=2026)

    p_t5 = sub.add_parser("build-tier5", help="Build 25,000-copy Tier 5 novel-discovery cohort.")
    p_t5.add_argument("--total", type=int, default=25_000)
    p_t5.add_argument("--seed", type=int, default=202605)

    p_s1 = sub.add_parser("prescreen", help="Run Stage 1 parallel Atlas AVI pre-screen.")
    p_s1.add_argument("--cohort", type=Path, default=PILOT_DIR / "pilot_cohort.parquet")
    p_s1.add_argument("--output-dir", type=Path, default=RESULTS_DIR / "pilot")
    p_s1.add_argument("--cache-subdir", type=str, default="stage1_atlas_chunks")
    p_s1.add_argument("--workers", type=int, default=4)
    p_s1.add_argument("--chunk-size", type=int, default=500)
    p_s1.add_argument("--hotspot-min-phred", type=float, default=15.0)
    p_s1.add_argument("--force", action="store_true")

    p_t5_sel = sub.add_parser(
        "select-tier5-stage2",
        help="Select diverse Stage 2 candidates across all 8 functionalities + non-cCRE novel hits.",
    )
    p_t5_sel.add_argument("--cohort", type=Path, default=TIER5_DIR / "tier5_cohort.parquet")
    p_t5_sel.add_argument(
        "--stage1-summary", type=Path, default=RESULTS_DIR / "tier5" / "stage1_atlas_summary.parquet"
    )
    p_t5_sel.add_argument(
        "--stage1-func",
        type=Path,
        default=RESULTS_DIR / "tier5" / "stage1_atlas_by_functionality.parquet",
    )
    p_t5_sel.add_argument("--output", type=Path, default=TIER5_DIR / "tier5_stage2_candidates.parquet")
    p_t5_sel.add_argument("--top-overall", type=int, default=400)
    p_t5_sel.add_argument("--top-per-func", type=int, default=160)
    p_t5_sel.add_argument("--top-non-ccre", type=int, default=250)
    p_t5_sel.add_argument("--n-neg", type=int, default=100)

    p_s2 = sub.add_parser("perturb", help="Run Stage 2 1Mb dinucleotide-shuffle perturbations.")
    p_s2.add_argument("--cohort", type=Path, default=PILOT_DIR / "pilot_cohort.parquet")
    p_s2.add_argument(
        "--stage1-summary", type=Path, default=RESULTS_DIR / "pilot" / "stage1_atlas_summary.parquet"
    )
    p_s2.add_argument("--cache-dir", type=Path, default=CACHE_DIR / "stage2_perturb")
    p_s2.add_argument("--seeds", type=int, default=3)
    p_s2.add_argument("--workers", type=int, default=4)
    p_s2.add_argument("--max-window-bp", type=int, default=1500)
    p_s2.add_argument("--force", action="store_true")

    p_s2_tp = sub.add_parser(
        "perturb-two-pass",
        help="Run Stage 2 two-pass (K=1 triage -> K=3 confirmation on top hits + neg controls).",
    )
    p_s2_tp.add_argument("--cohort", type=Path, default=TIER5_DIR / "tier5_stage2_candidates.parquet")
    p_s2_tp.add_argument(
        "--stage1-summary", type=Path, default=RESULTS_DIR / "tier5" / "stage1_atlas_summary.parquet"
    )
    p_s2_tp.add_argument("--cache-dir", type=Path, default=CACHE_DIR / "tier5_stage2")
    p_s2_tp.add_argument("--confirm-cohort", type=Path, default=TIER5_DIR / "tier5_stage2_confirmed.parquet")
    p_s2_tp.add_argument("--workers", type=int, default=4)
    p_s2_tp.add_argument("--confirm-top-n", type=int, default=400)
    p_s2_tp.add_argument("--max-window-bp", type=int, default=1500)

    p_agg = sub.add_parser("aggregate", help="Aggregate Stage 2 results separated by tissue x functionality.")
    p_agg.add_argument("--cohort", type=Path, default=PILOT_DIR / "pilot_cohort.parquet")
    p_agg.add_argument(
        "--stage1-summary", type=Path, default=RESULTS_DIR / "pilot" / "stage1_atlas_summary.parquet"
    )
    p_agg.add_argument("--cache-dir", type=Path, default=CACHE_DIR / "stage2_perturb")
    p_agg.add_argument("--output-dir", type=Path, default=RESULTS_DIR / "pilot")
    p_agg.add_argument("--seeds", type=int, default=3)
    p_agg.add_argument("--min-seeds", type=int, default=1)

    p_dis = sub.add_parser("dissect", help="Run Stage 3 visualizations, ISM, v2 follow-up, and report.")
    p_dis.add_argument("--results-dir", type=Path, default=RESULTS_DIR / "pilot")
    p_dis.add_argument("--cache-dir", type=Path, default=CACHE_DIR / "stage2_perturb")
    p_dis.add_argument("--top-n", type=int, default=5)
    p_dis.add_argument("--top-n-v2", type=int, default=10)
    p_dis.add_argument("--report-name", type=str, default="pilot_report.md")

    args = parser.parse_args(argv)
    _setup_logging(args.verbose)

    if args.command == "probe-api":
        res = probe_live_api()
        print(json.dumps(res, indent=2))
    elif args.command == "build-catalog":
        out = build_hg38_catalog(force_rebuild=args.force)
        print(f"Catalog ready: {out}")
    elif args.command == "select-pilot":
        out = build_pilot_cohort(seed=args.seed)
        print(f"Pilot cohort ready: {out}")
    elif args.command == "build-tier5":
        out = build_tier5_cohort(total_target=args.total, seed=args.seed)
        print(f"Tier 5 cohort ready: {out}")
    elif args.command == "prescreen":
        s1_sum, s1_func = run_atlas_prescreen(
            args.cohort,
            output_dir=args.output_dir,
            cache_subdir=args.cache_subdir,
            workers=args.workers,
            chunk_size=args.chunk_size,
            hotspot_track_min_phred=args.hotspot_min_phred,
            force=args.force,
        )
        print(f"Stage 1 outputs: {s1_sum}, {s1_func}")
    elif args.command == "select-tier5-stage2":
        out = select_stage2_candidates_from_stage1(
            args.cohort,
            args.stage1_summary,
            args.stage1_func,
            output_path=args.output,
            top_overall=args.top_overall,
            top_per_functionality=args.top_per_func,
            top_non_ccre_novel=args.top_non_ccre,
            n_negative_controls=args.n_neg,
        )
        print(f"Stage 2 candidate cohort ready: {out}")
    elif args.command == "perturb":
        cache_dir = run_stage2_perturbations(
            args.cohort,
            stage1_summary_path=args.stage1_summary,
            cache_dir=args.cache_dir,
            n_seeds=args.seeds,
            workers=args.workers,
            max_window_bp=args.max_window_bp,
            force=args.force,
        )
        print(f"Stage 2 cache ready: {cache_dir}")
    elif args.command == "perturb-two-pass":
        cache_dir, conf_path = run_two_pass_stage2(
            args.cohort,
            stage1_summary_path=args.stage1_summary,
            cache_dir=args.cache_dir,
            confirm_cohort_path=args.confirm_cohort,
            workers=args.workers,
            max_window_bp=args.max_window_bp,
            confirm_top_n=args.confirm_top_n,
        )
        print(f"Two-pass Stage 2 complete. Cache: {cache_dir}, Confirmed cohort: {conf_path}")
    elif args.command == "aggregate":
        saved = run_aggregation(
            args.cohort,
            stage1_summary_path=args.stage1_summary,
            stage2_cache_dir=args.cache_dir,
            output_dir=args.output_dir,
            n_seeds=args.seeds,
            min_seeds_filter=args.min_seeds,
        )
        print(json.dumps({k: str(v) for k, v in saved.items()}, indent=2))
    elif args.command == "dissect":
        rep = run_dissection_and_report(
            results_dir=args.results_dir,
            stage2_cache_dir=args.cache_dir,
            top_n_dissect=args.top_n,
            top_n_v2=args.top_n_v2,
            report_name=args.report_name,
        )
        print(f"Report ready: {rep}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
