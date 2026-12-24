"""Stage 2: Tissue-agnostic 1 Mb dinucleotide-shuffle perturbation (parallel + two-pass K=1 -> K=3)."""

from __future__ import annotations

import json
import logging
import threading
import time
from collections.abc import Sequence
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import polars as pl
from tqdm import tqdm

from alpha_transpo.config import (
    CACHE_DIR,
    DIFFERENTIAL_SCORER_KEYS,
    create_dna_client,
    ensure_dirs,
    map_output_type_to_functionality,
    retry_with_backoff,
)
from alpha_transpo.sequence import (
    deterministic_seed_for_te,
    dinuc_shuffle,
    fetch_hg38_sequence,
)

logger = logging.getLogger(__name__)

_THREAD_LOCAL = threading.local()


def _get_thread_dna_client() -> Any:
    client = getattr(_THREAD_LOCAL, "dna_client", None)
    if client is None:
        client = create_dna_client()
        _THREAD_LOCAL.dna_client = client
    return client


def _safe_cache_name(te_id: str) -> str:
    return te_id.replace(":", "_").replace("/", "_")


def get_differential_scorers() -> list[Any]:
    """Return all 12 recommended differential AlphaGenome v1 scorers."""
    from alphagenome.models.v1 import variant_scorers

    return [
        variant_scorers.RECOMMENDED_VARIANT_SCORERS[k]
        for k in DIFFERENTIAL_SCORER_KEYS
        if k in variant_scorers.RECOMMENDED_VARIANT_SCORERS
    ]


def probe_live_api(
    *,
    test_lengths: tuple[int, ...] = (200, 500, 1000, 1500),
) -> dict[str, Any]:
    """Verify live AlphaGenome DNA client, Atlas client, metadata, and max supported MNV length."""
    from alphagenome.data import genome
    from alphagenome.models.v1 import dna_client, variant_scorers

    from alpha_transpo.config import create_atlas_client

    ensure_dirs()
    results: dict[str, Any] = {"mnv_lengths": {}}

    atlas_client = create_atlas_client()
    t0 = time.perf_counter()
    atlas_res = retry_with_backoff(
        lambda: atlas_client.query_interval(
            genome.Interval("chr1", 159062500, 159062600),
            requested_scorers=["AVI_SCORE", "AVI_SCORE_FEATURE_IMPORTANCE"],
        ),
        label="Atlas probe",
    )
    results["atlas_ok"] = "AVI_SCORE" in atlas_res
    results["atlas_latency_s"] = round(time.perf_counter() - t0, 2)

    dna_model = create_dna_client()
    t0 = time.perf_counter()
    meta = retry_with_backoff(
        lambda: dna_model.output_metadata(), label="output_metadata probe"
    )
    meta_df = meta.concatenate()
    results["metadata_tracks"] = int(len(meta_df))
    results["metadata_unique_biosamples"] = int(
        meta_df["biosample_name"].dropna().nunique()
    )
    results["metadata_unique_ontologies"] = int(
        meta_df["ontology_curie"].dropna().nunique()
    )
    results["metadata_latency_s"] = round(time.perf_counter() - t0, 2)

    meta_keep = [
        c
        for c in (
            "name",
            "output_type",
            "biosample_name",
            "biosample_type",
            "biosample_life_stage",
            "ontology_curie",
            "histone_mark",
            "transcription_factor",
            "Assay title",
        )
        if c in meta_df.columns
    ]
    meta_save = meta_df[meta_keep].copy()
    for c in meta_save.columns:
        meta_save[c] = meta_save[c].astype(str)
    meta_save.to_parquet(CACHE_DIR / "alphagenome_track_metadata.parquet", index=False)

    probe_scorers = [
        variant_scorers.RECOMMENDED_VARIANT_SCORERS["RNA_SEQ"],
        variant_scorers.RECOMMENDED_VARIANT_SCORERS["DNASE"],
    ]
    max_ok_len = 0
    for length in test_lengths:
        start0 = 159062000
        end0 = start0 + length
        wt = fetch_hg38_sequence("chr1", start0, end0)
        shuf = dinuc_shuffle(wt, seed=1234)
        variant = genome.Variant(
            chromosome="chr1",
            position=start0 + 1,
            reference_bases=wt,
            alternate_bases=shuf,
        )
        interval = variant.reference_interval.resize(dna_client.SEQUENCE_LENGTH_1MB)
        t0 = time.perf_counter()
        try:
            scores = retry_with_backoff(
                lambda iv=interval, v=variant: dna_model.score_variant(
                    interval=iv, variant=v, variant_scorers=probe_scorers
                ),
                max_retries=2,
                label=f"MNV probe {length}bp",
            )
            tidy = variant_scorers.tidy_scores(scores, match_gene_strand=True)
            dt = round(time.perf_counter() - t0, 2)
            results["mnv_lengths"][str(length)] = {
                "ok": True,
                "latency_s": dt,
                "tidy_rows": int(len(tidy)) if tidy is not None else 0,
            }
            max_ok_len = length
        except Exception as exc:
            results["mnv_lengths"][str(length)] = {
                "ok": False,
                "error": f"{type(exc).__name__}: {str(exc)[:200]}",
            }
            break

    results["max_verified_mnv_len"] = max_ok_len
    probe_file = CACHE_DIR / "api_probe.json"
    probe_file.write_text(json.dumps(results, indent=2), encoding="utf-8")
    return results


def choose_perturbation_window(
    start0: int,
    end0: int,
    *,
    max_window_bp: int = 1500,
    hotspot_pos_1based: int | None = None,
) -> tuple[int, int]:
    """Select the 0-based half-open [p_start, p_end) sequence span to perturb."""
    te_len = end0 - start0
    if te_len <= max_window_bp:
        return start0, end0

    if hotspot_pos_1based is not None and start0 < hotspot_pos_1based <= end0:
        center0 = hotspot_pos_1based - 1
    else:
        center0 = start0 + te_len // 2

    half = max_window_bp // 2
    p_start = max(start0, center0 - half)
    p_end = min(end0, p_start + max_window_bp)
    p_start = max(start0, p_end - max_window_bp)
    return int(p_start), int(p_end)


CACHE_SCHEMA_VERSION = 2

_CACHE_STR_COLS: tuple[str, ...] = (
    "functionality",
    "output_type_str",
    "variant_scorer",
    "biosample_name",
    "biosample_type",
    "ontology_curie",
    "gene_name",
    "gene_id",
    "gene_type",
    "histone_mark",
    "transcription_factor",
    "track_name",
    "track_strand",
    "junction",
)


def functionality_for_scorer(variant_scorer: str, output_type: str) -> str:
    """Map a scored row to one of the 8 functionalities.

    The scorer identity takes precedence over ``output_type``: ``PolyadenylationScorer``
    reports ``output_type == RNA_SEQ`` and would otherwise be pooled with the
    ``GeneMaskLFCScorer`` gene-expression scores, which are on a different scale.
    """
    if "polyadenylation" in str(variant_scorer).lower():
        return "polyadenylation"
    return map_output_type_to_functionality(output_type)


def _compact_tidy_scores(
    tidy_df: pd.DataFrame,
    *,
    min_abs_raw: float = 0.05,
    keep_top_per_scorer: int = 25,
) -> pd.DataFrame:
    """Keep all rows above the storage floor plus the top rows per scorer.

    Rows below the floor are dropped only to bound storage; downstream aggregation treats a
    missing (TE, track) row as an effect of ~0 (|raw| < floor), never as "not measured".
    Every column needed to identify a track uniquely (scorer, track name, strand, junction)
    is kept so that distinct tracks are never merged during aggregation.
    """
    if tidy_df is None or tidy_df.empty:
        return pd.DataFrame()

    df = tidy_df.copy()
    if "gene_name" not in df.columns:
        df["gene_name"] = df["gene_symbol"] if "gene_symbol" in df.columns else ""
    if "track_name" not in df.columns:
        df["track_name"] = df["name"] if "name" in df.columns else ""
    defaults = {
        "gene_id": "",
        "gene_type": "",
        "biosample_name": "",
        "biosample_type": "",
        "ontology_curie": "",
        "histone_mark": "",
        "transcription_factor": "",
        "track_strand": "",
        "variant_scorer": "",
    }
    for col, default in defaults.items():
        if col not in df.columns:
            df[col] = default

    if "junction_Start" in df.columns and "junction_End" in df.columns:
        has_j = df["junction_Start"].notna() & df["junction_End"].notna()
        junction = pd.Series("", index=df.index, dtype=object)
        junction[has_j] = (
            df.loc[has_j, "junction_Start"].astype("int64").astype(str)
            + "-"
            + df.loc[has_j, "junction_End"].astype("int64").astype(str)
        )
        df["junction"] = junction
    else:
        df["junction"] = ""

    df["variant_scorer"] = df["variant_scorer"].astype(str)
    df["output_type_str"] = (
        df["output_type"].astype(str).str.replace("OutputType.", "", regex=False)
    )
    df["functionality"] = [
        functionality_for_scorer(vs, ot)
        for vs, ot in zip(df["variant_scorer"], df["output_type_str"])
    ]
    df["raw_score"] = pd.to_numeric(df["raw_score"], errors="coerce")
    df = df[df["raw_score"].notna()].copy()
    df["quantile_score"] = pd.to_numeric(df["quantile_score"], errors="coerce")
    df["abs_raw"] = df["raw_score"].abs()

    # Use a tighter storage floor for CONTACT_MAPS (smaller raw scale) and min_abs_raw for others.
    floor = np.where(df["functionality"] == "chromatin_3d", 0.015, min_abs_raw)
    df["_rank_in_scorer"] = df.groupby("variant_scorer")["abs_raw"].rank(
        ascending=False, method="first"
    )
    keep_mask = (df["abs_raw"] >= floor) | (df["_rank_in_scorer"] <= keep_top_per_scorer)
    out = df.loc[keep_mask].copy()

    out = out[[*_CACHE_STR_COLS, "raw_score", "quantile_score"]]
    for c in _CACHE_STR_COLS:
        out[c] = out[c].fillna("").astype(str)
    return out


def perturb_single_te(
    dna_model: Any,
    row: dict[str, Any],
    *,
    scorers: list[Any],
    n_seeds: int = 3,
    seed_indices: Sequence[int] | None = None,
    max_window_bp: int = 1500,
    hotspot_pos_1based: int | None = None,
    min_abs_raw: float = 0.05,
) -> pd.DataFrame:
    """Run dinucleotide-shuffled 1 Mb perturbations across all 12 scorers and all tissues."""
    from alphagenome.data import genome
    from alphagenome.models.v1 import dna_client, variant_scorers

    te_id = str(row["te_id"])
    chrom = str(row["chrom"])
    start0 = int(row["start"])
    end0 = int(row["end"])

    p_start, p_end = choose_perturbation_window(
        start0,
        end0,
        max_window_bp=max_window_bp,
        hotspot_pos_1based=hotspot_pos_1based,
    )
    wt_seq = fetch_hg38_sequence(chrom, p_start, p_end)
    if "N" in wt_seq:
        logger.warning("Skipping %s: reference sequence contains N bases.", te_id)
        return pd.DataFrame()

    reps = list(seed_indices) if seed_indices is not None else list(range(n_seeds))
    seed_frames: list[pd.DataFrame] = []
    for rep_idx in reps:
        seed = deterministic_seed_for_te(te_id, rep_idx)
        shuf_seq = dinuc_shuffle(wt_seq, seed=seed)
        variant = genome.Variant(
            chromosome=chrom,
            position=p_start + 1,
            reference_bases=wt_seq,
            alternate_bases=shuf_seq,
        )
        interval = variant.reference_interval.resize(dna_client.SEQUENCE_LENGTH_1MB)
        t0 = time.perf_counter()
        scores_list = retry_with_backoff(
            lambda iv=interval, v=variant: dna_model.score_variant(
                interval=iv, variant=v, variant_scorers=scorers
            ),
            label=f"score_variant {te_id} rep={rep_idx}",
        )
        elapsed = time.perf_counter() - t0

        all_tidy = []
        for adata in scores_list:
            tdf = variant_scorers.tidy_scores([adata], match_gene_strand=True)
            if tdf is not None and not tdf.empty:
                all_tidy.append(tdf)
        if not all_tidy:
            continue

        merged = pd.concat(all_tidy, ignore_index=True)
        compact = _compact_tidy_scores(merged, min_abs_raw=min_abs_raw)
        compact["te_id"] = te_id
        compact["rep_idx"] = int(rep_idx)
        compact["seed"] = int(seed)
        compact["perturbed_start0"] = int(p_start)
        compact["perturbed_end0"] = int(p_end)
        compact["perturbed_len"] = int(p_end - p_start)
        compact["storage_floor"] = min_abs_raw
        compact["api_elapsed_s"] = round(elapsed, 2)
        seed_frames.append(compact)

    if not seed_frames:
        return pd.DataFrame()
    return pd.concat(seed_frames, ignore_index=True)


def _compatible_cache(df: pd.DataFrame, tid: str, span: tuple[int, int], floor: float) -> bool:
    required = {"te_id", "variant_scorer", "perturbed_start0", "perturbed_end0",
                "perturbed_len", "rep_idx", "seed"}
    if df.empty or not required.issubset(df) or df[list(required)].isna().any().any():
        return False
    if not (df.te_id.eq(tid).all() and df.variant_scorer.ne("").all()
            and df.perturbed_start0.eq(span[0]).all() and df.perturbed_end0.eq(span[1]).all()
            and df.perturbed_len.eq(span[1] - span[0]).all()):
        return False
    if "storage_floor" in df:
        if not df.storage_floor.eq(floor).all():
            return False
    elif floor != 0.05:
        return False
    return all(int(seed) == deterministic_seed_for_te(tid, int(rep))
               for rep, seed in df[["rep_idx", "seed"]].drop_duplicates().itertuples(index=False))


def run_stage2_perturbations(
    cohort_path: Path,
    *,
    stage1_summary_path: Path | None = None,
    cache_dir: Path | None = None,
    n_seeds: int = 3,
    seed_indices: Sequence[int] | None = None,
    workers: int = 4,
    max_window_bp: int = 1500,
    min_abs_raw: float = 0.05,
    force: bool = False,
) -> Path:
    """Run Stage 2 perturbations in parallel with per-TE checkpointing.

    ``seed_indices`` selects explicit replicate indices (default ``range(n_seeds)``).
    """
    ensure_dirs()
    c_dir = cache_dir or (CACHE_DIR / "stage2_perturb")
    c_dir.mkdir(parents=True, exist_ok=True)

    cohort_df = pl.read_parquet(cohort_path)
    hotspot_map: dict[str, int] = {}
    if stage1_summary_path:
        s1 = pl.read_parquet(stage1_summary_path, columns=["te_id", "hotspot_pos_1based"])
        if s1["te_id"].n_unique() != len(s1):
            raise ValueError("Stage 1 has duplicate IDs")
        for r in s1.iter_rows(named=True):
            if r.get("hotspot_pos_1based"):
                hotspot_map[str(r["te_id"])] = int(r["hotspot_pos_1based"])

    probe_file = CACHE_DIR / "api_probe.json"
    if probe_file.exists():
        probe = json.loads(probe_file.read_text(encoding="utf-8"))
        probed_max = int(probe.get("max_verified_mnv_len", 0))
        if probed_max > 0 and max_window_bp > probed_max:
            max_window_bp = probed_max

    if stage1_summary_path:
        for tid, start, end in cohort_df.select("te_id", "start", "end").iter_rows():
            if end - start > max_window_bp and not start < hotspot_map.get(tid, 0) <= end:
                raise ValueError(f"{tid}: missing or invalid Stage 1 hotspot for long copy")
    scorers = get_differential_scorers()
    rows = cohort_df.to_dicts()
    target_reps = set(seed_indices) if seed_indices is not None else set(range(n_seeds))

    def _process_one(row: dict[str, Any]) -> bool:
        te_id = str(row["te_id"])
        cache_file = c_dir / f"{_safe_cache_name(te_id)}.parquet"
        existing_df = pd.DataFrame()
        done_reps: set[int] = set()
        if cache_file.exists() and not force:
            existing_df = pd.read_parquet(cache_file)
            span = choose_perturbation_window(int(row["start"]), int(row["end"]),
                max_window_bp=max_window_bp, hotspot_pos_1based=hotspot_map.get(te_id))
            if not _compatible_cache(existing_df, te_id, span, min_abs_raw):
                existing_df = pd.DataFrame()
            elif "storage_floor" not in existing_df:
                existing_df["storage_floor"] = 0.05
            if not existing_df.empty and "rep_idx" in existing_df.columns:
                done_reps = set(int(x) for x in existing_df["rep_idx"].unique())
        missing_reps = sorted(target_reps - done_reps)
        if not missing_reps:
            return True

        client = _get_thread_dna_client()
        new_df = perturb_single_te(
            client,
            row,
            scorers=scorers,
            seed_indices=missing_reps,
            max_window_bp=max_window_bp,
            hotspot_pos_1based=hotspot_map.get(te_id),
            min_abs_raw=min_abs_raw,
        )
        combined = (
            pd.concat([existing_df, new_df], ignore_index=True)
            if not existing_df.empty
            else new_df
        )
        if not combined.empty and target_reps.issubset(set(combined.rep_idx)):
            tmp = cache_file.with_suffix(".parquet.tmp")
            combined.to_parquet(tmp, index=False)
            tmp.replace(cache_file)
            return True
        return False

    completed = 0
    if workers <= 1:
        for row in tqdm(rows, desc=f"Stage 2: 1Mb perturb (K={n_seeds}, 1w)"):
            try:
                if _process_one(row):
                    completed += 1
            except Exception as exc:
                logger.error("Stage 2 failed for %s: %s", row.get("te_id"), exc)
    else:
        with ThreadPoolExecutor(max_workers=workers) as ex:
            futures = {ex.submit(_process_one, r): r.get("te_id") for r in rows}
            for fut in tqdm(
                as_completed(futures),
                total=len(futures),
                desc=f"Stage 2: 1Mb perturb (K={n_seeds}, {workers}w)",
                mininterval=2.0,
            ):
                try:
                    if fut.result():
                        completed += 1
                except Exception as exc:
                    logger.error("Stage 2 failed for %s: %s", futures[fut], exc)

    if completed != len(rows):
        raise RuntimeError(f"Only {completed}/{len(rows)} Stage 2 caches completed. Resume before aggregation.")
    logger.info("Stage 2 complete: %d/%d TE copies cached in %s.", completed, len(rows), c_dir)
    return c_dir


def run_two_pass_stage2(
    cohort_path: Path,
    *,
    stage1_summary_path: Path | None = None,
    cache_dir: Path,
    confirm_cohort_path: Path,
    workers: int = 4,
    max_window_bp: int = 1500,
    confirm_top_n: int = 400,
) -> tuple[Path, Path]:
    """Two-pass Stage 2:
    Pass 2a: Fast K=1 triage (seed 0) across all Stage 2 candidates.
    Pass 2b: K=3 confirmation on top triage hits + all negative controls using FRESH seeds
             1-3. Seed 0 is used only for selection and must be excluded from the confirmation
             statistic (``aggregate --skip-triage-seed``); otherwise selected copies carry a
             winner's-curse bias that the unselected controls do not.
    CAVEAT: this path is for cheap triage of very large candidate sets, not for inference.
    Confirmed copies were selected on a seed-0 score at the same locus, which fresh seeds do not
    undo (the locus, not the seed, drives most of the score), whereas controls are unselected;
    and BH over the confirmed copies ignores the triage step. FDR is therefore NOT controlled
    for results from this path. For calibrated results run ``perturb --seeds 3`` on every copy.
    """
    # Pass 2a: K=1 across full Stage 2 candidate set
    logger.info("=== Stage 2 Pass 2a: Fast K=1 triage across %s ===", cohort_path)
    run_stage2_perturbations(
        cohort_path,
        stage1_summary_path=stage1_summary_path,
        cache_dir=cache_dir,
        n_seeds=1,
        workers=workers,
        max_window_bp=max_window_bp,
    )

    # Rank Pass 2a results (prioritizing native activating signals + splicing + 3D + RNA-seq).
    cohort_df = pl.read_parquet(cohort_path)
    triage_rows: list[dict[str, Any]] = []
    for r in cohort_df.iter_rows(named=True):
        te_id = str(r["te_id"])
        p = cache_dir / f"{_safe_cache_name(te_id)}.parquet"
        if not p.exists():
            continue
        df_p = pd.read_parquet(p, columns=["functionality", "raw_score", "rep_idx"])
        df_p = df_p[df_p.rep_idx == 0]
        if df_p.empty:
            continue
        # Score activating strength (raw_score < 0 -> WT > Shuffled) and bidirectional gene/splicing/3D strength.
        rna_abs = float(df_p.loc[df_p["functionality"] == "gene_expression", "raw_score"].abs().max() or 0.0)
        spl_abs = float(df_p.loc[df_p["functionality"] == "splicing", "raw_score"].abs().max() or 0.0)
        c3d_abs = float(df_p.loc[df_p["functionality"] == "chromatin_3d", "raw_score"].abs().max() or 0.0)
        polya_abs = float(df_p.loc[df_p["functionality"] == "polyadenylation", "raw_score"].abs().max() or 0.0)
        act_tss = float((-df_p.loc[df_p["functionality"] == "tss_promoter", "raw_score"]).clip(lower=0).max() or 0.0)
        act_chr = float((-df_p.loc[df_p["functionality"] == "chromatin_accessibility", "raw_score"]).clip(lower=0).max() or 0.0)
        act_tf = float((-df_p.loc[df_p["functionality"] == "tf_binding", "raw_score"]).clip(lower=0).max() or 0.0)
        act_his = float((-df_p.loc[df_p["functionality"] == "histone_marks", "raw_score"]).clip(lower=0).max() or 0.0)
        triage_rows.append(
            {
                "te_id": te_id,
                "pilot_group": str(r.get("pilot_group", "")),
                "rna_abs": rna_abs,
                "spl_abs": spl_abs,
                "c3d_abs": c3d_abs,
                "polya_abs": polya_abs,
                "act_tss": act_tss,
                "act_chr": act_chr,
                "act_tf": act_tf,
                "act_his": act_his,
            }
        )

    tdf = pd.DataFrame(triage_rows)
    confirm_ids: set[str] = set()
    # Always include all negative controls for solid empirical null calibration.
    confirm_ids.update(tdf.loc[tdf["pilot_group"] == "negative_control", "te_id"].tolist())

    non_neg = tdf[tdf["pilot_group"] != "negative_control"]
    # Pick balanced top hits across EVERY functionality (not dominated by a single scorer!)
    per_bucket = max(40, confirm_top_n // 6)
    for col in ("rna_abs", "spl_abs", "c3d_abs", "polya_abs", "act_tss", "act_chr", "act_tf", "act_his"):
        top_ids = (
            non_neg[non_neg[col] > 0]
            .sort_values(col, ascending=False)
            .head(per_bucket)["te_id"]
            .tolist()
        )
        confirm_ids.update(top_ids)

    confirm_df = cohort_df.filter(pl.col("te_id").is_in(list(confirm_ids)))
    confirm_cohort_path.parent.mkdir(parents=True, exist_ok=True)
    confirm_df.write_parquet(confirm_cohort_path, compression="zstd")
    logger.info(
        "=== Stage 2 Pass 2b: Full K=3 confirmation on %d copies (hits + neg controls) ===",
        confirm_df.height,
    )
    run_stage2_perturbations(
        confirm_cohort_path,
        stage1_summary_path=stage1_summary_path,
        cache_dir=cache_dir,
        seed_indices=(1, 2, 3),
        workers=workers,
        max_window_bp=max_window_bp,
    )
    return cache_dir, confirm_cohort_path
