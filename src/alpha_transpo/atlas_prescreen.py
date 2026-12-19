"""Stage 1: Fast parallel precomputed AlphaGenome Atlas AVI pre-screen across all modalities."""

from __future__ import annotations

import json
import logging
import math
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import numpy as np
import polars as pl
from tqdm import tqdm

from alpha_transpo.config import (
    ALL_FUNCTIONALITIES,
    ATLAS_FEATURE_TO_FUNCTIONALITY,
    CACHE_DIR,
    RESULTS_DIR,
    build_atlas_locus_url,
    build_atlas_variant_url,
    create_atlas_client,
    ensure_dirs,
    retry_with_backoff,
)

logger = logging.getLogger(__name__)

# Atlas modality scorers to query on the peak hotspot SNV for tissue/gene provenance.
HOTSPOT_ASSAY_SCORERS: dict[str, tuple[str, ...]] = {
    "MAX_ABS_RNA_SEQ": ("RNA_SEQ",),
    "MAX_ABS_CAGE": ("CAGE",),
    "MAX_ABS_PROCAP": ("PROCAP",),
    "MAX_ABS_DNASE": ("DNASE",),
    "MAX_ABS_ATAC": ("ATAC",),
    "MAX_ABS_CHIP_TF": ("CHIP_TF",),
    "MAX_ABS_CHIP_HISTONE": ("CHIP_HISTONE",),
    "MAX_ABS_CONTACT_MAPS": ("CONTACT_MAPS",),
    "MERGED_SPLICING": ("SPLICE_SITES", "SPLICE_SITE_USAGE", "SPLICE_JUNCTIONS"),
    "MAX_ABS_POLYADENYLATION": ("POLYADENYLATION",),
}

_THREAD_LOCAL = threading.local()


def _get_thread_atlas_client() -> Any:
    client = getattr(_THREAD_LOCAL, "atlas_client", None)
    if client is None:
        client = create_atlas_client()
        _THREAD_LOCAL.atlas_client = client
    return client


def cdf_to_phred(cdf_quantile: float) -> tuple[float, float]:
    """Convert Atlas CDF quantile to (tail_quantile, phred_score)."""
    tail = max(1e-7, 1.0 - float(cdf_quantile))
    return tail, -10.0 * math.log10(tail)


def _resolve_feature_names(adata: Any) -> list[str]:
    if hasattr(adata, "var") and adata.var is not None and "name" in adata.var.columns:
        return [str(x) for x in adata.var["name"]]
    if hasattr(adata, "var_names"):
        return [str(x) for x in adata.var_names]
    return []


def _extract_adata_top_hit(adata: Any) -> dict[str, Any] | None:
    if adata is None or adata.X is None or adata.X.size == 0:
        return None
    mat = np.asarray(adata.X, dtype=np.float64)
    if np.all(np.isnan(mat)):
        return None
    flat_idx = int(np.nanargmax(np.abs(mat)))
    if mat.ndim == 2:
        row_i, col_i = np.unravel_index(flat_idx, mat.shape)
        val = float(mat[row_i, col_i])
    else:
        row_i, col_i = 0, flat_idx
        val = float(np.ravel(mat)[flat_idx])

    biosample = ""
    curie = ""
    track_name = ""
    if hasattr(adata, "var") and adata.var is not None and col_i < len(adata.var):
        var_row = adata.var.iloc[col_i]
        biosample = str(var_row.get("biosample_name", "") or "")
        curie = str(var_row.get("ontology_curie", "") or "")
        track_name = str(var_row.get("name", "") or "")

    gene_name = ""
    if hasattr(adata, "obs") and adata.obs is not None and row_i < len(adata.obs):
        obs_row = adata.obs.iloc[row_i]
        gene_name = str(obs_row.get("gene_name", "") or "")

    return {
        "raw_value": val,
        "biosample_name": biosample,
        "ontology_curie": curie,
        "track_name": track_name,
        "gene_name": gene_name,
    }


def _scan_single_te_atlas(
    client: Any,
    row: dict[str, Any],
    *,
    tile_size: int = 1000,
    max_scan_bp: int = 3000,
    hotspot_track_min_phred: float = 15.0,
) -> dict[str, Any]:
    """Query Atlas AVI scores tiled across a retrotransposon copy."""
    from alphagenome.data import genome

    te_id = str(row["te_id"])
    chrom = str(row["chrom"])
    start0 = int(row["start"])
    end0 = int(row["end"])
    te_len = end0 - start0

    # For very long LINE/ERV copies (>max_scan_bp), scan first 1.5 kb (5' UTR / LTR) and last 1.5 kb (3' end / LTR).
    tiles: list[tuple[int, int]] = []
    if te_len <= max_scan_bp:
        cur = start0
        while cur < end0:
            tiles.append((cur, min(end0, cur + tile_size)))
            cur += tile_size
    else:
        half_cap = max_scan_bp // 2
        spans = [
            (start0, min(end0, start0 + half_cap)),
            (max(start0, end0 - half_cap), end0),
        ]
        for s, e in spans:
            cur = s
            while cur < e:
                tiles.append((cur, min(e, cur + tile_size)))
                cur += tile_size

    all_variants: list[str] = []
    all_pos: list[int] = []
    all_phred: list[float] = []
    func_vals: dict[str, list[float]] = {f: [] for f in ALL_FUNCTIONALITIES}
    func_best_var: dict[str, tuple[float, str, int]] = {}

    t0 = time.perf_counter()
    for ts, te_ in tiles:
        interval = genome.Interval(chromosome=chrom, start=ts, end=te_)
        res = retry_with_backoff(
            lambda iv=interval: client.query_interval(
                iv,
                requested_scorers=["AVI_SCORE", "AVI_SCORE_FEATURE_IMPORTANCE"],
                progress_bar=False,
            )
            if "progress_bar" in client.query_interval.__code__.co_varnames
            else client.query_interval(
                iv, requested_scorers=["AVI_SCORE", "AVI_SCORE_FEATURE_IMPORTANCE"]
            ),
            label=f"Atlas interval {chrom}:{ts}-{te_}",
        )
        avi_adata = res.get("AVI_SCORE")
        fi_adata = res.get("AVI_SCORE_FEATURE_IMPORTANCE")
        if avi_adata is None or avi_adata.X is None or avi_adata.X.size == 0:
            continue

        var_objs = list(avi_adata.obs["variant"])
        q_arr = (
            np.ravel(np.asarray(avi_adata.layers["quantiles"], dtype=np.float64))
            if "quantiles" in avi_adata.layers
            else np.full(len(var_objs), np.nan)
        )

        fi_mat = (
            np.asarray(fi_adata.X, dtype=np.float64)
            if (fi_adata is not None and fi_adata.X is not None)
            else None
        )
        fi_names = _resolve_feature_names(fi_adata) if fi_adata is not None else []
        fi_col_by_func: dict[str, list[int]] = {f: [] for f in ALL_FUNCTIONALITIES}
        for ci, fname in enumerate(fi_names):
            mapped = ATLAS_FEATURE_TO_FUNCTIONALITY.get(fname)
            if mapped:
                fi_col_by_func[mapped].append(ci)

        # Vectorized phred computation for speed on large cohorts.
        tails = np.maximum(1e-7, 1.0 - np.where(np.isnan(q_arr), 0.0, q_arr))
        phreds = np.where(np.isnan(q_arr), 0.0, -10.0 * np.log10(tails))

        v_strs = [str(v) for v in var_objs]
        v_positions = [
            int(v.position) if hasattr(v, "position") else int(s.split(":")[1])
            for v, s in zip(var_objs, v_strs)
        ]
        all_variants.extend(v_strs)
        all_pos.extend(v_positions)
        all_phred.extend(phreds.tolist())

        if fi_mat is not None and fi_mat.shape[0] == len(v_strs):
            abs_fi = np.abs(fi_mat)
            for func, cols in fi_col_by_func.items():
                if not cols:
                    continue
                col_max = np.nanmax(abs_fi[:, cols], axis=1)
                func_vals[func].extend(col_max.tolist())
                best_i = int(np.nanargmax(col_max))
                best_v = float(col_max[best_i])
                prev = func_best_var.get(func)
                if prev is None or best_v > prev[0]:
                    func_best_var[func] = (best_v, v_strs[best_i], v_positions[best_i])

    elapsed_s = time.perf_counter() - t0
    if not all_phred:
        return {
            "te_id": te_id,
            "n_snvs_scored": 0,
            "n_tiles": len(tiles),
            "elapsed_s": elapsed_s,
            "max_avi_phred": 0.0,
            "p95_avi_phred": 0.0,
            "n_snvs_phred_ge_15": 0,
            "n_snvs_phred_ge_20": 0,
            "hotspot_variant": "",
            "hotspot_pos_1based": (start0 + end0) // 2 + 1,
            "top_atlas_functionality": "none",
            "top_atlas_biosample": "",
            "top_atlas_ontology": "",
            "top_atlas_gene": "",
            "atlas_locus_url": build_atlas_locus_url(chrom, start0, end0),
            "atlas_hotspot_url": "",
            "functionality_breakdown": {},
        }

    phred_arr = np.asarray(all_phred, dtype=np.float64)
    best_idx = int(np.nanargmax(phred_arr))
    hotspot_var = all_variants[best_idx]
    hotspot_pos = all_pos[best_idx]
    max_phred = float(phred_arr[best_idx])

    func_breakdown: dict[str, dict[str, Any]] = {}
    top_func = "none"
    top_func_val = -1.0
    for func in ALL_FUNCTIONALITIES:
        vals = func_vals[func]
        if vals:
            arr = np.asarray(vals, dtype=np.float64)
            fmax = float(np.nanmax(arr))
            fp95 = float(np.nanpercentile(arr, 95))
            best_v = func_best_var.get(func, (0.0, "", hotspot_pos))
            func_breakdown[func] = {
                "max_abs_fi": fmax,
                "p95_abs_fi": fp95,
                "best_variant": best_v[1],
                "best_pos_1based": best_v[2],
            }
            if fmax > top_func_val:
                top_func_val = fmax
                top_func = func
        else:
            func_breakdown[func] = {
                "max_abs_fi": 0.0,
                "p95_abs_fi": 0.0,
                "best_variant": "",
                "best_pos_1based": hotspot_pos,
            }

    # Resolve biosample/gene provenance ONLY if peak AVI Phred >= threshold (huge speedup on large screens!).
    top_biosample = ""
    top_ontology = ""
    top_gene = ""
    if hotspot_var and max_phred >= hotspot_track_min_phred:
        try:
            v_obj = genome.Variant.from_str(hotspot_var)
            assay_keys = sorted(
                {s for tup in HOTSPOT_ASSAY_SCORERS.values() for s in tup}
            )
            track_res = retry_with_backoff(
                lambda: client.query_variant(v_obj, requested_scorers=assay_keys),
                label=f"Atlas hotspot tracks {hotspot_var}",
            )
            best_overall = -1.0
            for func in ALL_FUNCTIONALITIES:
                matching_scorers = [
                    s
                    for feat, scorers in HOTSPOT_ASSAY_SCORERS.items()
                    if ATLAS_FEATURE_TO_FUNCTIONALITY.get(feat) == func
                    for s in scorers
                ]
                best_f_hit = None
                for sk in matching_scorers:
                    hit = _extract_adata_top_hit(track_res.get(sk))
                    if hit is None:
                        continue
                    if best_f_hit is None or abs(hit["raw_value"]) > abs(best_f_hit["raw_value"]):
                        best_f_hit = hit
                if best_f_hit is not None:
                    func_breakdown[func]["hotspot_biosample"] = best_f_hit["biosample_name"]
                    func_breakdown[func]["hotspot_ontology"] = best_f_hit["ontology_curie"]
                    func_breakdown[func]["hotspot_gene"] = best_f_hit["gene_name"]
                    func_breakdown[func]["hotspot_raw_score"] = best_f_hit["raw_value"]
                    if func == top_func or abs(best_f_hit["raw_value"]) > best_overall:
                        if func == top_func or not top_biosample:
                            best_overall = abs(best_f_hit["raw_value"])
                            top_biosample = best_f_hit["biosample_name"]
                            top_ontology = best_f_hit["ontology_curie"]
                            top_gene = best_f_hit["gene_name"]
        except Exception as exc:
            logger.warning("Hotspot track lookup failed for %s: %s", hotspot_var, exc)

    return {
        "te_id": te_id,
        "n_snvs_scored": len(all_phred),
        "n_tiles": len(tiles),
        "elapsed_s": elapsed_s,
        "max_avi_phred": max_phred,
        "p95_avi_phred": float(np.nanpercentile(phred_arr, 95)),
        "n_snvs_phred_ge_15": int(np.sum(phred_arr >= 15.0)),
        "n_snvs_phred_ge_20": int(np.sum(phred_arr >= 20.0)),
        "hotspot_variant": hotspot_var,
        "hotspot_pos_1based": hotspot_pos,
        "top_atlas_functionality": top_func,
        "top_atlas_biosample": top_biosample,
        "top_atlas_ontology": top_ontology,
        "top_atlas_gene": top_gene,
        "atlas_locus_url": build_atlas_locus_url(
            chrom, start0, end0, biosample=top_biosample or None
        ),
        "atlas_hotspot_url": build_atlas_variant_url(
            hotspot_var, biosample=top_biosample or None
        )
        if hotspot_var
        else "",
        "functionality_breakdown": func_breakdown,
    }


def _row_to_summary_and_func(
    row: dict[str, Any], rec: dict[str, Any]
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    te_id = str(row["te_id"])
    base_meta = {
        "te_id": te_id,
        "pilot_group": str(row.get("pilot_group", "")),
        "pilot_label": str(row.get("pilot_label", "")),
        "tier5_stratum": str(row.get("tier5_stratum", "")),
        "expected_mechanism": str(row.get("expected_mechanism", "")),
        "chrom": str(row["chrom"]),
        "start": int(row["start"]),
        "end": int(row["end"]),
        "length": int(row["length"]),
        "strand": str(row["strand"]),
        "repName": str(row["repName"]),
        "repClass": str(row["repClass"]),
        "repFamily": str(row["repFamily"]),
        "milliDiv": int(row["milliDiv"]),
        "low_mappability_risk": bool(row["low_mappability_risk"]),
        "genomic_compartment": str(row["genomic_compartment"]),
        "ccre_class": str(row["ccre_class"]),
        "nearest_gene_name": str(row["nearest_gene_name"]),
        "nearest_tss_dist": int(row["nearest_tss_dist"]),
    }
    summary_entry = {
        **base_meta,
        **{k: v for k, v in rec.items() if k != "functionality_breakdown"},
    }
    fb = rec.get("functionality_breakdown", {})
    func_rows: list[dict[str, Any]] = []
    for func in ALL_FUNCTIONALITIES:
        finfo = fb.get(func, {})
        func_rows.append(
            {
                "te_id": te_id,
                "pilot_group": str(row.get("pilot_group", "")),
                "pilot_label": str(row.get("pilot_label", "")),
                "repName": str(row["repName"]),
                "repClass": str(row["repClass"]),
                "functionality": func,
                "max_abs_fi": float(finfo.get("max_abs_fi", 0.0)),
                "p95_abs_fi": float(finfo.get("p95_abs_fi", 0.0)),
                "best_variant": str(finfo.get("best_variant", "")),
                "best_pos_1based": int(finfo.get("best_pos_1based", 0)),
                "hotspot_biosample": str(finfo.get("hotspot_biosample", "")),
                "hotspot_ontology": str(finfo.get("hotspot_ontology", "")),
                "hotspot_gene": str(finfo.get("hotspot_gene", "")),
                "hotspot_raw_score": float(finfo.get("hotspot_raw_score", 0.0)),
            }
        )
    return summary_entry, func_rows


def run_atlas_prescreen(
    cohort_path: Path,
    *,
    output_dir: Path | None = None,
    cache_subdir: str = "stage1_atlas_chunks",
    workers: int = 4,
    chunk_size: int = 500,
    hotspot_track_min_phred: float = 15.0,
    max_scan_bp: int = 3000,
    force: bool = False,
) -> tuple[Path, Path]:
    """Run Stage 1 parallel Atlas AVI pre-screen with chunked Parquet checkpointing."""
    ensure_dirs()
    out_dir = output_dir or (RESULTS_DIR / "pilot")
    out_dir.mkdir(parents=True, exist_ok=True)
    chunk_dir = CACHE_DIR / cache_subdir
    chunk_dir.mkdir(parents=True, exist_ok=True)

    cohort_df = pl.read_parquet(cohort_path)
    rows = cohort_df.to_dicts()
    n_total = len(rows)
    n_chunks = (n_total + chunk_size - 1) // chunk_size

    def _worker(r: dict[str, Any]) -> tuple[dict[str, Any], list[dict[str, Any]]]:
        client = _get_thread_atlas_client()
        rec = _scan_single_te_atlas(
            client,
            r,
            max_scan_bp=max_scan_bp,
            hotspot_track_min_phred=hotspot_track_min_phred,
        )
        return _row_to_summary_and_func(r, rec)

    sum_parts: list[pl.DataFrame] = []
    func_parts: list[pl.DataFrame] = []

    pbar = tqdm(total=n_total, desc=f"Stage 1: Atlas AVI ({workers}w)", mininterval=2.0)
    try:
        for ci in range(n_chunks):
            sum_chunk_path = chunk_dir / f"sum_chunk_{ci:04d}.parquet"
            func_chunk_path = chunk_dir / f"func_chunk_{ci:04d}.parquet"
            batch = rows[ci * chunk_size : (ci + 1) * chunk_size]

            if sum_chunk_path.exists() and func_chunk_path.exists() and not force:
                sum_parts.append(pl.read_parquet(sum_chunk_path))
                func_parts.append(pl.read_parquet(func_chunk_path))
                pbar.update(len(batch))
                continue

            batch_sum: list[dict[str, Any]] = []
            batch_func: list[dict[str, Any]] = []

            if workers <= 1:
                for r in batch:
                    s_row, f_rows = _worker(r)
                    batch_sum.append(s_row)
                    batch_func.extend(f_rows)
                    pbar.update(1)
            else:
                with ThreadPoolExecutor(max_workers=workers) as ex:
                    futures = [ex.submit(_worker, r) for r in batch]
                    for fut in as_completed(futures):
                        try:
                            s_row, f_rows = fut.result()
                            batch_sum.append(s_row)
                            batch_func.extend(f_rows)
                        except Exception as exc:
                            logger.error("Stage 1 worker error: %s", exc)
                        pbar.update(1)

            if batch_sum:
                sdf = pl.DataFrame(batch_sum)
                fdf = pl.DataFrame(batch_func)
                sdf.write_parquet(sum_chunk_path, compression="zstd")
                fdf.write_parquet(func_chunk_path, compression="zstd")
                sum_parts.append(sdf)
                func_parts.append(fdf)
    finally:
        pbar.close()

    sum_df = pl.concat(sum_parts).sort("max_avi_phred", descending=True)
    func_df = pl.concat(func_parts)

    sum_path = out_dir / "stage1_atlas_summary.parquet"
    func_path = out_dir / "stage1_atlas_by_functionality.parquet"
    sum_df.write_parquet(sum_path, compression="zstd")
    sum_df.head(5000).write_csv(sum_path.with_suffix(".tsv"), separator="\t")
    func_df.write_parquet(func_path, compression="zstd")
    logger.info(
        "Stage 1 complete (%d copies). Wrote %s and %s",
        sum_df.height,
        sum_path,
        func_path,
    )
    return sum_path, func_path
