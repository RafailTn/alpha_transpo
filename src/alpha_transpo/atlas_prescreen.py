"""Stage 1: Fast parallel precomputed AlphaGenome Atlas AVI pre-screen across all modalities."""

from __future__ import annotations

import hashlib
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

_FAST_RPC_FIELD_MASK = ",".join(
    [
        "interval",
        "next_page_token",
        "variant_scores.variant",
        "variant_scores.scores.variant_scorer",
        "variant_scores.scores.shape",
        "variant_scores.scores.scores",
        "variant_scores.scores.calibrated_scores",
    ]
)


def _get_thread_atlas_client() -> Any:
    client = getattr(_THREAD_LOCAL, "atlas_client", None)
    if client is None:
        client = create_atlas_client()
        _THREAD_LOCAL.atlas_client = client
    return client


class _FastAtlasScanner:
    """High-throughput Atlas AVI scanner using a shared multiplexed gRPC channel and
    one-time cached scorer metadata (~8-9x faster than per-copy query_interval)."""

    def __init__(self) -> None:
        from alphagenome.atlas import atlas_utils

        self.client = create_atlas_client()
        meta = retry_with_backoff(
            lambda: self.client.scorer_metadata(),
            label="Atlas scorer_metadata (one-time)",
        )
        fi_names = list(meta["AVI_SCORE_FEATURE_IMPORTANCE"].track_metadata["name"])
        self.fi_col_by_func: dict[str, list[int]] = {f: [] for f in ALL_FUNCTIONALITIES}
        for ci, fname in enumerate(fi_names):
            mapped = ATLAS_FEATURE_TO_FUNCTIONALITY.get(fname)
            if mapped:
                self.fi_col_by_func[mapped].append(ci)

        self.metadata = [*self.client._metadata, ("x-goog-fieldmask", _FAST_RPC_FIELD_MASK)]
        self.filter_query = atlas_utils.build_filter(
            requested_scorers=["AVI_SCORE", "AVI_SCORE_FEATURE_IMPORTANCE"]
        )

    def scan_te(
        self,
        row: dict[str, Any],
        *,
        max_scan_bp: int = 3000,
        hotspot_track_min_phred: float = 999.0,
    ) -> dict[str, Any]:
        from alphagenome.data import genome
        from alphagenome.protos import atlas_service_pb2
        from alphagenome.protos.v1 import dna_model_pb2

        te_id = str(row["te_id"])
        chrom = str(row["chrom"])
        start0 = int(row["start"])
        end0 = int(row["end"])
        te_len = end0 - start0

        if te_len <= max_scan_bp:
            raw_spans = [(start0, end0)]
        else:
            half_cap = max_scan_bp // 2
            raw_spans = [
                (start0, min(end0, start0 + half_cap)),
                (max(start0, end0 - half_cap), end0),
            ]
        # Guard against an Atlas ListDenseVariantScores server pagination bug when
        # interval width is an exact multiple of 512 bp (e.g., 1024, 1536, 2048).
        spans: list[tuple[int, int]] = []
        for s, e in raw_spans:
            if (e - s) > 0 and (e - s) % 512 == 0:
                mid = s + 500
                spans.append((s, mid))
                spans.append((mid, e))
            else:
                spans.append((s, e))

        all_variants: list[str] = []
        all_pos: list[int] = []
        all_phred: list[float] = []
        func_vals: dict[str, list[float]] = {f: [] for f in ALL_FUNCTIONALITIES}
        func_best_var: dict[str, tuple[float, str, int]] = {}

        t0 = time.perf_counter()
        n_pages = 0
        for s, e in spans:
            iv = genome.Interval(chromosome=chrom, start=s, end=e)
            page_token = ""
            while True:
                req = atlas_service_pb2.ListDenseVariantScoresRequest(
                    interval=iv.to_proto(),
                    organism=dna_model_pb2.ORGANISM_HOMO_SAPIENS,
                    filter=self.filter_query,
                    page_token=page_token,
                )
                resp = retry_with_backoff(
                    lambda r=req: self.client._stub.ListDenseVariantScores(
                        r, metadata=self.metadata
                    ),
                    max_retries=7,
                    base_delay=1.5,
                    max_delay=90.0,
                    label=f"Atlas RPC {chrom}:{s}-{e}",
                )
                n_pages += 1
                for vs in resp.variant_scores:
                    v = vs.variant
                    pos = int(v.position)
                    v_str = f"{v.chromosome}:{pos}:{v.reference_bases}>{v.alternate_bases}"
                    q_val = float("nan")
                    fi_arr = None
                    for sc in vs.scores:
                        sname = sc.variant_scorer.name
                        if sname == "AVI_SCORE":
                            if sc.calibrated_scores:
                                q_val = float(
                                    np.frombuffer(sc.calibrated_scores, dtype=np.float32)[0]
                                )
                        elif sname == "AVI_SCORE_FEATURE_IMPORTANCE":
                            fi_arr = np.frombuffer(sc.scores, dtype=np.float32)

                    if math.isnan(q_val):
                        phred = 0.0
                    else:
                        tail = max(1e-7, 1.0 - q_val)
                        phred = -10.0 * math.log10(tail)

                    all_variants.append(v_str)
                    all_pos.append(pos)
                    all_phred.append(phred)

                    if fi_arr is not None:
                        abs_fi = np.abs(fi_arr)
                        for func, cols in self.fi_col_by_func.items():
                            if not cols:
                                continue
                            val = float(np.nanmax(abs_fi[cols]))
                            func_vals[func].append(val)
                            prev = func_best_var.get(func)
                            if prev is None or val > prev[0]:
                                func_best_var[func] = (val, v_str, pos)

                if not resp.next_page_token:
                    break
                page_token = resp.next_page_token

        elapsed_s = time.perf_counter() - t0
        if not all_phred:
            return {
                "te_id": te_id,
                "n_snvs_scored": 0,
                "n_tiles": n_pages,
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
                    lambda: self.client.query_variant(
                        v_obj, requested_scorers=assay_keys
                    ),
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
                        if best_f_hit is None or abs(hit["raw_value"]) > abs(
                            best_f_hit["raw_value"]
                        ):
                            best_f_hit = hit
                    if best_f_hit is not None:
                        func_breakdown[func]["hotspot_biosample"] = best_f_hit[
                            "biosample_name"
                        ]
                        func_breakdown[func]["hotspot_ontology"] = best_f_hit[
                            "ontology_curie"
                        ]
                        func_breakdown[func]["hotspot_gene"] = best_f_hit["gene_name"]
                        func_breakdown[func]["hotspot_raw_score"] = best_f_hit[
                            "raw_value"
                        ]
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
            "n_tiles": n_pages,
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


def _resolve_chunk_paths(chunk_dir: Path, ci: int) -> tuple[Path, Path]:
    """Resolve chunk paths with 4-digit backwards compatibility and 5-digit default."""
    s4 = chunk_dir / f"sum_chunk_{ci:04d}.parquet"
    f4 = chunk_dir / f"func_chunk_{ci:04d}.parquet"
    if s4.exists() and f4.exists():
        return s4, f4
    return (
        chunk_dir / f"sum_chunk_{ci:05d}.parquet",
        chunk_dir / f"func_chunk_{ci:05d}.parquet",
    )


def _concat_parquet_streaming(chunk_paths: list[Path], out_path: Path) -> int:
    """Stream-concatenate Parquet chunks one file at a time (O(1) open FDs, O(1) RAM)."""
    import pyarrow.parquet as pq

    tmp_path = out_path.with_suffix(".parquet.tmp")
    writer: pq.ParquetWriter | None = None
    total_rows = 0
    try:
        for p in chunk_paths:
            tbl = pq.read_table(p)
            if writer is None:
                writer = pq.ParquetWriter(tmp_path, tbl.schema, compression="zstd")
            writer.write_table(tbl)
            total_rows += tbl.num_rows
    finally:
        if writer is not None:
            writer.close()
    tmp_path.replace(out_path)
    return total_rows


def _export_milestone_snapshot(
    sum_chunk_paths: list[Path],
    func_chunk_paths: list[Path],
    milestone_name: str,
    out_dir: Path,
) -> Path:
    """Write cumulative Stage 1 summary + by-functionality snapshots when a milestone completes."""
    ms_dir = out_dir / "milestones"
    ms_dir.mkdir(parents=True, exist_ok=True)
    snap_path = ms_dir / f"{milestone_name}_cumulative_summary.parquet"
    raw_tmp = ms_dir / f".{milestone_name}_raw.parquet"
    _concat_parquet_streaming(sum_chunk_paths, raw_tmp)
    try:
        pl.scan_parquet(raw_tmp).sort("max_avi_phred", descending=True).sink_parquet(
            snap_path, compression="zstd"
        )
        pl.scan_parquet(snap_path).head(5000).collect().write_csv(
            snap_path.with_suffix(".tsv"), separator="\t"
        )
    finally:
        raw_tmp.unlink(missing_ok=True)

    # Also export cumulative by_functionality for early/medium milestones (<= 200 chunks)
    # so Stage 2 candidate selection can run immediately without waiting for Tier 1 to end.
    if len(func_chunk_paths) <= 200:
        func_snap = ms_dir / f"{milestone_name}_cumulative_by_functionality.parquet"
        _concat_parquet_streaming(func_chunk_paths, func_snap)

    logger.info("Exported cumulative milestone snapshot: %s", snap_path)
    return snap_path


def _complete_chunk(summary: pl.DataFrame, scores: pl.DataFrame, ids: list[str]) -> bool:
    """A successful batch has one summary and every functionality for every requested ID."""
    if len(ids) != len(set(ids)) or len(summary) != len(ids):
        return False
    if set(summary["te_id"]) != set(ids) or set(scores["te_id"]) != set(ids):
        return False
    n = len(ids) * len(ALL_FUNCTIONALITIES)
    return (len(scores) == n and set(scores["functionality"]) == set(ALL_FUNCTIONALITIES)
            and scores.select("te_id", "functionality").n_unique() == n)


def run_atlas_prescreen(
    cohort_path: Path,
    *,
    output_dir: Path | None = None,
    cache_subdir: str = "stage1_atlas_chunks",
    workers: int = 16,
    chunk_size: int = 1000,
    hotspot_track_min_phred: float = 15.0,
    max_scan_bp: int = 3000,
    fast_rpc: bool = True,
    force: bool = False,
) -> tuple[Path, Path]:
    """Run Stage 1 parallel Atlas AVI pre-screen with memory-safe streaming chunk checkpoints."""
    ensure_dirs()
    out_dir = output_dir or (RESULTS_DIR / "pilot")
    out_dir.mkdir(parents=True, exist_ok=True)
    chunk_dir = CACHE_DIR / cache_subdir
    chunk_dir.mkdir(parents=True, exist_ok=True)

    cohort_df = pl.read_parquet(cohort_path)
    if cohort_df["te_id"].null_count() or cohort_df["te_id"].n_unique() != cohort_df.height:
        raise ValueError("Stage 1 requires unique, non-null TE IDs")
    n_total = cohort_df.height
    n_chunks = (n_total + chunk_size - 1) // chunk_size

    # Identify milestone boundary chunks if cohort has a milestone / tier5_stratum column.
    milestone_col = (
        "milestone"
        if "milestone" in cohort_df.columns
        else ("tier5_stratum" if "tier5_stratum" in cohort_df.columns else None)
    )
    milestone_end_chunks: dict[int, list[str]] = {}
    if milestone_col is not None and n_total > 0:
        ms_vals = cohort_df[milestone_col].to_list()
        last_idx_by_ms: dict[str, int] = {}
        for idx, m in enumerate(ms_vals):
            last_idx_by_ms[str(m)] = idx
        for m, last_idx in last_idx_by_ms.items():
            if m:
                milestone_end_chunks.setdefault(last_idx // chunk_size, []).append(m)

    fast_scanner: _FastAtlasScanner | None = None
    if fast_rpc:
        fast_scanner = _FastAtlasScanner()
        logger.info(
            "Using fast direct-RPC Atlas scanner (cached metadata, %d workers, chunk_size=%d).",
            workers,
            chunk_size,
        )

    def _worker(r: dict[str, Any]) -> tuple[dict[str, Any], list[dict[str, Any]]]:
        if fast_scanner is not None:
            rec = fast_scanner.scan_te(
                r,
                max_scan_bp=max_scan_bp,
                hotspot_track_min_phred=hotspot_track_min_phred,
            )
        else:
            client = _get_thread_atlas_client()
            rec = _scan_single_te_atlas(
                client,
                r,
                max_scan_bp=max_scan_bp,
                hotspot_track_min_phred=hotspot_track_min_phred,
            )
        return _row_to_summary_and_func(r, rec)

    sum_chunk_paths: list[Path] = []
    func_chunk_paths: list[Path] = []
    progress_path = out_dir / "progress.json"

    t_run_start = time.perf_counter()
    newly_scored = 0
    total_done = 0
    total_errors = 0

    pbar = tqdm(total=n_total, desc=f"Stage 1: Atlas AVI ({workers}w)", mininterval=5.0)
    executor = ThreadPoolExecutor(max_workers=workers) if workers > 1 else None
    try:
        for ci in range(n_chunks):
            sum_chunk_path, func_chunk_path = _resolve_chunk_paths(chunk_dir, ci)
            offset = ci * chunk_size
            cur_len = min(chunk_size, n_total - offset)

            chunk = cohort_df.slice(offset, cur_len)
            ids = chunk["te_id"].to_list()
            manifest = sum_chunk_path.with_suffix(".json")
            signature = dict(batch=hashlib.sha256(chunk.write_json().encode()).hexdigest(),
                             scan_bp=max_scan_bp, hotspot_threshold=hotspot_track_min_phred,
                             fast_rpc=fast_rpc, schema=1)
            if (not force and sum_chunk_path.exists() and func_chunk_path.exists()
                    and manifest.exists() and json.loads(manifest.read_text()) == signature
                    and _complete_chunk(pl.read_parquet(sum_chunk_path, columns=["te_id"]),
                                        pl.read_parquet(func_chunk_path, columns=["te_id", "functionality"]),
                                        ids)):
                sum_chunk_paths.append(sum_chunk_path)
                func_chunk_paths.append(func_chunk_path)
                total_done += cur_len
                pbar.update(cur_len)
                continue

            batch = cohort_df.slice(offset, cur_len).to_dicts()
            cur_milestone = (
                str(batch[0].get(milestone_col, "")) if (milestone_col and batch) else ""
            )

            batch_sum: list[dict[str, Any]] = []
            batch_func: list[dict[str, Any]] = []

            if executor is None:
                for r in batch:
                    try:
                        s_row, f_rows = _worker(r)
                        batch_sum.append(s_row)
                        batch_func.extend(f_rows)
                    except Exception as exc:
                        total_errors += 1
                        logger.error("Stage 1 worker error on %s: %s", r.get("te_id"), exc)
                    pbar.update(1)
            else:
                futures = {executor.submit(_worker, r): r.get("te_id") for r in batch}
                for fut in as_completed(futures):
                    try:
                        s_row, f_rows = fut.result()
                        batch_sum.append(s_row)
                        batch_func.extend(f_rows)
                    except Exception as exc:
                        total_errors += 1
                        logger.error("Stage 1 worker error on %s: %s", futures[fut], exc)
                    pbar.update(1)

            sdf = pl.DataFrame(batch_sum)
            fdf = pl.DataFrame(batch_func)
            if not _complete_chunk(sdf, fdf, ids):
                progress_path.write_text(json.dumps(dict(status="incomplete", failed_chunk=ci,
                    copies_done=total_done, copies_total=n_total, errors_this_session=total_errors)))
                raise RuntimeError(f"Incomplete Stage 1 chunk {ci}. Resume to retry failed batch.")
            if batch_sum:
                manifest.unlink(missing_ok=True)
                s_tmp = sum_chunk_path.with_suffix(".parquet.tmp")
                f_tmp = func_chunk_path.with_suffix(".parquet.tmp")
                sdf.write_parquet(s_tmp, compression="zstd")
                fdf.write_parquet(f_tmp, compression="zstd")
                s_tmp.replace(sum_chunk_path)
                f_tmp.replace(func_chunk_path)
                manifest.write_text(json.dumps(signature))
                sum_chunk_paths.append(sum_chunk_path)
                func_chunk_paths.append(func_chunk_path)

            newly_scored += cur_len
            total_done += cur_len
            elapsed = max(1e-6, time.perf_counter() - t_run_start)
            rate = newly_scored / elapsed
            remaining = max(0, n_total - total_done)
            eta_hours = (remaining / rate / 3600.0) if rate > 0 else 0.0

            prog = {
                "cohort": str(cohort_path),
                "chunks_done": ci + 1,
                "chunks_total": n_chunks,
                "copies_done": total_done,
                "copies_total": n_total,
                "percent_complete": round(100.0 * total_done / max(1, n_total), 3),
                "newly_scored_this_session": newly_scored,
                "errors_this_session": total_errors,
                "current_milestone": cur_milestone,
                "sustained_copies_per_s": round(rate, 2),
                "elapsed_hours": round(elapsed / 3600.0, 3),
                "eta_hours_remaining": round(eta_hours, 2),
                "updated_at": time.strftime("%Y-%m-%d %H:%M:%S"),
            }
            p_tmp = progress_path.with_suffix(".json.tmp")
            p_tmp.write_text(json.dumps(prog, indent=2), encoding="utf-8")
            p_tmp.replace(progress_path)

            if ci in milestone_end_chunks:
                for ms_name in milestone_end_chunks[ci]:
                    _export_milestone_snapshot(
                        sum_chunk_paths, func_chunk_paths, ms_name, out_dir
                    )
    finally:
        if executor is not None:
            executor.shutdown(wait=True)
        pbar.close()

    sum_path = out_dir / "stage1_atlas_summary.parquet"
    func_path = out_dir / "stage1_atlas_by_functionality.parquet"

    logger.info("Merging %d summary chunks into %s...", len(sum_chunk_paths), sum_path)
    raw_sum_tmp = out_dir / ".stage1_summary_unsorted.parquet"
    n_final = _concat_parquet_streaming(sum_chunk_paths, raw_sum_tmp)
    try:
        pl.scan_parquet(raw_sum_tmp).sort("max_avi_phred", descending=True).sink_parquet(
            sum_path, compression="zstd"
        )
        pl.scan_parquet(sum_path).head(5000).collect().write_csv(
            sum_path.with_suffix(".tsv"), separator="\t"
        )
    finally:
        raw_sum_tmp.unlink(missing_ok=True)

    logger.info("Merging %d functionality chunks into %s...", len(func_chunk_paths), func_path)
    _concat_parquet_streaming(func_chunk_paths, func_path)

    progress_path.write_text(json.dumps(dict(status="complete", cohort=str(cohort_path),
        chunks_done=n_chunks, chunks_total=n_chunks, copies_done=n_final, copies_total=n_total,
        percent_complete=100., errors_this_session=total_errors, newly_scored_this_session=newly_scored,
        elapsed_hours=(time.perf_counter() - t_run_start) / 3600), indent=2))
    logger.info(
        "Stage 1 complete (%d copies). Wrote %s and %s",
        n_final,
        sum_path,
        func_path,
    )
    return sum_path, func_path
