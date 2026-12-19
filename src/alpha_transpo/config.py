"""Configuration, API client factories, retry logic, and functionality taxonomy."""

from __future__ import annotations

import logging
import os
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, TypeVar
from urllib.parse import quote

import dotenv

logger = logging.getLogger(__name__)

T = TypeVar("T")

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = PROJECT_ROOT / "data"
REFERENCE_DIR = DATA_DIR / "reference"
CATALOG_DIR = DATA_DIR / "catalog"
PILOT_DIR = DATA_DIR / "pilot"
CACHE_DIR = DATA_DIR / "cache"
RESULTS_DIR = PROJECT_ROOT / "results"

ALPHAGENOME_ADDRESS = "dns:///gdmscience.googleapis.com:443"
ALPHAGENOME_ATLAS_BASE_URL = "https://deepmind.google.com/science/alphagenome/atlas"
ALPHAGENOME_GTF_URL = (
    "https://storage.googleapis.com/alphagenome/reference/gencode/"
    "hg38/gencode.v46.annotation.gtf.gz.feather"
)
UCSC_RMSK_HG38_URL = (
    "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/rmsk.txt.gz"
)
ENCODE_CCRE_URLS = (
    "https://downloads.wenglab.org/Registry-V4/GRCh38-cCREs.bed",
    "https://downloads.wenglab.org/V3/GRCh38-cCREs.bed",
)

RETROTRANSPOSON_CLASSES = frozenset({"LINE", "SINE", "LTR", "Retroposon"})
CANONICAL_CHROMS = frozenset(
    [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
)

# Map AlphaGenome live scorer / OutputType names to the high-level functionalities.
SCORER_TO_FUNCTIONALITY: dict[str, str] = {
    "RNA_SEQ": "gene_expression",
    "CAGE": "tss_promoter",
    "PROCAP": "tss_promoter",
    "DNASE": "chromatin_accessibility",
    "ATAC": "chromatin_accessibility",
    "CHIP_TF": "tf_binding",
    "CHIP_HISTONE": "histone_marks",
    "CONTACT_MAPS": "chromatin_3d",
    "SPLICE_SITES": "splicing",
    "SPLICE_SITE_USAGE": "splicing",
    "SPLICE_JUNCTIONS": "splicing",
    "POLYADENYLATION": "polyadenylation",
    # AlphaGenome v2 follow-up modalities
    "METHYLATION": "dna_methylation",
    "SC_ATAC": "sc_chromatin_accessibility",
    "SC_GENE_EXPRESSION": "sc_gene_expression",
    "SC_GENE_EXPRESSION_DENOISED": "sc_gene_expression",
}

# Map Atlas AVI_SCORE_FEATURE_IMPORTANCE keys to the 8 high-level functionalities.
ATLAS_FEATURE_TO_FUNCTIONALITY: dict[str, str] = {
    "MAX_ABS_RNA_SEQ": "gene_expression",
    "MAX_ABS_CAGE": "tss_promoter",
    "MAX_ABS_PROCAP": "tss_promoter",
    "MAX_ABS_DNASE": "chromatin_accessibility",
    "MAX_ABS_ATAC": "chromatin_accessibility",
    "MAX_ABS_CHIP_TF": "tf_binding",
    "MAX_ABS_CHIP_HISTONE": "histone_marks",
    "MAX_ABS_CONTACT_MAPS": "chromatin_3d",
    "MERGED_SPLICING": "splicing",
    "MAX_ABS_POLYADENYLATION": "polyadenylation",
}

ALL_FUNCTIONALITIES: tuple[str, ...] = (
    "gene_expression",
    "tss_promoter",
    "chromatin_accessibility",
    "tf_binding",
    "histone_marks",
    "chromatin_3d",
    "splicing",
    "polyadenylation",
)

# Differential live scorers (excluding ACTIVE scorers).
DIFFERENTIAL_SCORER_KEYS: tuple[str, ...] = (
    "RNA_SEQ",
    "CAGE",
    "PROCAP",
    "DNASE",
    "ATAC",
    "CHIP_TF",
    "CHIP_HISTONE",
    "CONTACT_MAPS",
    "SPLICE_SITES",
    "SPLICE_SITE_USAGE",
    "SPLICE_JUNCTIONS",
    "POLYADENYLATION",
)


def ensure_dirs() -> None:
    """Create standard workspace data and result directories."""
    for d in (
        DATA_DIR,
        REFERENCE_DIR,
        CATALOG_DIR,
        PILOT_DIR,
        CACHE_DIR,
        CACHE_DIR / "sequences",
        CACHE_DIR / "stage1_atlas",
        CACHE_DIR / "stage2_perturb",
        RESULTS_DIR,
        RESULTS_DIR / "pilot",
        RESULTS_DIR / "pilot" / "figures",
    ):
        d.mkdir(parents=True, exist_ok=True)


def load_api_key() -> str:
    """Load ALPHAGENOME_API_KEY from ~/.env without logging its value."""
    dotenv.load_dotenv(os.path.expanduser("~/.env"))
    api_key = os.environ.get("ALPHAGENOME_API_KEY", "").strip()
    if not api_key:
        raise RuntimeError(
            "ALPHAGENOME_API_KEY is not set in ~/.env or the environment."
        )
    return api_key


def create_dna_client() -> Any:
    """Instantiate the live AlphaGenome v1 DNA model client."""
    from alphagenome.models.v1 import dna_client

    api_key = load_api_key()
    return dna_client.create(api_key=api_key, address=ALPHAGENOME_ADDRESS)


def create_v2_dna_client() -> Any:
    """Instantiate the live AlphaGenome v2 DNA model client (methylation + single-cell)."""
    from alphagenome.models.v2 import dna_client as v2_dna_client

    api_key = load_api_key()
    return v2_dna_client.create(api_key=api_key)


def create_atlas_client() -> Any:
    """Instantiate the AlphaGenome Atlas precomputed client."""
    from alphagenome.atlas import atlas

    api_key = load_api_key()
    return atlas.create(api_key)


def map_output_type_to_functionality(output_type: str) -> str:
    """Normalize an AlphaGenome output_type/scorer name to one of 8 functionalities."""
    key = str(output_type).strip().upper()
    if "." in key:
        key = key.split(".")[-1]
    if key in SCORER_TO_FUNCTIONALITY:
        return SCORER_TO_FUNCTIONALITY[key]
    for prefix, func in SCORER_TO_FUNCTIONALITY.items():
        if prefix in key:
            return func
    return "other"


def retry_with_backoff(
    fn: Callable[[], T],
    *,
    max_retries: int = 5,
    base_delay: float = 2.0,
    max_delay: float = 60.0,
    label: str = "API call",
) -> T:
    """Execute fn with exponential backoff on rate limits and transient errors."""
    last_err: Exception | None = None
    for attempt in range(max_retries + 1):
        try:
            return fn()
        except Exception as exc:
            last_err = exc
            msg = str(exc).upper()
            retryable = any(
                token in msg
                for token in (
                    "RESOURCE_EXHAUSTED",
                    "429",
                    "UNAVAILABLE",
                    "DEADLINE_EXCEEDED",
                    "INTERNAL",
                    "TIMEOUT",
                    "CONNECTION",
                )
            )
            if not retryable or attempt >= max_retries:
                raise
            delay = min(max_delay, base_delay * (2**attempt))
            logger.warning(
                "%s failed (%s). Retrying in %.1fs (attempt %d/%d)...",
                label,
                type(exc).__name__,
                delay,
                attempt + 1,
                max_retries,
            )
            time.sleep(delay)
    assert last_err is not None
    raise last_err


def build_atlas_variant_url(
    variant_str: str,
    *,
    biosample: str | None = None,
    modalities: tuple[str, ...] = ("RNA_SEQ", "DNASE", "CHIP_TF"),
) -> str:
    """Construct a clickable AlphaGenome Atlas deep-link for a 1-based SNV."""
    params = [
        f"q={quote(variant_str, safe=':')}",
        "m=variant",
    ]
    l_items = ["avi"] + [f"section:{m}" for m in modalities]
    params.append(f"lItems={quote(','.join(l_items), safe=':,')}")
    if biosample:
        params.append(
            f"f={quote(f'BIOSAMPLE_NAME:{biosample}', safe=':,')}"
        )
    return f"{ALPHAGENOME_ATLAS_BASE_URL}?{'&'.join(params)}"


def build_atlas_locus_url(
    chrom: str,
    start_0based: int,
    end_0based: int,
    *,
    biosample: str | None = None,
    modalities: tuple[str, ...] = ("RNA_SEQ", "DNASE", "CAGE", "CHIP_TF"),
) -> str:
    """Construct an AlphaGenome Atlas locus link (converting 0-based to 1-based closed)."""
    start_1 = start_0based + 1
    end_1 = end_0based
    locus = f"{chrom}:{start_1}-{end_1}"
    params = [
        f"q={quote(locus, safe=':-')}",
        "m=locus",
        f"i={quote(locus, safe=':-')}",
    ]
    l_items = ["avi"] + [f"section:{m}" for m in modalities]
    params.append(f"lItems={quote(','.join(l_items), safe=':,')}")
    if biosample:
        params.append(
            f"f={quote(f'BIOSAMPLE_NAME:{biosample}', safe=':,')}"
        )
    return f"{ALPHAGENOME_ATLAS_BASE_URL}?{'&'.join(params)}"
