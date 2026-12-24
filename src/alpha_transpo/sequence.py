"""Reference DNA fetching and exact dinucleotide-preserving sequence shuffling."""

from __future__ import annotations

import hashlib
import json
import logging
from collections import defaultdict
from pathlib import Path

import numpy as np
import requests

from alpha_transpo.config import CACHE_DIR, retry_with_backoff

logger = logging.getLogger(__name__)

UCSC_SEQ_API = "https://api.genome.ucsc.edu/getData/sequence"


def fetch_hg38_sequence(
    chrom: str,
    start_0based: int,
    end_0based: int,
    *,
    cache_dir: Path | None = None,
) -> str:
    """Fetch uppercase hg38 forward-strand DNA for 0-based half-open [start, end)."""
    if end_0based <= start_0based:
        raise ValueError(f"Invalid interval [{start_0based}, {end_0based})")

    cache_root = cache_dir or (CACHE_DIR / "sequences")
    cache_root.mkdir(parents=True, exist_ok=True)
    key = f"{chrom}_{start_0based}_{end_0based}"
    cache_file = cache_root / f"{key}.json"

    if cache_file.exists():
        data = json.loads(cache_file.read_text(encoding="utf-8"))
        seq = str(data["dna"]).upper()
        if len(seq) == (end_0based - start_0based):
            return seq

    def _request() -> str:
        resp = requests.get(
            UCSC_SEQ_API,
            params={
                "genome": "hg38",
                "chrom": chrom,
                "start": int(start_0based),
                "end": int(end_0based),
            },
            timeout=30,
        )
        resp.raise_for_status()
        payload = resp.json()
        dna = str(payload["dna"]).upper()
        if len(dna) != (end_0based - start_0based):
            raise RuntimeError(
                f"Expected {end_0based - start_0based} bp for {chrom}:{start_0based}-{end_0based}, "
                f"got {len(dna)} bp."
            )
        return dna

    seq = retry_with_backoff(
        _request, label=f"UCSC sequence {chrom}:{start_0based}-{end_0based}"
    )
    cache_file.write_text(
        json.dumps(
            {
                "chrom": chrom,
                "start": start_0based,
                "end": end_0based,
                "dna": seq,
            }
        ),
        encoding="utf-8",
    )
    return seq


def dinuc_shuffle(seq: str, *, seed: int = 42, max_attempts: int = 20) -> str:
    """Exact Altschul-Erickson dinucleotide-preserving shuffle.

    Preserves:
    - Exact sequence length
    - First and last characters
    - Exact mononucleotide and all 16 dinucleotide transition counts
    - Never introduces 'N' bases (if input contains only A/C/G/T).
    """
    seq = seq.upper()
    n = len(seq)
    if n <= 3:
        return seq

    rng = np.random.default_rng(seed)

    # Build directed multigraph of consecutive base transitions.
    edge_lists: dict[str, list[str]] = defaultdict(list)
    for i in range(n - 1):
        edge_lists[seq[i]].append(seq[i + 1])

    end_char = seq[-1]
    # Include the terminal base even if it has no outgoing edge (it occurs only at the end),
    # so the Eulerian walk can finish on it.
    nodes = sorted(set(edge_lists.keys()) | {end_char})

    # If the sequence is homopolymeric or trivially degenerate, return as-is.
    if len(nodes) <= 1:
        return seq

    for attempt in range(max_attempts):
        # Step 1: Choose a random last-edge tree rooted at end_char.
        # Every vertex v != end_char picks one outgoing edge as its final exit edge;
        # the graph of chosen last edges must be acyclic (a spanning arborescence into end_char).
        last_edge: dict[str, str] = {}
        valid_tree = False
        for _ in range(200):
            candidate: dict[str, str] = {}
            for u in nodes:
                if u == end_char:
                    continue
                outs = edge_lists[u]
                candidate[u] = outs[int(rng.integers(0, len(outs)))]

            # Check that every u != end_char reaches end_char without a cycle.
            ok = True
            for u in nodes:
                if u == end_char:
                    continue
                curr = u
                visited = {curr}
                while curr != end_char:
                    curr = candidate.get(curr, "")
                    if not curr or curr in visited:
                        ok = False
                        break
                    visited.add(curr)
                if not ok:
                    break
            if ok:
                last_edge = candidate
                valid_tree = True
                break

        if not valid_tree:
            # Fallback: use the original sequence's last-occurrence edges (guaranteed valid tree).
            last_pos: dict[str, int] = {}
            for i in range(n - 1):
                last_pos[seq[i]] = i
            last_edge = {
                u: seq[idx + 1]
                for u, idx in last_pos.items()
                if u != end_char
            }

        # Step 2: Randomly permute all remaining outgoing edges at each node,
        # placing the chosen last_edge at the very end.
        remaining: dict[str, list[str]] = {}
        for u in nodes:
            outs = list(edge_lists.get(u, []))
            if u != end_char and u in last_edge:
                outs.remove(last_edge[u])
                perm = [outs[i] for i in rng.permutation(len(outs))]
                perm.append(last_edge[u])
            else:
                perm = [outs[i] for i in rng.permutation(len(outs))]
            remaining[u] = perm

        # Step 3: Walk the Eulerian trail starting from seq[0].
        cursors = {u: 0 for u in nodes}
        out = [seq[0]]
        curr = seq[0]
        while cursors[curr] < len(remaining[curr]):
            nxt = remaining[curr][cursors[curr]]
            cursors[curr] += 1
            out.append(nxt)
            curr = nxt

        shuffled = "".join(out)
        if len(shuffled) == n and (shuffled != seq or attempt == max_attempts - 1):
            return shuffled

    return seq


def deterministic_seed_for_te(te_id: str, replicate_idx: int) -> int:
    """Stable integer seed derived from TE identifier and replicate index."""
    digest = hashlib.sha256(f"{te_id}::rep={replicate_idx}".encode("utf-8")).digest()
    return int.from_bytes(digest[:4], "little")
