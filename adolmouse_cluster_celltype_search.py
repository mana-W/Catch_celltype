#!/usr/bin/env python3
"""
Rank Linnarsson adolescent mouse cell types for each Seurat cluster marker list.

"""

from __future__ import annotations

import argparse
import csv
import html.parser
import json
import math
import re
import sys
import urllib.request
from collections import defaultdict
from pathlib import Path


GENESEARCH_URL = "https://linnarssonlab.org/adolmouse/genesearch.html"
EXPRSTRINGS_URL = "https://linnarssonlab.org/js/exprstrings.js"


class CellTypeTableParser(html.parser.HTMLParser):
    def __init__(self) -> None:
        super().__init__()
        self.rows = []
        self._row_id = None
        self._in_td = False
        self._tds = []
        self._buf = []

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if tag == "tr" and attrs.get("id", "").startswith("row"):
            self._row_id = int(attrs["id"].replace("row", ""))
            self._tds = []
        elif self._row_id is not None and tag == "td":
            self._in_td = True
            self._buf = []

    def handle_data(self, data):
        if self._in_td:
            self._buf.append(data)

    def handle_endtag(self, tag):
        if self._row_id is not None and tag == "td":
            text = " ".join("".join(self._buf).split())
            self._tds.append(text)
            self._in_td = False
            self._buf = []
        elif tag == "tr" and self._row_id is not None:
            if len(self._tds) >= 3:
                self.rows.append(
                    {
                        "row_id": self._row_id,
                        "index": self._tds[0],
                        "name": self._tds[1],
                        "description": self._tds[2],
                    }
                )
            self._row_id = None
            self._tds = []


def download_if_missing(url: str, path: Path, refresh: bool = False) -> None:
    if path.exists() and not refresh:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    print(f"Downloading {url}", file=sys.stderr)
    with urllib.request.urlopen(url) as response:
        path.write_bytes(response.read())


def extract_js_var(text: str, name: str):
    match = re.search(r"\bvar\s+" + re.escape(name) + r"\s*=", text)
    if not match:
        raise ValueError(f"Could not find JS variable {name}")
    i = match.end()
    while i < len(text) and text[i].isspace():
        i += 1
    if i >= len(text) or text[i] not in "[{":
        raise ValueError(f"Unexpected start for JS variable {name}")
    open_char = text[i]
    close_char = "]" if open_char == "[" else "}"
    depth = 0
    in_string = False
    escaped = False
    for j in range(i, len(text)):
        ch = text[j]
        if in_string:
            if escaped:
                escaped = False
            elif ch == "\\":
                escaped = True
            elif ch == '"':
                in_string = False
        else:
            if ch == '"':
                in_string = True
            elif ch == open_char:
                depth += 1
            elif ch == close_char:
                depth -= 1
                if depth == 0:
                    return json.loads(text[i : j + 1])
    raise ValueError(f"Could not parse JS variable {name}")


def load_linnarsson(cache_dir: Path, refresh: bool = False):
    html_path = cache_dir / "genesearch.html"
    js_path = cache_dir / "exprstrings.js"
    download_if_missing(GENESEARCH_URL, html_path, refresh)
    download_if_missing(EXPRSTRINGS_URL, js_path, refresh)

    parser = CellTypeTableParser()
    parser.feed(html_path.read_text(errors="replace"))
    celltypes = {row["row_id"]: row for row in parser.rows}

    js_text = js_path.read_text(errors="replace")
    gene2idx = extract_js_var(js_text, "gene2idx")
    maxexprs = extract_js_var(js_text, "maxexprs")
    thresstrings = extract_js_var(js_text, "thresstrings")
    exprstrings = extract_js_var(js_text, "exprstrings")

    missing_rows = sorted(set(range(len(thresstrings))) - set(celltypes))
    if missing_rows:
        raise ValueError(f"Missing cell type rows in HTML: {missing_rows[:5]}")

    return gene2idx, maxexprs, thresstrings, exprstrings, celltypes


def read_cluster_markers(path: Path):
    clusters = defaultdict(list)
    seen = defaultdict(set)
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        if "cluster" not in reader.fieldnames or "gene" not in reader.fieldnames:
            raise ValueError("Input CSV must contain `cluster` and `gene` columns")
        for row in reader:
            cluster = str(row["cluster"])
            gene = row["gene"].strip()
            if gene and gene not in seen[cluster]:
                clusters[cluster].append(gene)
                seen[cluster].add(gene)
    return dict(clusters)


def cluster_sort_key(cluster: str):
    return (0, int(cluster)) if cluster.isdigit() else (1, cluster)


def expression_for_gene(exprstring: str, gene_idx: int, maxexpr: float) -> tuple[int, float]:
    ebyte_low = ord(exprstring[2 * gene_idx]) - 40
    ebyte_high = ord(exprstring[2 * gene_idx + 1]) - 40
    encoded = ebyte_high * 50 + ebyte_low
    expr = encoded / 2500.0 * maxexpr
    return encoded, expr


def rank_celltypes_for_genes(
    genes,
    gene2idx,
    maxexprs,
    thresstrings,
    exprstrings,
    celltypes,
    threshold: float,
):
    threschar = math.floor((50 * threshold) + 40)
    gene_idxs = [gene2idx[g.lower()] for g in genes]
    weights = list(range(len(gene_idxs), 0, -1))
    rows = []
    for row_id, thresstring in enumerate(thresstrings):
        exprstring = exprstrings[row_id]
        detected_genes = []
        expr_values = []
        encoded_values = []
        weighted_detected = 0.0
        weighted_expr = 0.0
        for pos, (gene, gene_idx, weight) in enumerate(zip(genes, gene_idxs, weights), start=1):
            detected = ord(thresstring[gene_idx]) >= threschar
            encoded, expr = expression_for_gene(exprstring, gene_idx, maxexprs[gene_idx])
            encoded_values.append(encoded)
            expr_values.append(expr)
            if detected:
                detected_genes.append(gene)
                weighted_detected += weight
            weighted_expr += weight * (encoded / 2500.0)

        detected_count = len(detected_genes)
        score = detected_count * 10000.0 + weighted_detected * 100.0 + weighted_expr
        ct = celltypes[row_id]
        rows.append(
            {
                "row_id": row_id,
                "celltype_index": ct["index"],
                "celltype_name": ct["name"],
                "description": ct["description"],
                "detected_count": detected_count,
                "detected_genes": ";".join(detected_genes),
                "weighted_detected": round(weighted_detected, 4),
                "weighted_expr": round(weighted_expr, 6),
                "score": round(score, 6),
                "expr_values": ";".join(f"{x:.4g}" for x in expr_values),
                "encoded_values": ";".join(str(x) for x in encoded_values),
            }
        )

    rows.sort(
        key=lambda r: (
            -r["detected_count"],
            -r["weighted_detected"],
            -r["weighted_expr"],
            r["celltype_index"],
        )
    )
    for rank, row in enumerate(rows, start=1):
        row["rank"] = rank
    return rows


def choose_query_genes(marker_genes, gene2idx, query_gene_count: int):
    recognized = []
    skipped = []
    for gene in marker_genes:
        if gene.lower() in gene2idx:
            recognized.append(gene)
            if len(recognized) == query_gene_count:
                break
        else:
            skipped.append(gene)
    return recognized, skipped


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Rank Linnarsson adolescent mouse cell types from cluster marker genes."
    )
    parser.add_argument(
        "--markers",
        default="markers_top200_combined.csv",
        type=Path,
        help="Seurat marker CSV with cluster and gene columns.",
    )
    parser.add_argument(
        "--outdir",
        default="adolmouse_celltype_search",
        type=Path,
        help="Output directory.",
    )
    parser.add_argument("--query-gene-count", type=int, default=10)
    parser.add_argument("--top-n", type=int, default=10)
    parser.add_argument("--threshold", type=float, default=0.95)
    parser.add_argument("--refresh-cache", action="store_true")
    args = parser.parse_args()

    args.outdir.mkdir(parents=True, exist_ok=True)
    cache_dir = args.outdir / "cache"

    gene2idx, maxexprs, thresstrings, exprstrings, celltypes = load_linnarsson(
        cache_dir, args.refresh_cache
    )
    clusters = read_cluster_markers(args.markers)

    summary_rows = []
    long_rows = []
    for cluster in sorted(clusters, key=cluster_sort_key):
        marker_genes = clusters[cluster]
        query_genes, skipped_before_10 = choose_query_genes(
            marker_genes, gene2idx, args.query_gene_count
        )
        if len(query_genes) < args.query_gene_count:
            print(
                f"Warning: cluster {cluster} only has {len(query_genes)} recognized genes",
                file=sys.stderr,
            )
        ranked = rank_celltypes_for_genes(
            query_genes,
            gene2idx,
            maxexprs,
            thresstrings,
            exprstrings,
            celltypes,
            args.threshold,
        )
        for row in ranked:
            out = {
                "cluster": cluster,
                "query_genes": ";".join(query_genes),
                "query_gene_count": len(query_genes),
                "skipped_unrecognized_before_query_complete": ";".join(skipped_before_10),
                **row,
            }
            long_rows.append(out)

        top_rows = ranked[: args.top_n]
        top_candidates = " | ".join(
            f"{r['rank']}:{r['celltype_name']} ({r['description']}; "
            f"{r['detected_count']}/{len(query_genes)})"
            for r in top_rows
        )
        for row in top_rows[:3]:
            summary_rows.append(
                {
                    "cluster": cluster,
                    "query_genes": ";".join(query_genes),
                    "query_gene_count": len(query_genes),
                    "skipped_unrecognized_before_query_complete": ";".join(
                        skipped_before_10
                    ),
                    "best_celltype_name": row["celltype_name"],
                    "best_description": row["description"],
                    "best_detected_count": row["detected_count"],
                    "best_detected_genes": row["detected_genes"],
                    "top_candidates": top_candidates,
                }
            )

    summary_path = args.outdir / "cluster_best3_gene_celltypes.csv"
    long_path = args.outdir / "cluster_celltype_rank_long.csv"
    with summary_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(summary_rows[0]))
        writer.writeheader()
        writer.writerows(summary_rows)
    with long_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(long_rows[0]))
        writer.writeheader()
        writer.writerows(long_rows)

    print(f"Wrote {summary_path}")
    print(f"Wrote {long_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
