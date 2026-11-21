#!/usr/bin/env python3
"""Combine three selected Top1 GWAS gene summaries and rank cumulative scores."""

import csv
import re
from decimal import Decimal
from pathlib import Path


HERE = Path(__file__).resolve().parent
BASE_DIR = HERE.parent
INPUT_DIR = BASE_DIR.parent / "4_GWAS_processed_results_TOP1"
GFF = Path("/Users/fernandaordonez/Desktop/4.Project3_ALLANP/26695/26695.gff")
OUTPUT = HERE / "GWAS_TOP1_cumulative_score_of_three_components.csv"
EXCLUDED_OUTPUT = HERE / "excluded_gene_or_ID_HP0517_to_HP0549.txt"

# The extreme cross-comparison (GWAS 1) is intentionally not included.
COMPONENTS = [
    (
        "cagMinus_N30toN17_vs_cagPlus_N17toP14",
        INPUT_DIR
        / "2.EU1425_cagMinus_N30toN17_vs_cagPlus_N17toP14.results"
        / "3.unique_summary_2.EU1425_cagMinus_N30toN17_vs_cagPlus_N17toP14.results.tsv",
    ),
    (
        "cagPlus_N17toP14_vs_gtP14",
        INPUT_DIR
        / "3.EU1425_cagPlus_N17toP14_vs_gtP14.results"
        / "3.unique_summary_3.EU1425_cagPlus_N17toP14_vs_gtP14.results.tsv",
    ),
    (
        "cagMinus_ltN30_vs_N30toN17",
        INPUT_DIR
        / "4.EU1425_cagMinus_ltN30_vs_N30toN17.results"
        / "3.unique_summary_4.EU1425_cagMinus_ltN30_vs_N30toN17.results.tsv",
    ),
]


def excluded_identifiers_from_gff(path):
    """Return gene, or ID when gene is absent, from HP0517 through HP0549."""
    excluded = set()
    inside = False
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            attributes = dict(re.findall(r"(?:^|[;\t])(ID|gene)=([^;\n]+)", line))
            if attributes.get("gene") == "HP0517":
                inside = True
            if inside:
                identifier = attributes.get("gene") or attributes.get("ID")
                if identifier:
                    excluded.add(identifier)
            if attributes.get("gene") == "HP0549" and inside:
                break
    if not {"HP0517", "HP0549"}.issubset(excluded):
        raise ValueError(f"Could not locate complete HP0517-to-HP0549 interval in {path}")
    return excluded


def main():
    for _, summary_file in COMPONENTS:
        if not summary_file.is_file():
            raise FileNotFoundError(summary_file)
    if not GFF.is_file():
        raise FileNotFoundError(GFF)

    excluded = excluded_identifiers_from_gff(GFF)
    labels = [label for label, _ in COMPONENTS]
    scores = {}

    for label, summary_file in COMPONENTS:
        with summary_file.open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            required = {"gene", "max_log10_pvalue"}
            if not reader.fieldnames or not required.issubset(reader.fieldnames):
                raise ValueError(f"Missing required columns in {summary_file}")
            for row in reader:
                gene = row["gene"].strip()
                components = {part.strip() for part in gene.split("|")}
                if components & excluded:
                    continue
                scores.setdefault(gene, {})[label] = Decimal(
                    row["max_log10_pvalue"]
                )

    ranked = []
    for gene, by_label in scores.items():
        values = [by_label.get(label, Decimal(0)) for label in labels]
        ranked.append((gene, values, sum(values, Decimal(0))))
    ranked.sort(key=lambda row: (-row[2], row[0]))

    HERE.mkdir(parents=True, exist_ok=True)
    with OUTPUT.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["gene", *labels, "sum_max_log10_pvalue"])
        for gene, values, total in ranked:
            writer.writerow([gene, *(str(value) for value in values), str(total)])

    EXCLUDED_OUTPUT.write_text(
        "\n".join(sorted(excluded)) + "\n", encoding="utf-8"
    )
    print(f"Components: {len(COMPONENTS)}")
    for label, path in COMPONENTS:
        print(f"  {label}: {path}")
    print(f"Ranked genes: {len(ranked)}")
    print(f"Output: {OUTPUT}")
    print(f"Excluded identifiers: {len(excluded)}; list: {EXCLUDED_OUTPUT}")


if __name__ == "__main__":
    main()
