#!/usr/bin/env python3
"""Recalculate >9,000-strain PRS using Top1 SNP from every existing block.

The physical block definitions are not changed. The final Top3 set contains
30 block_id units (10 multi-region candidate blocks and 20 singleton
gene/region units). This script retains rank 1 from each unit, giving 30 SNPs.

The scoring definition is intentionally identical to the preceding Top3 PRS:
all 1,425 TypicalEU strains are pooled, gaps participate in the major-character
count, and a strain receives beta whenever its character differs from the
pooled TypicalEU major character.
"""

import csv
from collections import OrderedDict
from pathlib import Path


BASE = Path(
    "/Users/fernandaordonez/Desktop/4.Project3_ALLANP/1.0CORE/"
    "2.RPS_Europe_Typical_AllSNP_cagF/3.V4PRS_5707_each_gene_3hits_2block/"
    "2.consider_all_block"
)
TOP3_DIR = BASE / "2.PRS_keepTop3_each10block"
TOP3_RESULT_DIR = TOP3_DIR / "1.keepTOP3"
OUT = TOP3_DIR / "2.keepTOP1" / "1.caculate_process"

MASTER = (
    BASE / "1.top10_for_haplotype/2.final_TOP10_TOP3_summary/"
    "all_variants_TOP10_TOP3_selection_master.tsv"
)
TOP3_MATRIX = TOP3_RESULT_DIR / "2.9622variant_strain_base_TOP3_each10block_matrix.txt"
TOP3_MAJOR = TOP3_RESULT_DIR / "3.EU_TypicalEU_major_alleles_TOP3_each10block.tsv"

SELECTED_OUT = OUT / "1.selected_TOP1_each10block_variants.tsv"
MATRIX_OUT = OUT / "2.9622variant_strain_base_TOP1_each10block_matrix.txt"
MAJOR_OUT = OUT / "3.EU_TypicalEU_major_alleles_TOP1_each10block.tsv"
PRS_OUT = OUT / "4.PRS_all_strains_keepTop1_each10block.tsv"
QC_OUT = OUT / "5.PRS_keepTop1_each10block_QC_summary.tsv"

VACA_START, VACA_END = 938415, 942287
HOPQ_START, HOPQ_END = 1243583, 1245508
ALGINATE_START, ALGINATE_END = 907503, 912294


def is_true(value: str) -> bool:
    return str(value).strip().lower() == "true"


def read_top1():
    with MASTER.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fieldnames = reader.fieldnames
        rows = [
            row for row in reader
            if is_true(row["used_in_final_TOP3"])
            and int(float(row["rank_in_detected_block"])) == 1
        ]

    rows.sort(key=lambda r: (int(float(r["block_index"])), int(r["variant"])))
    block_ids = [row["block_id"] for row in rows]
    variants = [int(row["variant"]) for row in rows]
    if len(rows) != 30 or len(set(block_ids)) != 30:
        raise ValueError(
            f"Expected one Top1 SNP from each of 30 block units; "
            f"found rows={len(rows)}, unique_blocks={len(set(block_ids))}"
        )
    if len(set(variants)) != len(variants):
        raise ValueError("Duplicated SNP position in final Top1 selection")
    candidate_blocks = {r["block_id"] for r in rows if is_true(r["candidate_block"])}
    if len(candidate_blocks) != 10:
        raise ValueError(f"Expected 10 multi-region candidate blocks; found {len(candidate_blocks)}")
    return rows, fieldnames


def read_major(selected_variants):
    with TOP3_MAJOR.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fieldnames = reader.fieldnames
        rows = [row for row in reader if int(row["variant"]) in selected_variants]
    if len(rows) != len(selected_variants):
        raise ValueError("Not every Top1 SNP has a pooled TypicalEU major character")
    return rows, fieldnames


def write_table(path, rows, fieldnames):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def calculate(top1_rows, major_rows):
    beta = {int(r["variant"]): float(r["beta"]) for r in top1_rows}
    major = {int(r["variant"]): r["major_base"] for r in major_rows}
    selected = set(beta)
    scores = OrderedDict()
    matrix_rows = 0

    with TOP3_MATRIX.open(newline="") as source, MATRIX_OUT.open("w", newline="") as target:
        reader = csv.DictReader(source, delimiter="\t")
        writer = csv.DictWriter(
            target,
            fieldnames=["variant", "strain9622", "base"],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        for row in reader:
            pos = int(row["variant"])
            if pos not in selected:
                continue
            writer.writerow({"variant": pos, "strain9622": row["strain9622"], "base": row["base"]})
            matrix_rows += 1
            strain = row["strain9622"]
            if strain not in scores:
                scores[strain] = [0.0, 0.0, 0.0, 0.0]
            contribution = beta[pos] if row["base"] != major[pos] else 0.0
            scores[strain][0] += contribution
            if not VACA_START <= pos <= VACA_END:
                scores[strain][1] += contribution
            if not HOPQ_START <= pos <= HOPQ_END:
                scores[strain][2] += contribution
            if not ALGINATE_START <= pos <= ALGINATE_END:
                scores[strain][3] += contribution

    expected_rows = 9622 * len(selected)
    if matrix_rows != expected_rows:
        raise ValueError(f"Top1 matrix rows={matrix_rows}; expected {expected_rows}")
    if len(scores) != 9622:
        raise ValueError(f"PRS strains={len(scores)}; expected 9622")
    return scores, matrix_rows


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    top1_rows, master_fields = read_top1()
    write_table(SELECTED_OUT, top1_rows, master_fields)
    selected = {int(r["variant"]) for r in top1_rows}

    major_rows, major_fields = read_major(selected)
    major_rows.sort(key=lambda r: int(r["variant"]))
    write_table(MAJOR_OUT, major_rows, major_fields)

    scores, matrix_rows = calculate(top1_rows, major_rows)
    prs_fields = [
        "strain9622",
        "PRS_total_0core3POP_keepTop1_each10block",
        "PRS_total_0core3POP_keepTop1_each10block_excludeVacA",
        "PRS_total_0core3POP_keepTop1_each10block_excludehopQ",
        "PRS_total_0core3POP_keepTop1_each10block_excludeAlginate",
    ]
    prs_rows = []
    for strain, values in scores.items():
        prs_rows.append(dict(zip(prs_fields, [strain] + values)))
    write_table(PRS_OUT, prs_rows, prs_fields)

    candidate_blocks = {r["block_id"] for r in top1_rows if is_true(r["candidate_block"])}
    singleton_blocks = {r["block_id"] for r in top1_rows if not is_true(r["candidate_block"])}
    qc_rows = [
        {"metric": "existing_block_units", "value": 30},
        {"metric": "multi_region_candidate_blocks", "value": len(candidate_blocks)},
        {"metric": "singleton_gene_or_region_blocks", "value": len(singleton_blocks)},
        {"metric": "final_TOP1_variants", "value": len(selected)},
        {"metric": "strains", "value": len(scores)},
        {"metric": "matrix_rows", "value": matrix_rows},
        {"metric": "vacA_variants_excluded", "value": sum(VACA_START <= p <= VACA_END for p in selected)},
        {"metric": "hopQ_variants_excluded", "value": sum(HOPQ_START <= p <= HOPQ_END for p in selected)},
        {"metric": "alginate_variants_excluded", "value": sum(ALGINATE_START <= p <= ALGINATE_END for p in selected)},
    ]
    write_table(QC_OUT, qc_rows, ["metric", "value"])
    for row in qc_rows:
        print(f"{row['metric']}: {row['value']}")
    print(f"PRS output: {PRS_OUT}")


if __name__ == "__main__":
    main()
