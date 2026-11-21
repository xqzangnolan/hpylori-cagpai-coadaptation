#!/usr/bin/env python3
"""
HA1: Build the 15,977-SNP global haplotype matrix from GWAS results and ALN.

This script merges the former HA1-HA3 steps:
  1. Extract SNP coordinates from the filtered GWAS high-significance table.
  2. Extract these coordinates from the full-length global alignment.
  3. Remove the 26695 reference row after coordinate extraction.

Main starting inputs:
  - GWAS highsig result table
  - full-length global alignment (.aln)

Outputs:
  - 1.15977sites_pval10.txt
  - 2.sites_custom_15977.txt
  - sites_custom_15977.9622.txt
"""

from pathlib import Path
import numpy as np
import pandas as pd


GWAS_HIGHSIG_TABLE = Path(
    "/Users/fernandaordonez/Desktop/4.Project3_ALLANP/"
    "2.RPS_Europe_Typical_AllSNP_cagF/"
    "1.EUoutput_filtered_highsig25_excludecagPAI_up3down3.txt"
)

GLOBAL_ALN = Path(
    "/Users/fernandaordonez/Desktop/0.HPDatabase/1.database9621/"
    "1.fastSNP/1.aln/merged_global9621_and_HE_NC38-2.aln"
)

POSITION_FILE = Path(
    "/Users/fernandaordonez/Desktop/4.Project3_ALLANP/"
    "3.hyplotype/1.SNP/1.15977sites_pval10.txt"
)

MATRIX_WITH_REFERENCE = Path(
    "/Users/fernandaordonez/Desktop/4.Project3_ALLANP/"
    "3.hyplotype/2.haplotypep_GLOBALout/2.sites_custom_15977.txt"
)

MATRIX_FORMAL_STRAINS = Path(
    "/Users/fernandaordonez/Desktop/4.Project3_ALLANP/"
    "3.hyplotype/2.haplotypep_GLOBALout/sites_custom_15977.9622.txt"
)

REFERENCE_STRAIN = ">26695.fasta.delta.3"


def extract_positions() -> list[int]:
    POSITION_FILE.parent.mkdir(parents=True, exist_ok=True)
    positions = []
    with GWAS_HIGHSIG_TABLE.open("r", encoding="utf-8", errors="replace") as fin, \
            POSITION_FILE.open("w", encoding="utf-8") as fout:
        for line in fin:
            line = line.strip()
            if not line:
                continue
            pos = int(line.split()[0])
            positions.append(pos)
            fout.write(f"{pos}\n")
    return positions


def extract_haplotype_matrix(positions: list[int]) -> pd.DataFrame:
    MATRIX_WITH_REFERENCE.parent.mkdir(parents=True, exist_ok=True)
    strains = []
    sequence_rows = []

    with GLOBAL_ALN.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                strains.append(line)
            else:
                sequence_rows.append([line[i - 1] for i in positions])

    if len(strains) != len(sequence_rows):
        raise RuntimeError(
            f"Header/sequence count mismatch: {len(strains)} headers, "
            f"{len(sequence_rows)} sequences"
        )

    df = pd.DataFrame(sequence_rows, columns=positions)
    df.insert(0, "strain", strains)
    df.to_csv(MATRIX_WITH_REFERENCE, sep="\t", index=False)
    return df


def remove_reference(df: pd.DataFrame) -> pd.DataFrame:
    formal = df[df["strain"] != REFERENCE_STRAIN].copy()
    formal.to_csv(MATRIX_FORMAL_STRAINS, sep="\t", index=False)
    return formal


def main() -> None:
    positions = extract_positions()
    print(f"Positions written: {len(positions)} -> {POSITION_FILE}")

    # Reload from file to ensure exact reproducibility of the saved coordinate list.
    positions = list(np.loadtxt(POSITION_FILE, dtype=int))
    matrix = extract_haplotype_matrix(positions)
    print(f"Matrix with reference: {matrix.shape} -> {MATRIX_WITH_REFERENCE}")

    formal = remove_reference(matrix)
    print(f"Formal-strain matrix: {formal.shape} -> {MATRIX_FORMAL_STRAINS}")


if __name__ == "__main__":
    main()

