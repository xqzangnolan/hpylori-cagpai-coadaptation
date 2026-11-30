#!/usr/bin/env python3
"""vacA typing using A/Q/S at the 26695-A33 homolog and R/K at R496."""

from collections import Counter, defaultdict
from pathlib import Path
import csv
import subprocess

ROOT = Path("/Users/fernandaordonez/Desktop/4.Project3_ALLANP/1.0CORE/10.genotypingVacA_HOPQ/1.vacAtyping")
REF_DIR = ROOT / "1.targetS1S2m1M2" / "AAref"
OLD_DIR = ROOT / "multicopy_fragment_stitching"
OUT = ROOT / "3.Our_vacA_AA33AQ_R49"

REF_26695 = REF_DIR / "vacA_26695_s1i1m1_AA.fasta"
REF_TX30A = REF_DIR / "vacA_Tx30a_s2m2_AA.fasta"
BASE_REF_ALIGNMENT = OLD_DIR / "three_reference_vacA.aligned.faa"
GLOBAL_ALIGNMENT = OLD_DIR / "global9164_all_HP0887_candidates.reference_anchored_alignment.faa"
COPY_META = OLD_DIR / "global9164_vacA_all_candidates_copy_level_typing.csv"
ORIGINAL_FINAL = OLD_DIR / "global9164_vacA_s_i_m_typing_FINAL.csv"
MAFFT = Path("/opt/homebrew/bin/mafft")


def read_fasta(path):
    records, name, chunks = {}, None, []
    with path.open() as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records[name] = "".join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line)
    if name is not None:
        records[name] = "".join(chunks)
    return records


def write_fasta(records, path):
    with path.open("w") as out:
        for name, seq in records.items():
            out.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                out.write(seq[i:i + 80] + "\n")


def alignment_column_for_ungapped_residue(aligned_seq, residue_number):
    observed = 0
    for column, aa in enumerate(aligned_seq):
        if aa != "-":
            observed += 1
        if observed == residue_number:
            return column
    raise ValueError(f"Residue {residue_number} is absent from the reference.")


def residue_number_at_column(aligned_seq, column):
    if aligned_seq[column] == "-":
        return ""
    return sum(aa != "-" for aa in aligned_seq[:column + 1])


def run(command, stdout_path):
    with stdout_path.open("w") as out:
        subprocess.run([str(x) for x in command], stdout=out, check=True)


def unique_in_order(values):
    return list(dict.fromkeys(values))


def type_from_residues(residues, mapping, prefix):
    informative = unique_in_order(x for x in residues if x not in {"-", "X", "*", "?", ""})
    recognized = unique_in_order(mapping[x] for x in informative if x in mapping)
    unrecognized = [x for x in informative if x not in mapping]
    if not informative:
        return "NA"
    if len(recognized) == 1 and not unrecognized:
        return recognized[0]
    if len(recognized) > 1 and not unrecognized:
        return "|".join(recognized)
    return f"{prefix}_ambiguous"


def resolve_a33_residue(residues):
    """Resolve multicopy/fragment A33 residues using A > Q > S > other > gap."""
    values = unique_in_order(x if x else "-" for x in residues)
    informative = [x for x in values if x not in {"-", "X", "*", "?"}]
    if not informative:
        return "-"
    for preferred in ("A", "Q", "S"):
        if preferred in informative:
            return preferred
    return informative[0] if len(informative) == 1 else "|".join(informative)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    if not MAFFT.exists():
        raise FileNotFoundError(f"MAFFT not found: {MAFFT}")

    # Add 26695 to the exact three-reference alignment that was previously used
    # to anchor all 10,773 global candidates. This preserves identical columns.
    four_ref_aln_path = OUT / "four_reference_with_26695.fixed_global_coordinates.aligned.faa"
    run([
        MAFFT, "--quiet", "--inputorder", "--addfragments", REF_26695,
        "--keeplength", BASE_REF_ALIGNMENT,
    ], four_ref_aln_path)
    ref_aln = read_fasta(four_ref_aln_path)
    key26695 = next(k for k in ref_aln if "26695" in k)
    keytx30a = next(k for k in ref_aln if "Tx30a" in k)

    col_a33 = alignment_column_for_ungapped_residue(ref_aln[key26695], 33)
    col_r496 = alignment_column_for_ungapped_residue(ref_aln[key26695], 496)
    diagnostic = [
        ("s", "A33", 33, col_a33),
        ("m", "R496", 496, col_r496),
    ]

    mapping_rows = []
    for region, anchor, pos26695, column in diagnostic:
        for ref_name, seq in ref_aln.items():
            mapping_rows.append({
                "region": region,
                "26695_anchor": anchor,
                "26695_ungapped_residue_number": pos26695,
                "alignment_column_1based": column + 1,
                "reference": ref_name,
                "reference_residue": seq[column],
                "reference_ungapped_residue_number": residue_number_at_column(seq, column),
            })
    with (OUT / "AA33_R496_reference_mapping.csv").open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(mapping_rows[0]))
        writer.writeheader()
        writer.writerows(mapping_rows)

    # Reuse the existing global alignment built from BASE_REF_ALIGNMENT. The
    # diagnostic columns are discovered from 26695 and are never hard-coded.
    global_aln = read_fasta(GLOBAL_ALIGNMENT)

    with COPY_META.open(newline="") as fh:
        copy_meta = list(csv.DictReader(fh))
    meta_by_qid = {row["qid"]: row for row in copy_meta}
    qids_by_strain = defaultdict(list)
    for row in copy_meta:
        qids_by_strain[row["strain"]].append(row["qid"])

    copy_rows = []
    for qid, meta in meta_by_qid.items():
        seq = global_aln.get(qid, "")
        aa33 = seq[col_a33] if len(seq) > col_a33 else ""
        aa496 = seq[col_r496] if len(seq) > col_r496 else ""
        copy_rows.append({
            "strain": meta["strain"],
            "qid": qid,
            "copy_index": meta.get("copy_index", ""),
            "aligned_coverage_aa": meta.get("aligned_coverage_aa", ""),
            "A33_homolog_residue": aa33,
            "A33_s_call": {"A": "s1", "Q": "s1", "S": "s2"}.get(aa33, "NA" if aa33 in "-X*" else "s_ambiguous"),
            "R496_homolog_residue": aa496,
            "R496_m_call": {"R": "m1", "K": "m2"}.get(aa496, "NA" if aa496 in "-X*" else "m_ambiguous"),
        })
    copy_out = OUT / "global9164_vacA_A33AQ_R496_copy_level_typing.csv"
    with copy_out.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(copy_rows[0]))
        writer.writeheader()
        writer.writerows(copy_rows)
    call_by_qid = {row["qid"]: row for row in copy_rows}

    with ORIGINAL_FINAL.open(newline="") as fh:
        original_rows = list(csv.DictReader(fh))

    strain_rows = []
    for old in original_rows:
        strain = old["strain"]
        all_qids = qids_by_strain.get(strain, [])
        full_qids = [
            qid for qid in all_qids
            if int(float(meta_by_qid[qid].get("aligned_coverage_aa", 0) or 0)) >= 1100
        ]
        if full_qids:
            selected = full_qids
            selection = "all_full_copies"
        else:
            selected = [x for x in old.get("used_candidates", "").split(";") if x]
            selected = [x for x in selected if x in call_by_qid]
            if not selected:
                selected = all_qids
            selection = "original_fragment_reconstruction_candidates"

        aa33_values = unique_in_order(call_by_qid[x]["A33_homolog_residue"] for x in selected)
        aa496_values = unique_in_order(call_by_qid[x]["R496_homolog_residue"] for x in selected)
        aa33_resolved = resolve_a33_residue(aa33_values)
        s_call = {"A": "s1", "Q": "s1", "S": "s2"}.get(
            aa33_resolved,
            "NA" if aa33_resolved == "-" else "s_ambiguous",
        )
        m_call = type_from_residues(aa496_values, {"R": "m1", "K": "m2"}, "m")
        old_s, old_m = old.get("s_type", ""), old.get("m_type", "")
        strain_rows.append({
            "strain": strain,
            "selected_candidate_basis": selection,
            "selected_candidate_count": len(selected),
            "selected_candidates": ";".join(selected),
            "A33_homolog_residue": "|".join(aa33_values),
            "A33_residue_resolved": aa33_resolved,
            "s_type_A33AQ": s_call,
            "R496_homolog_residue": "|".join(aa496_values),
            "m_type_R496": m_call,
            "summary_A33AQ_R496": f"{s_call}/{m_call}",
            "original_s_type": old_s,
            "original_i_type": old.get("i_type", ""),
            "original_m_type": old_m,
            "original_summary": old.get("summary", ""),
            "s_concordant_with_original": str(s_call == old_s),
            "m_concordant_with_original": str(m_call == old_m),
        })

    strain_out = OUT / "global9164_vacA_A33AQ_R496_strain_level_typing.csv"
    with strain_out.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(strain_rows[0]))
        writer.writeheader()
        writer.writerows(strain_rows)

    summary_counts = Counter(row["summary_A33AQ_R496"] for row in strain_rows)
    with (OUT / "global9164_vacA_A33AQ_R496_summary_counts.csv").open("w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["summary_A33AQ_R496", "count"])
        writer.writerows(sorted(summary_counts.items(), key=lambda x: (-x[1], x[0])))

    valid_s = [r for r in strain_rows if r["s_type_A33AQ"] in {"s1", "s2"} and r["original_s_type"] in {"s1", "s2"}]
    valid_m = [r for r in strain_rows if r["m_type_R496"] in {"m1", "m2"} and r["original_m_type"] in {"m1", "m2"}]
    qc_rows = [
        ("total_strains", len(strain_rows)),
        ("A33_reference_26695", ref_aln[key26695][col_a33]),
        ("A33_homolog_Tx30a", ref_aln[keytx30a][col_a33]),
        ("R496_reference_26695", ref_aln[key26695][col_r496]),
        ("R496_homolog_Tx30a", ref_aln[keytx30a][col_r496]),
        ("s_valid_comparison_n", len(valid_s)),
        ("s_concordant_n", sum(r["s_type_A33AQ"] == r["original_s_type"] for r in valid_s)),
        ("s_concordance", sum(r["s_type_A33AQ"] == r["original_s_type"] for r in valid_s) / len(valid_s) if valid_s else ""),
        ("m_valid_comparison_n", len(valid_m)),
        ("m_concordant_n", sum(r["m_type_R496"] == r["original_m_type"] for r in valid_m)),
        ("m_concordance", sum(r["m_type_R496"] == r["original_m_type"] for r in valid_m) / len(valid_m) if valid_m else ""),
    ]
    with (OUT / "AA33AQ_R496_QC_summary.csv").open("w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["metric", "value"])
        writer.writerows(qc_rows)

    print(f"strains={len(strain_rows)} copies={len(copy_rows)}")
    for metric, value in qc_rows:
        print(f"{metric}={value}")
    print(strain_out)


if __name__ == "__main__":
    main()
