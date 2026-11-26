"""Reproduce Figure 3c aggregate contrasts for the archived study cohort."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

STATES = np.frombuffer(b"ACGT-", dtype=np.uint8)
SCORE_COLUMN = "PRS_total_0core3POP_keepTop1_each10block"
HIGHLIGHT = "hpAfrica2"
OUTGROUP = "H. acinonychis"
HARDY = "Hardy"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_tsv(path, **kwargs):
    return pd.read_csv(path, sep="\t", keep_default_na=False, **kwargs)


def input_paths(args):
    panel_dir = args.fig3_root / "0.inputs_and_control_selection"
    selection_dir = args.fig3_root / "1.control_selection"
    return {
        "cohort": panel_dir / "cohort_9164.tsv",
        "control_matches": selection_dir / "Control_matching_all_100_replicates.csv",
        "control_genotypes": selection_dir / "Selected_control_genotypes_9164.npz",
        "top1_weights": args.prs_dir / "1.selected_TOP1_each10block_variants.tsv",
        "recorded_prs": args.prs_dir / "4.PRS_all_strains_keepTop1_each10block.tsv",
        "metadata": args.metadata,
    }


def load_cohort(paths):
    cohort = read_tsv(paths["cohort"], dtype={"strain9622": str})
    require(len(cohort) == 9164 and cohort.strain9622.is_unique, "Unexpected cohort IDs")
    require(
        set(cohort.PresenceHP0543) == {"HP0543+", "HP0543-"}
        and cohort.Population.ne("").all(),
        "Cohort must have population and cagF status labels",
    )
    np.testing.assert_array_equal(cohort.index_0based, np.arange(len(cohort)))
    from openpyxl import load_workbook

    columns = ["strain9622", "Population", "Ecotype_x", "PresenceHP0543", "TypicalEU1425", SCORE_COLUMN]
    with paths["metadata"].open("rb") as handle:
        workbook = load_workbook(handle, read_only=True, data_only=True)
        try:
            rows = workbook.worksheets[0].values
            headers = next(rows)
            indices = [headers.index(column) for column in columns]
            metadata = pd.DataFrame(
                (tuple(row[i] for i in indices) for row in rows), columns=columns,
            )
        finally:
            workbook.close()
    metadata["strain9622"] = metadata.strain9622.map(
        lambda value: str(value) if value is not None else "",
    )
    metadata = metadata.loc[metadata.strain9622.isin(cohort.strain9622)]
    metadata = metadata.set_index("strain9622", verify_integrity=True)
    require(set(metadata.index) == set(cohort.strain9622), "Missing cohort IDs in metadata")
    metadata = metadata.loc[cohort.strain9622]
    np.testing.assert_array_equal(metadata.PresenceHP0543, cohort.PresenceHP0543)
    require(metadata.Population.notna().all() and metadata.Population.ne("").all(),
            "Analysis cohort has unassigned populations")
    cohort["Population"] = metadata.Population.to_numpy()
    cohort["is_hardy"] = metadata.Ecotype_x.isin(("Hardy", "Hardy (primate)")).to_numpy()
    reference = metadata.TypicalEU1425.fillna("").ne("").to_numpy()
    require(int(reference.sum()) == 1425, "Expected 1,425 typical hpEurope reference isolates")
    return cohort, metadata, reference


def load_control_panels(paths, cohort, reference, panel, beta):
    with np.load(paths["control_genotypes"], allow_pickle=False) as archive:
        positions = archive["positions"]
        genotype = archive["genotypes"]
        np.testing.assert_array_equal(archive["strain_order"], cohort.strain9622)
    require(
        genotype.shape == (len(cohort), len(positions))
        and len(set(positions)) == len(positions)
        and np.isin(genotype, STATES).all(),
        "Control genotype array contains invalid states or position IDs",
    )

    mapping = pd.read_csv(paths["control_matches"]).sort_values(["replicate", "target_order"])
    np.testing.assert_array_equal(mapping.replicate.unique(), np.arange(1, 101))
    require(
        mapping.groupby("replicate").size().eq(30).all()
        and not mapping.duplicated(["replicate", "control_position"]).any(),
        "Expected 30 distinct controls per replicate",
    )
    targets = mapping.target_variant.to_numpy().reshape(100, 30)
    np.testing.assert_array_equal(np.sort(targets, axis=1), np.tile(np.sort(panel.index), (100, 1)))
    require(set(mapping.control_position) == set(positions), "Control cache and mapping differ")
    control_index = pd.Index(positions).get_indexer(mapping.control_position)
    target_index = panel.index.get_indexer(mapping.target_variant)

    euro_control = genotype[reference]
    counts = np.stack([np.count_nonzero(euro_control == s, axis=0) for s in STATES])
    maxima = counts.max(axis=0)
    ties = (counts == maxima).sum(axis=0)
    require((ties == 1).all(), "Ambiguous control major state in typical hpEurope")
    major = STATES[counts.argmax(axis=0)]

    return genotype != major, control_index.reshape(100, 30), beta[target_index].reshape(100, 30)


def population_groups(cohort):
    included = cohort
    groups = {
        name: rows.index.to_numpy()
        for name, rows in included.groupby("Population", sort=True)
    }
    require(OUTGROUP in groups, f"Missing {OUTGROUP}")
    require(HIGHLIGHT in groups, f"Missing {HIGHLIGHT}")
    groups[HARDY] = cohort.index[cohort.is_hardy & cohort.Population.ne(OUTGROUP)].to_numpy()
    require(len(groups[HARDY]) > 0, "No Hardy isolates found")
    return groups


def main(args):
    paths = input_paths(args)
    cohort, metadata, reference = load_cohort(paths)
    panel = read_tsv(paths["top1_weights"]).set_index("variant", verify_integrity=True)
    require(len(panel) == 30 and panel.block_id.nunique() == 30, "Expected 30 H1 loci")
    beta = panel.beta.to_numpy(dtype=float)
    scores = read_tsv(paths["recorded_prs"], dtype={"strain9622": str}).set_index(
        "strain9622", verify_integrity=True,
    ).loc[cohort.strain9622, SCORE_COLUMN].to_numpy(dtype=float)
    np.testing.assert_allclose(scores, pd.to_numeric(metadata[SCORE_COLUMN]), atol=1e-10, rtol=0)
    require(np.isfinite(beta).all() and np.isfinite(scores).all(), "Nonfinite archived inputs")
    mismatch, indices, weights = load_control_panels(paths, cohort, reference, panel, beta)
    groups = population_groups(cohort)
    positive = cohort.PresenceHP0543.eq("HP0543+").to_numpy()
    focal = groups[HIGHLIGHT]
    require(len(focal) == 77 and not positive[focal].any(), "Unexpected hpAfrica2 baseline")
    require(len(groups[OUTGROUP]) == 5 and not positive[groups[OUTGROUP]].any(),
            "Unexpected outgroup composition")
    require(len(groups[HARDY]) == 50, "Expected the Hardy group excluding the outgroup")

    def group_summary(ids):
        frequencies = mismatch[ids].mean(axis=0)
        return scores[ids].mean(), (frequencies[indices] * weights).sum(axis=1)

    focal_mean, focal_controls = group_summary(focal)
    tables = {}
    for subset in ("all_isolates", "cagF_negative", "cagF_positive"):
        rows = []
        for name, ids in groups.items():
            if name not in (HIGHLIGHT, OUTGROUP):
                if subset == "cagF_negative":
                    ids = ids[~positive[ids]]
                elif subset == "cagF_positive":
                    ids = ids[positive[ids]]
            if len(ids) < 5:
                continue
            observed, controls = group_summary(ids)
            low, median, high = np.quantile(focal_controls - controls, [0.025, 0.50, 0.975])
            rows.append({
                "partner": name, "n_hpAfrica2": len(focal), "n_partner": len(ids),
                "hpAfrica2_mean": focal_mean, "partner_mean": observed,
                "observed_difference": focal_mean - observed,
                "control_p025": low, "control_median": median, "control_p975": high,
            })
        tables[subset] = pd.DataFrame(rows).sort_values("observed_difference", ascending=False, kind="stable")

    args.output.mkdir(parents=True, exist_ok=True)
    for subset, table in tables.items():
        path = args.output / f"Fig3c_{subset}.tsv"
        table.to_csv(path, sep="\t", index=False)
        print(f"{path} ({len(table)} rows)")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fig3-root", type=Path, required=True)
    parser.add_argument("--prs-dir", type=Path, required=True, help="Directory of archived H1 weights and PRS")
    parser.add_argument("--metadata", type=Path, required=True, help="Fig. 2 master workbook")
    parser.add_argument("--output", type=Path, required=True)
    main(parser.parse_args())
