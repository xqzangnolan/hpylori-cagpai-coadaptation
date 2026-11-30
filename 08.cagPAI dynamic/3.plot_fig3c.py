"""Combine the signed hpAfrica2 comparisons from Tasks 1–3."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

OUTGROUP = "H. acinonychis"
FOCAL = "hpAfrica2"


POPULATION_COLORS = {'hpAfrica2': '#000000',
 'hspAfrica1SAfrica': 'gold',
 'hspAfrica1WAfrica': 'orange',
 'hspCNEAfrica': 'yellowgreen',
 'hpNEAfrica': '#008041',
 'hspSWEurope': '#E6A5D6',
 'hspNEurope': '#D62FAE',
 'hspEurasia': '#ed78c4',
 'hpAsia2': '#FFD966',
 'hspUral': 'lightskyblue',
 'hspNorthAsia': '#ef977c',
 'hspIndigenousAmerica': '#7B4BA0',
 'hspEAsia': '#A62834',
 'hspSAsia': '#CF4744',
 'hpSahul': '#D5B7ED'}

def main(all_isolates, cagf_negative, cagf_positive, output):
    panels = [
        ("all", "All isolates", all_isolates),
        ("cagF_negative", r"$\mathbfit{cagF}^{\mathbf{-}}$ isolates", cagf_negative),
        ("cagF_positive", r"$\mathbfit{cagF}^{\mathbf{+}}$ isolates", cagf_positive),
    ]
    plt.rcParams.update({"pdf.fonttype": 42, "font.family": "DejaVu Sans", "font.size": 6.8, "svg.fonttype": "none", "mathtext.default": "regular"})
    fig, axes = plt.subplots(1, 3, figsize=(210 / 25.4, 297 / 25.4), sharex=True)
    fig.subplots_adjust(left=0.179, right=0.975, top=0.963, bottom=0.742, wspace=1.02)
    sources = []
    for ax, (letter, title, path) in zip(axes, panels):
        table = pd.read_csv(path, sep="\t").rename(columns={
            "observed_signed_difference": "observed_difference", "control_signed_p025": "control_p025",
            "control_signed_median": "control_median", "control_signed_p975": "control_p975",
        })
        assert table.partner.is_unique and {OUTGROUP, FOCAL, "Hardy"} <= set(table.partner)
        assert table.loc[table.partner.eq(FOCAL), "observed_difference"].item() == 0
        table["observed_difference"] = -table["observed_difference"]
        table["control_median"] = -table["control_median"]
        lower = -table["control_p975"]
        table["control_p975"] = -table["control_p025"]
        table["control_p025"] = lower
        sources.append(table.assign(panel=letter, source=str(path)))
        y = np.arange(len(table))
        ax.axvline(0, color="#98A3AA", linestyle="--", lw=0.8)
        ax.hlines(y, table.control_p025, table.control_p975, color="#8C969F", lw=0.75)
        ax.scatter(table.control_median, y, color="#8C969F", marker="|", s=10)
        for pos, row in enumerate(table.itertuples()):
            star = row.partner in (OUTGROUP, "Hardy")
            color = "#81D8D0" if row.partner == OUTGROUP else POPULATION_COLORS.get(row.partner, "#000000")
            ax.scatter(row.observed_difference, pos, color=color, marker="*" if star else "o",
                       s=39 if star else 16, edgecolors="#30383D", linewidths=0.35, zorder=4)
        display_names = {
            OUTGROUP: r"$\mathit{H.\ acinonychis}$",
            "Hardy": r"Hardy $\mathit{H.\ pylori}$",
            FOCAL: r"hpAfrica2 $\mathit{cagF}^{-}$",
        }
        labels = [display_names.get(row.partner, row.partner)
                  for row in table.itertuples()]
        ax.set(yticks=y, yticklabels=labels, ylim=(16.65, -0.65),
               xlim=(-22, 42), xticks=(-20, 0, 20, 40))
        ax.set_title(title, fontsize=6.8, fontweight="bold")
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(axis="y", length=0, labelsize=6.8)
        ax.tick_params(axis="x", labelsize=6.8, length=2, pad=2)
        ax.grid(axis="x", alpha=0.20)
        ax.set_axisbelow(True)

    fig.supxlabel("Difference in mean cagPAI coadaptation PRS (comparison group − hpAfrica2)", x=(0.179 + 0.975) / 2,
                  y=0.710, fontsize=6.8)
    fig.text(0.029, 0.963, "c", fontsize=10, fontweight="bold", va="bottom")
    control = Line2D([0], [0], color="#8C969F", marker="|", linewidth=0.75,
                     label="100 matched control sets (median and 2.5–97.5% range)")
    fig.legend(handles=[control], loc="center", bbox_to_anchor=(0.54, 0.695),
               frameon=False, fontsize=6.8)
    output.mkdir(parents=True, exist_ok=True)
    for suffix in ("pdf", "png", "svg"):
        fig.savefig(output / f"Fig3c_partner_minus_hpAfrica2.{suffix}", dpi=280)
    columns = ["panel", "partner", "n_partner", "observed_difference", "control_p025",
               "control_median", "control_p975", "source"]
    pd.concat(sources)[columns].to_csv(output / "Fig3c_plot_values.tsv", sep="\t", index=False)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    folder = Path(__file__).resolve().parent
    root = folder.parent
    parser.add_argument("--all-isolates", type=Path,
                        default=root / "1.task1/1.hardy_without_acinonychis/results/hpAfrica2_signed_differences.tsv")
    parser.add_argument("--cagf-negative", type=Path,
                        default=root / "2.task2/results/hpAfrica2_signed_differences.tsv")
    parser.add_argument("--cagf-positive", type=Path,
                        default=root / "2.task3/results/panel_B_values.tsv")
    parser.add_argument("--output", type=Path, default=folder)
    args = parser.parse_args()
    main(args.all_isolates, args.cagf_negative, args.cagf_positive, args.output)
