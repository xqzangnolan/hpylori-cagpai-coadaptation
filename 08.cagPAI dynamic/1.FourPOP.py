#!/usr/bin/env python3
"""Plot Fig. NEW3 and SfigX4 for all populations directly from local arrays.

Features a dedicated 2-page report for remaining populations:
  - Page 1: All remaining populations (Row a: Total allele distance, no controls).
  - Page 2: All remaining populations (Row b: Normalized base mismatch with 100 controls).
"""
from pathlib import Path
import argparse
import hashlib
import json
import math
import os
import sys
import warnings

# 兼容 Linux 与 macOS
os.environ.setdefault('MPLCONFIGDIR', '/tmp/mpl_plotter_config')
warnings.filterwarnings('ignore', message='Pandas requires version')

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter
from scipy.interpolate import PchipInterpolator
from statsmodels.nonparametric.smoothers_lowess import lowess

CLASSES = ['cagF+ vs cagF+', 'cagF- vs cagF+', 'cagF- vs cagF-']
MAIN_GROUPS = ['hspSWEurope', 'hspNEurope', 'hspEurasia', 'hspEAsia']
STYLE = [(1.8, '-'), (.8, '-'), (1.15, (0, (3.3, 2.3)))]
LABELS = [r'$\mathit{cagF}$+ vs $\mathit{cagF}$+',
          r'$\mathit{cagF}$- vs $\mathit{cagF}$+',
          r'$\mathit{cagF}$- vs $\mathit{cagF}$-']
GRID = np.linspace(0, 65000, 261)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def write_csv(frame, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, index=False, float_format='%.17g')


def write_json(value, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2) + '\n')


def setup_style():
    plt.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
        'font.size': 8.5, 'mathtext.fontset': 'dejavusans',
        'pdf.fonttype': 42, 'svg.fonttype': 'none',
        'axes.linewidth': .55, 'axes.edgecolor': '#777777',
        'savefig.facecolor': 'white', 'figure.facecolor': 'white'
    })


def smooth(x, y, grid, lower, upper):
    x, y = np.asarray(x, float), np.asarray(y, float)
    assert len(x) == len(y) and len(x) >= 2
    assert np.isfinite(x).all() and np.isfinite(y).all()
    assert np.all(np.diff(x) > 0)
    z = lowess(y, x, frac=max(.6, min(1., 4/len(x))), it=2,
               is_sorted=True, return_sorted=False) if len(x) >= 3 else y.copy()
    return PchipInterpolator(x, np.clip(z, lower, upper), extrapolate=False)(grid)


def fitted_envelope(x, values, lower, upper):
    fitted = np.stack([smooth(x, values[:, i], GRID, lower, upper)
                       for i in range(values.shape[1])])
    ok = np.isfinite(fitted).all(axis=0)
    curves = fitted[:, ok]
    lo, hi = np.quantile(curves[1:], [.025, .975], axis=0)
    return GRID[ok], curves, curves[1:].mean(axis=0), lo, hi


def coordinates(a):
    groups = list(map(str, a['groups']))
    assert list(map(str, a['classes'])) == CLASSES
    pairs, mx = a['pairs'], a['mean_x']
    assert pairs.shape == (len(groups), 3, 13)
    assert a['means'].shape == pairs.shape + (101,)
    metrics = {'total': a['mean_total'], 'base_count': a['mean_base'],
               'normalized_fraction': a['means']}
    rows, raw_rows = [], []
    for metric, values in metrics.items():
        for gi, group in enumerate(groups):
            for ci, cl in enumerate(CLASSES):
                keep = a['jointeligible'][gi, ci].astype(bool) if metric == 'normalized_fraction' else pairs[gi, ci] >= 10
                for bi in range(13):
                    ctrl = values[gi, ci, bi, 1:]
                    q = np.quantile(ctrl, [.025, .975]) if np.isfinite(ctrl).all() else [np.nan, np.nan]
                    raw_rows.append(dict(group=group, pair_class=cl, metric=metric,
                        bin_index=bi, SNP_window_lower=5000*bi,
                        SNP_window_upper_exclusive=5000*(bi+1),
                        pairs=int(pairs[gi, ci, bi]), retained=bool(keep[bi]),
                        mean_genome_SNP_distance=mx[gi, ci, bi],
                        TOP1=values[gi, ci, bi, 0],
                        corrected_single_control=values[gi, ci, bi, 1],
                        control_mean=ctrl.mean(), control_p025=q[0], control_p975=q[1]))
                if keep.sum() < 2:
                    continue
                vals = values[gi, ci, keep, :]
                limit = 1 if metric == 'normalized_fraction' else 30
                xx, fitted, avg, lo, hi = fitted_envelope(mx[gi, ci, keep], vals, 0, limit)
                for j, x in enumerate(xx):
                    rows.append(dict(group=group, pair_class=cl, metric=metric,
                        SNP_distance=x, TOP1=fitted[0, j],
                        corrected_single_control=fitted[1, j],
                        control_mean=avg[j], control_p025=lo[j], control_p975=hi[j]))
    return pd.DataFrame(rows), pd.DataFrame(raw_rows)


def configure_axis(ax, normalized=False, small=False):
    ax.set_xlim(0, 65000)
    ax.set_xticks([0, 30000, 60000] if small else [0, 20000, 40000, 60000])
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{int(v):,}'))
    ax.set_ylim(0, 100 if normalized else 25)
    ax.set_yticks(np.arange(0, 101, 20) if normalized else np.arange(0, 26, 5))
    ax.grid(color='#e1e1e1', linewidth=.3, zorder=0)
    ax.set_axisbelow(True)
    ax.set_box_aspect(1)
    ax.tick_params(labelsize=6.8 if small else 8.5, pad=1.8 if small else 2.1,
                   length=2 if small else 3, width=.55)


def draw_curves(ax, selected, color, scale=1, single=False, annotate=False):
    count = 0
    for ci, cl in enumerate(CLASSES):
        s = selected[selected.pair_class == cl].sort_values('SNP_distance')
        if s.empty:
            continue
        x = s.SNP_distance.to_numpy()
        lw, ls = STYLE[ci]
        if not single:
            ax.fill_between(x, scale*s.control_p025.to_numpy(), scale*s.control_p975.to_numpy(),
                            color='black', alpha=.10, linewidth=0, zorder=1)
        cv = 'corrected_single_control' if single else 'control_mean'
        ax.plot(x, scale*s[cv], color='black', lw=lw, ls=ls, zorder=3)
        ax.plot(x, scale*s.TOP1, color=color, lw=lw, ls=ls, zorder=5+ci)
        if annotate:
            ax.annotate('control', (x[-1], scale*s[cv].iloc[-1]),
                        xytext=(2, 3), textcoords='offset points', fontsize=6.4)
        count += 1
    return count


def draw_top1_only(ax, selected, color):
    count = 0
    for ci, cl in enumerate(CLASSES):
        s = selected[selected.pair_class == cl].sort_values('SNP_distance')
        if s.empty:
            continue
        lw, ls = STYLE[ci]
        ax.plot(s.SNP_distance, s.TOP1, color=color, lw=lw, ls=ls,
                solid_capstyle='round', zorder=5+ci)
        count += 1
    return count


def class_handles():
    return [Line2D([], [], color='#222222', lw=lw, ls=ls, label=label)
            for (lw, ls), label in zip(STYLE, LABELS)]


def check_page(fig):
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    box = fig.bbox
    clipped = []
    for t in fig.findobj(match=matplotlib.text.Text):
        if not t.get_visible() or not t.get_text():
            continue
        b = t.get_window_extent(renderer)
        if b.x0 < box.x0-1 or b.y0 < box.y0-1 or b.x1 > box.x1+1 or b.y1 > box.y1+1:
            clipped.append(t.get_text())
    assert not clipped, f'Clipped text: {clipped}'


def save_single(fig, stem, dpi):
    stem.parent.mkdir(parents=True, exist_ok=True)
    check_page(fig)
    for ext in ['png']:
        fig.savefig(stem.with_suffix('.'+ext), dpi=dpi)
    plt.close(fig)


def plot_double_row_grid(pop_list, total_df, norm_df, colors, out_stem, title_prefix, dpi):
    """Original standard 4-population main figure."""
    eligible = [g for g in pop_list if (total_df.group == g).any() and (norm_df.group == g).any()]
    fig = plt.figure(figsize=(297/25.4, 210/25.4))
    for col, group in enumerate(eligible[:4]):
        color = colors.get(group, '#333333')
        # Row 0
        ax_top = fig.add_axes([[28, 96, 164, 232][col]/297, 123/210, 53/297, 53/210])
        configure_axis(ax_top, normalized=False)
        ax_top.tick_params(labelsize=10, pad=2, length=3)
        ax_top.set_xlabel('Genome SNP distance', fontsize=12, labelpad=4)
        if col == 0:
            ax_top.set_ylabel('30 TOP1 allele distance\n(gaps retained)', fontsize=12, labelpad=6)
        ax_top.set_title(group, fontsize=13, pad=5)
        draw_top1_only(ax_top, total_df[total_df.group == group], color)

        # Row 1
        ax_bot = fig.add_axes([[28, 96, 164, 232][col]/297, 44/210, 53/297, 53/210])
        configure_axis(ax_bot, normalized=True)
        ax_bot.tick_params(labelsize=10, pad=2, length=3)
        ax_bot.set_xlabel('Genome SNP distance', fontsize=12, labelpad=4)
        if col == 0:
            ax_bot.set_ylabel('Mean base mismatch (%)\n(jointly callable sites)', fontsize=12, labelpad=6)
        draw_curves(ax_bot, norm_df[norm_df.group == group], color, 100)

    fig.text(.5, 201/210, title_prefix, ha='center', va='center', fontsize=15)
    for letter, text, y in [('a', 'Total allele-state distance, including gaps', 190),
                            ('b', 'Normalized nucleotide differences and region-excluded controls', 106.5)]:
        fig.text(8/297, y/210, letter, fontsize=16, fontweight='bold', va='center')
        fig.text(28/297, y/210, text, fontsize=12, va='center')
    fig.legend(handles=class_handles(), loc='center', bbox_to_anchor=(.5, 23/210),
               ncol=3, frameon=False, fontsize=11, handlelength=3, columnspacing=2.2)
    fig.legend(handles=[Line2D([], [], color='#c441aa', lw=1.8, label='TOP1: population colour'),
                        Line2D([], [], color='black', lw=1.5, label='Control: mean of 100 sets'),
                        Patch(facecolor='#cccccc', edgecolor='none', label='Control: 2.5-97.5% range')],
               loc='center', bbox_to_anchor=(.5, 12/210), ncol=3, frameon=False,
               fontsize=9.5, handlelength=2.6, columnspacing=1.8)
    fig.text(.5, 4/210, '5,000-SNP windows; at least 10 pairs/class/window. Control ranges apply to row b.',
             ha='center', va='center', fontsize=7.3)

    save_single(fig, out_stem, dpi)
    return dict(png=out_stem.with_suffix('.png').name, populations=eligible[:4])



def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, default=here.parent / "inputs")
    parser.add_argument("--output", type=Path, default=here)
    parser.add_argument("--dpi", type=int, default=300)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    setup_style()
    with np.load(args.inputs / "Distance_component_arrays.npz", allow_pickle=False) as arrays:
        order = list(map(str, arrays["groups"]))
        coords = coordinates(arrays)
    palette = pd.read_csv(args.inputs / "Population_palette.csv")
    colors = palette.set_index("group").color.to_dict()
    coords, _ = coords
    selected = MAIN_GROUPS
    result = plot_double_row_grid(
        selected, coords[coords.metric == "total"], coords[coords.metric == "normalized_fraction"],
        colors, args.output / "Fig_NEW3_4POPs_landscape",
        "Dynamic, population-specific divergence at the 30 TOP1 loci (4 Main Groups)", args.dpi,
    )

    print(json.dumps(result, ensure_ascii=False))


if __name__ == "__main__":
    main()
