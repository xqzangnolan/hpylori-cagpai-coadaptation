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
    for ext in ['pdf', 'png', 'svg']:
        fig.savefig(stem.with_suffix('.'+ext), dpi=dpi)
    plt.close(fig)


def portrait_normalized(coords, order, colors, out_dir, dpi):
    eligible = [g for g in order if len(coords[coords.group == g])]
    fig = plt.figure(figsize=(210/25.4, 297/25.4))
    audits = []
    for p, group in enumerate(eligible):
        row, col = divmod(p, 3)
        ax = fig.add_axes([[24, 86, 148][col]/210, (233.5-row*42)/297, 35.5/210, 35.5/297])
        configure_axis(ax, normalized=True, small=True)
        ax.text(.5, .985, group, transform=ax.transAxes, ha='center', va='top', fontsize=7.2)
        if group == 'EAsia_Okinawa':
            ax.text(.5, .865, 'Deep-clone-dominated', transform=ax.transAxes,
                    ha='center', va='top', fontsize=5.5, color='#555555', zorder=10)
        count = draw_curves(ax, coords[coords.group == group], colors.get(group, '#333333'), 100,
                            annotate=group == 'hpAfrica2')
        audits.append(dict(group=group, row=row+1, column=col+1, eligible_series=count))
    fig.text(8/210, 289/297, 'SfigX4.', ha='left', va='top', fontsize=12, fontweight='bold')
    fig.text(.5, 279/297, 'Normalized nucleotide divergence: region-excluded controls',
             ha='center', va='center', fontsize=10)
    fig.text(5/210, 146/297, 'Mean pairwise base mismatch (%)', rotation=90,
             ha='center', va='center', fontsize=9)
    fig.text(.5, 15.5/297, 'Genome SNP distance', ha='center', fontsize=9)
    fig.legend(handles=class_handles(), loc='center', bbox_to_anchor=(.5, 9/297),
               ncol=3, frameon=False, fontsize=6.7, handlelength=3, columnspacing=2.4)
    fig.text(.5, 3.3/297, 'TOP1: population colour | Controls: black mean, grey 2.5-97.5% range across 100 sets',
             ha='center', va='center', fontsize=6)
    save_single(fig, out_dir/'SfigX4', dpi)
    return dict(pages=1, page_mm=[210, 297], grid=[6, 3], panels=audits)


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
    return dict(pdf=str(out_stem.name)+'.pdf', populations=eligible[:4])


def plot_remaining_populations_two_pages(pop_list, total_df, norm_df, colors, out_stem, dpi):
    """
    Generate a concise 2-page document for ALL remaining populations:
      - Page 1: ALL remaining populations for Row a (Total allele distance, no controls).
      - Page 2: ALL remaining populations for Row b (Normalized base mismatch + 100 controls).
    """
    eligible = [g for g in pop_list if (total_df.group == g).any() and (norm_df.group == g).any()]
    if not eligible:
        print("Warning: No remaining populations available.")
        return {}

    n = len(eligible)
    n_cols = 4 if n <= 12 else 5
    n_rows = math.ceil(n / n_cols)

    # 布局网格计算 (mm 转换至比例)
    page_w_mm, page_h_mm = 297.0, 210.0
    margin_l_mm, margin_b_mm = 22.0, 26.0
    panel_w_mm = min(50.0, (page_w_mm - margin_l_mm - 12.0) / n_cols - 6.0)
    panel_h_mm = panel_w_mm * 0.95
    spacing_x_mm = (page_w_mm - margin_l_mm - 12.0 - n_cols * panel_w_mm) / max(1, n_cols - 1)
    spacing_y_mm = (page_h_mm - margin_b_mm - 34.0 - n_rows * panel_h_mm) / max(1, n_rows - 1)

    out_stem.parent.mkdir(parents=True, exist_ok=True)
    pdf_path = out_stem.with_suffix('.pdf')

    with PdfPages(pdf_path) as pdf:
        # ==========================================================
        # PAGE 1: Row a (Total allele distance, gaps retained, no controls)
        # ==========================================================
        fig1 = plt.figure(figsize=(page_w_mm / 25.4, page_h_mm / 25.4))
        for idx, group in enumerate(eligible):
            r = idx // n_cols
            c = idx % n_cols
            x_mm = margin_l_mm + c * (panel_w_mm + spacing_x_mm)
            y_mm = page_h_mm - 34.0 - (r + 1) * panel_h_mm - r * spacing_y_mm

            ax = fig1.add_axes([x_mm / page_w_mm, y_mm / page_h_mm, panel_w_mm / page_w_mm, panel_h_mm / page_h_mm])
            configure_axis(ax, normalized=False, small=True)
            ax.set_title(group, fontsize=9.5, pad=3)
            ax.set_xlabel('Genome SNP distance', fontsize=8, labelpad=2)
            if c == 0:
                ax.set_ylabel('30 TOP1 allele distance\n(gaps retained)', fontsize=8, labelpad=3)

            color = colors.get(group, '#333333')
            draw_top1_only(ax, total_df[total_df.group == group], color)

        fig1.text(.5, 202/210, 'Dynamic divergence at the 30 TOP1 loci: Remaining Populations (Page 1/2)',
                  ha='center', va='center', fontsize=14, fontweight='bold')
        fig1.text(8/297, 194/210, 'a', fontsize=15, fontweight='bold', va='center')
        fig1.text(22/297, 194/210, 'Total allele-state distance, including gaps (No controls)', fontsize=11, va='center')

        fig1.legend(handles=class_handles(), loc='center', bbox_to_anchor=(.5, 14/210),
                    ncol=3, frameon=False, fontsize=9.5, handlelength=2.8, columnspacing=2.0)
        fig1.text(.5, 5/210, '5,000-SNP windows; >=10 pairs/class/window; curves fitted by robust LOWESS + PCHIP.',
                  ha='center', va='center', fontsize=7.2)

        check_page(fig1)
        pdf.savefig(fig1)
        fig1.savefig(out_stem.parent / f'{out_stem.name}_page1_total.png', dpi=dpi)
        fig1.savefig(out_stem.parent / f'{out_stem.name}_page1_total.svg')
        plt.close(fig1)

        # ==========================================================
        # PAGE 2: Row b (Normalized base mismatch % + 100 controls)
        # ==========================================================
        fig2 = plt.figure(figsize=(page_w_mm / 25.4, page_h_mm / 25.4))
        for idx, group in enumerate(eligible):
            r = idx // n_cols
            c = idx % n_cols
            x_mm = margin_l_mm + c * (panel_w_mm + spacing_x_mm)
            y_mm = page_h_mm - 34.0 - (r + 1) * panel_h_mm - r * spacing_y_mm

            ax = fig2.add_axes([x_mm / page_w_mm, y_mm / page_h_mm, panel_w_mm / page_w_mm, panel_h_mm / page_h_mm])
            configure_axis(ax, normalized=True, small=True)
            ax.set_title(group, fontsize=9.5, pad=3)
            ax.set_xlabel('Genome SNP distance', fontsize=8, labelpad=2)
            if c == 0:
                ax.set_ylabel('Mean base mismatch (%)\n(jointly callable sites)', fontsize=8, labelpad=3)

            color = colors.get(group, '#333333')
            draw_curves(ax, norm_df[norm_df.group == group], color, scale=100)

        fig2.text(.5, 202/210, 'Dynamic divergence at the 30 TOP1 loci: Remaining Populations (Page 2/2)',
                  ha='center', va='center', fontsize=14, fontweight='bold')
        fig2.text(8/297, 194/210, 'b', fontsize=15, fontweight='bold', va='center')
        fig2.text(22/297, 194/210, 'Normalized nucleotide differences and 100 region-excluded controls', fontsize=11, va='center')

        fig2.legend(handles=class_handles(), loc='center', bbox_to_anchor=(.5, 17/210),
                    ncol=3, frameon=False, fontsize=9.5, handlelength=2.8, columnspacing=2.0)
        fig2.legend(handles=[Line2D([], [], color='#c441aa', lw=1.8, label='TOP1: population colour'),
                             Line2D([], [], color='black', lw=1.5, label='Control: mean of 100 sets'),
                             Patch(facecolor='#cccccc', edgecolor='none', label='Control: 2.5-97.5% range')],
                    loc='center', bbox_to_anchor=(.5, 9.5/210), ncol=3, frameon=False,
                    fontsize=8.5, handlelength=2.4, columnspacing=1.8)
        fig2.text(.5, 3.5/210, 'Grey bands: pointwise 2.5-97.5% empirical control sampling range across 100 sets.',
                  ha='center', va='center', fontsize=7.2)

        check_page(fig2)
        pdf.savefig(fig2)
        fig2.savefig(out_stem.parent / f'{out_stem.name}_page2_normalized.png', dpi=dpi)
        fig2.savefig(out_stem.parent / f'{out_stem.name}_page2_normalized.svg')
        plt.close(fig2)

    return dict(pdf=str(pdf_path.name), pages=2, populations=eligible)


def find_file(candidates):
    for p in candidates:
        if p and Path(p).is_file():
            return Path(p).resolve()
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--task', default='all')
    parser.add_argument('--dpi', type=int, default=300)
    parser.add_argument('--input_dir', type=str, default=None)
    parser.add_argument('--out_dir', type=str, default=None)
    args = parser.parse_args()

    setup_style()

    here = Path(__file__).resolve().parent
    out_dir = Path(args.out_dir).resolve() if args.out_dir else here / '1.out'
    out_dir.mkdir(parents=True, exist_ok=True)

    task1017_root = here.parent
    custom_input = Path(args.input_dir).resolve() if args.input_dir else here.parent / '7.Final_figures'

    arrays_path = find_file([
        task1017_root / '2.distance_statistics/Distance_component_arrays.npz',
        custom_input.parent / '2.distance_statistics/Distance_component_arrays.npz',
        here / 'Distance_component_arrays.npz'
    ])
    if not arrays_path:
        raise SystemExit('Error: Missing Distance_component_arrays.npz')

    palette_path = find_file([
        here / 'data/Population_palette.csv',
        custom_input / 'data/Population_palette.csv',
        custom_input / 'Population_palette.csv',
        task1017_root / 'data/Population_palette.csv'
    ])
    if not palette_path:
        raise SystemExit('Error: Missing Population_palette.csv')

    print(f'==> Loading: {arrays_path.name}')
    a = np.load(arrays_path, allow_pickle=False)
    order = list(map(str, a['groups']))
    palette = pd.read_csv(palette_path)
    colors = palette.set_index('group').color.to_dict()

    print('==> Processing and smoothing all distance component arrays...')
    coords, raw = coordinates(a)
    normalized = coords[coords.metric == 'normalized_fraction'].copy()
    total_allele = coords[coords.metric == 'total'].copy()

    qc = {}

    # 1. 主图 4 个核心群体 (Fig_NEW3)
    print('==> Generating Fig_NEW3 (4 Main Groups)...')
    qc['Fig_NEW3_4POPs'] = plot_double_row_grid(
        MAIN_GROUPS, total_allele, normalized, colors,
        out_dir / 'Fig_NEW3_4POPs_landscape',
        'Dynamic, population-specific divergence at the 30 TOP1 loci (4 Main Groups)',
        args.dpi
    )

    # 2. 核心输出：剩余群体的 2 页专属图 (Page 1 = Row a 全部, Page 2 = Row b 全部)
    other_groups = [g for g in order if g not in MAIN_GROUPS]
    print(f'==> Generating Fig_NEW3_Other_Populations_2Pages ({len(other_groups)} other groups)...')
    qc['Fig_NEW3_Other_Populations_2Pages'] = plot_remaining_populations_two_pages(
        other_groups, total_allele, normalized, colors,
        out_dir / 'Fig_NEW3_Other_Populations_2Pages',
        args.dpi
    )

    # 3. SfigX4 (18 群体矩阵图)
    print('==> Generating SfigX4...')
    qc['SfigX4'] = portrait_normalized(normalized, order, colors, out_dir, args.dpi)
    write_json(qc['SfigX4'], out_dir / 'SfigX4_QC.json')

    write_json({'status': 'PASS', 'plots': qc}, out_dir / 'Execution_QC.json')
    print(f'\n===> 全部绘制完成！结果已存入:\n    {out_dir}')


if __name__ == '__main__':
    main()