#!/usr/bin/env python3
"""Plot Fig. NEW3 for ALL populations on a Single A4 Portrait Page.

Publication-Grade Layout:
  - Central dashed divider strictly at 50% width with large padding on both sides.
  - Left and Right half-pages are completely separated with generous inter-block spacing.
  - Population labels: Vertical (90 deg), prominent, with dedicated margins to avoid any overlap.
  - Axes labels standardized:
      X-axis: "Genome SNP distance"
      Y-axis: "cagPAI-associated allele distance"
  - Column headers (two-line):
      Col 1 & 3: "Total allele distance\n(gaps retained)"
      Col 2 & 4: "Total allele distance\n(gaps excluded)"
  - Legends moved exclusively to the RIGHT side below the last panel.
  - Maximum vertical row-to-row spacing.
Outputs directly to ./5.out by default.
"""
from pathlib import Path
import argparse
import hashlib
import json
import math
import os
import sys
import warnings

os.environ.setdefault('MPLCONFIGDIR', '/tmp/mpl_plotter_config')
warnings.filterwarnings('ignore', message='Pandas requires version')

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter
from scipy.interpolate import PchipInterpolator
from statsmodels.nonparametric.smoothers_lowess import lowess

CLASSES = ['cagF+ vs cagF+', 'cagF- vs cagF+', 'cagF- vs cagF-']
MAIN_GROUPS = ['hspSWEurope', 'hspNEurope', 'hspEurasia', 'hspEAsia']
STYLE = [(1.3, '-'), (.65, '-'), (.9, (0, (3.0, 2.0)))]
LABELS = [r'$\mathit{cagF}$+ vs $\mathit{cagF}$+',
          r'$\mathit{cagF}$- vs $\mathit{cagF}$+',
          r'$\mathit{cagF}$- vs $\mathit{cagF}$ -']
GRID = np.linspace(0, 65000, 261)


def setup_style():
    plt.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
        'font.size': 6.8, 'mathtext.fontset': 'dejavusans',
        'pdf.fonttype': 42, 'svg.fonttype': 'none',
        'axes.linewidth': .45, 'axes.edgecolor': '#555555',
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
    pairs, mx = a['pairs'], a['mean_x']
    metrics = {'total': a['mean_total'], 'base_count': a['mean_base'],
               'normalized_fraction': a['means']}
    rows = []
    for metric, values in metrics.items():
        for gi, group in enumerate(groups):
            for ci, cl in enumerate(CLASSES):
                keep = a['jointeligible'][gi, ci].astype(bool) if metric == 'normalized_fraction' else pairs[gi, ci] >= 10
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
    return pd.DataFrame(rows)


def configure_axis(ax, normalized=False):
    ax.set_xlim(0, 65000)
    ax.set_xticks([0, 30000, 60000])
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{int(v/1000)}k'))
    ax.set_ylim(0, 100 if normalized else 25)
    ax.set_yticks(np.arange(0, 101, 25) if normalized else np.arange(0, 26, 5))
    ax.grid(color='#e5e5e5', linewidth=.3, zorder=0)
    ax.set_axisbelow(True)
    ax.set_box_aspect(1)
    ax.tick_params(labelsize=6.2, pad=1.5, length=2.0, width=.45)


def draw_curves(ax, selected, color, scale=1):
    for ci, cl in enumerate(CLASSES):
        s = selected[selected.pair_class == cl].sort_values('SNP_distance')
        if s.empty:
            continue
        x = s.SNP_distance.to_numpy()
        lw, ls = STYLE[ci]
        ax.fill_between(x, scale*s.control_p025.to_numpy(), scale*s.control_p975.to_numpy(),
                        color='black', alpha=.10, linewidth=0, zorder=1)
        ax.plot(x, scale*s.control_mean, color='black', lw=lw, ls=ls, zorder=3)
        ax.plot(x, scale*s.TOP1, color=color, lw=lw, ls=ls, zorder=5+ci)


def draw_top1_only(ax, selected, color):
    for ci, cl in enumerate(CLASSES):
        s = selected[selected.pair_class == cl].sort_values('SNP_distance')
        if s.empty:
            continue
        lw, ls = STYLE[ci]
        ax.plot(s.SNP_distance, s.TOP1, color=color, lw=lw, ls=ls,
                solid_capstyle='round', zorder=5+ci)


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


def plot_all_pops_vertical_flow(all_ordered_pops, total_df, norm_df, colors, out_stem, dpi):
    eligible = [g for g in all_ordered_pops if (total_df.group == g).any() and (norm_df.group == g).any()]
    if not eligible:
        raise SystemExit("Error: No eligible populations found.")

    n_pops = len(eligible)
    n_rows = math.ceil(n_pops / 2)

    page_w_mm, page_h_mm = 210.0, 297.0
    margin_t_mm, margin_b_mm = 16.0, 14.0
    avail_h = page_h_mm - margin_t_mm - margin_b_mm

    # 严格中轴平分
    divider_x_mm = page_w_mm / 2.0  # 105.0 mm
    half_w_mm = divider_x_mm

    # 尺寸控制：微调面板宽度以换取宽裕的间距和标签空间
    panel_size_mm = 22.0
    pair_gap_mm = 5.5      # 列1与列2、列3与列4之间的间距
    label_w_mm = 9.0       # POP名字竖排的专用安全边距（确保绝不重叠）
    axis_label_w_mm = 8.5  # Y轴标签与刻度文字的留白宽度

    # 每个半区内有效绘图单元宽度
    unit_w_mm = label_w_mm + axis_label_w_mm + panel_size_mm * 2 + pair_gap_mm
    
    # 左右两个半区各自内边距（让单元在 105mm 内居中，同时极大拉开中轴虚线距离）
    sub_margin = (half_w_mm - unit_w_mm) / 2.0

    # 坐标定义
    # 左半区
    x_pop_left_mm = sub_margin
    x_col0 = x_pop_left_mm + label_w_mm + axis_label_w_mm
    x_col1 = x_col0 + panel_size_mm + pair_gap_mm

    # 右半区（平移 half_w_mm）
    x_pop_right_mm = divider_x_mm + sub_margin
    x_col2 = x_pop_right_mm + label_w_mm + axis_label_w_mm
    x_col3 = x_col2 + panel_size_mm + pair_gap_mm

    # 行间距极大释放
    row_gap_mm = (avail_h - n_rows * panel_size_mm) / max(1, n_rows - 1)

    fig = plt.figure(figsize=(page_w_mm / 25.4, page_h_mm / 25.4))

    # 列标题（小括号第二行，居中对齐各自子图）
    y_col_title_mm = page_h_mm - margin_t_mm + 2.0
    title_y_norm = y_col_title_mm / page_h_mm

    t_gaps = "Total allele distance\n(gaps retained)"
    t_nogap = "Total allele distance\n(gaps excluded)"

    fig.text((x_col0 + panel_size_mm / 2.0) / page_w_mm, title_y_norm, t_gaps,
             ha='center', va='bottom', fontsize=6.8, fontweight='bold', color='#111111', linespacing=1.2)
    fig.text((x_col1 + panel_size_mm / 2.0) / page_w_mm, title_y_norm, t_nogap,
             ha='center', va='bottom', fontsize=6.8, fontweight='bold', color='#111111', linespacing=1.2)

    fig.text((x_col2 + panel_size_mm / 2.0) / page_w_mm, title_y_norm, t_gaps,
             ha='center', va='bottom', fontsize=6.8, fontweight='bold', color='#111111', linespacing=1.2)
    fig.text((x_col3 + panel_size_mm / 2.0) / page_w_mm, title_y_norm, t_nogap,
             ha='center', va='bottom', fontsize=6.8, fontweight='bold', color='#111111', linespacing=1.2)

    # 按列自上向下流向排布人群
    for idx, group in enumerate(eligible):
        if idx < n_rows:
            # 左半区
            row = idx
            x_a_mm = x_col0
            x_b_mm = x_col1
            text_x_mm = x_pop_left_mm + 1.5
        else:
            # 右半区
            row = idx - n_rows
            x_a_mm = x_col2
            x_b_mm = x_col3
            text_x_mm = x_pop_right_mm + 1.5

        color = colors.get(group, '#333333')
        y_pos_mm = page_h_mm - margin_t_mm - (row + 1) * panel_size_mm - row * row_gap_mm

        is_core = group in MAIN_GROUPS
        title_color = '#8b0000' if is_core else '#222222'
        pop_display_name = f"{group} *" if is_core else group

        # 1. POP 名字在每组最左侧竖写（独立区域，彻底不与 Y 轴标签重叠）
        center_y_norm = (y_pos_mm + panel_size_mm / 2.0) / page_h_mm
        fig.text(text_x_mm / page_w_mm, center_y_norm, pop_display_name,
                 ha='center', va='center', rotation=90,
                 fontsize=7.8, fontweight='bold', color=title_color)

        # 2. 图 a: Total allele distance (gaps retained)
        ax_a = fig.add_axes([x_a_mm / page_w_mm, y_pos_mm / page_h_mm, panel_size_mm / page_w_mm, panel_size_mm / page_h_mm])
        configure_axis(ax_a, normalized=False)
        draw_top1_only(ax_a, total_df[total_df.group == group], color)
        # Y 轴标签规范
        ax_a.set_ylabel('cagPAI-associated allele distance', fontsize=5.8, labelpad=2.2)
        # X 轴标签规范（底部行展示）
        if row == n_rows - 1 or idx == len(eligible) - 1:
            ax_a.set_xlabel('Genome SNP distance', fontsize=5.8, labelpad=2.0)

        # 3. 图 b: Total allele distance (gaps excluded)
        ax_b = fig.add_axes([x_b_mm / page_w_mm, y_pos_mm / page_h_mm, panel_size_mm / page_w_mm, panel_size_mm / page_h_mm])
        configure_axis(ax_b, normalized=True)
        draw_curves(ax_b, norm_df[norm_df.group == group], color, scale=100)
        # 右侧图不堆叠长 Y 轴标签以保持版面呼吸感，仅保留清晰刻度
        if row == n_rows - 1 or idx == len(eligible) - 1:
            ax_b.set_xlabel('Genome SNP distance', fontsize=5.8, labelpad=2.0)

    # 中轴垂直虚线（严格位于 0.5，两端安全延伸）
    top_y_line = (page_h_mm - margin_t_mm + 5.0) / page_h_mm
    bot_y_line = (page_h_mm - margin_t_mm - n_rows * panel_size_mm - (n_rows - 1) * row_gap_mm - 2.0) / page_h_mm
    line = plt.Line2D([0.5, 0.5], [bot_y_line, top_y_line],
                      transform=fig.transFigure,
                      color='#999999', linestyle='--', linewidth=0.75, zorder=0)
    fig.add_artist(line)

    # 图注移至虚线右侧（右半区下方）
    right_center_x = (divider_x_mm + half_w_mm / 2.0) / page_w_mm
    fig.legend(handles=class_handles(), loc='center', bbox_to_anchor=(right_center_x, 8.5 / page_h_mm),
               ncol=3, frameon=False, fontsize=6.8, handlelength=2.2, columnspacing=1.5)
    fig.legend(handles=[Line2D([], [], color='#c441aa', lw=1.3, label='TOP1: Pop color'),
                        Line2D([], [], color='black', lw=1.1, label='Control: Mean of 100 sets'),
                        Patch(facecolor='#cccccc', edgecolor='none', label='Control: 2.5–97.5% range')],
               loc='center', bbox_to_anchor=(right_center_x, 4.0 / page_h_mm), ncol=3, frameon=False,
               fontsize=6.2, handlelength=1.8, columnspacing=1.2)

    save_single(fig, out_stem, dpi)
    return dict(pdf=str(out_stem.name)+'.pdf', total_populations=len(eligible), layout="vertical_flow_4col_clean")


def find_file(candidates):
    for p in candidates:
        if p and Path(p).is_file():
            return Path(p).resolve()
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dpi', type=int, default=300)
    parser.add_argument('--input_dir', type=str, default=None)
    parser.add_argument('--out_dir', type=str, default=None)
    args = parser.parse_args()

    setup_style()

    here = Path(__file__).resolve().parent
    out_dir = Path(args.out_dir).resolve() if args.out_dir else here / '5.out'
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

    # 严格演化排序：Core 4 -> Other pops -> All Hardy pops -> Okinawa
    core_pops = [g for g in MAIN_GROUPS if g in order]
    okinawa_pops = [g for g in order if 'okinawa' in g.lower()]
    hardy_pops = [g for g in order if 'hardy' in g.lower()]
    other_pops = [g for g in order if g not in core_pops and g not in hardy_pops and g not in okinawa_pops]

    combined_order = core_pops + other_pops + hardy_pops + okinawa_pops

    print('==> Processing and smoothing coordinates...')
    coords = coordinates(a)
    normalized = coords[coords.metric == 'normalized_fraction'].copy()
    total_allele = coords[coords.metric == 'total'].copy()

    print(f'==> Generating updated publication layout (Legend on Right, No overlaps)...')
    qc = {}
    qc['Fig_NEW3_Vertical_Flow_4Col'] = plot_all_pops_vertical_flow(
        combined_order, total_allele, normalized, colors,
        out_dir / 'Fig_NEW3_Vertical_Flow_4Col',
        args.dpi
    )

    out_file = out_dir / 'Execution_QC.json'
    out_file.write_text(json.dumps({'status': 'PASS', 'plots': qc}, indent=2) + '\n')
    print(f'\n===> 重新绘制完成！结果保存在:\n    {out_dir / "Fig_NEW3_Vertical_Flow_4Col.pdf"}')


if __name__ == '__main__':
    main()