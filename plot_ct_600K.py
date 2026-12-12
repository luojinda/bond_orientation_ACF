"""从 run_600K.py 的输出目录重绘 600 K 三组键的取向自相关曲线。"""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import FormatStrFormatter
import numpy as np

from plot_utils import save_plot_with_data

LAYER_CM = 4.5
FONT_PT = 6
LINE_PT = 0.5
PADDING_PT = 3
DPI = 600
COLORS = {"Ta-Cl": "#BE4D15", "Ta-O": "#1566A8", "P-O": "#00836B"}


def setup_style():
    font_manager.findfont("Arial", fallback_to_default=False)
    plt.rcParams.update({
        "font.family": "Arial", "font.size": FONT_PT,
        "mathtext.fontset": "custom", "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold",
        "mathtext.default": "regular", "figure.dpi": DPI,
        "axes.labelsize": FONT_PT, "axes.titlesize": FONT_PT,
        "legend.fontsize": FONT_PT, "axes.linewidth": LINE_PT,
        "lines.linewidth": LINE_PT, "lines.markersize": 3,
        "path.simplify": False,
    })
    for tick in ("xtick", "ytick"):
        plt.rcParams.update({f"{tick}.labelsize": FONT_PT,
                             f"{tick}.major.width": LINE_PT, f"{tick}.minor.width": LINE_PT})


def fixed_layer():
    side = LAYER_CM / 2.54
    outer = side + 1
    fig = plt.figure(figsize=(outer, outer), constrained_layout=False)
    ax = fig.add_axes([0.5 / outer, 0.5 / outer, side / outer, side / outer])
    ax.tick_params(axis="both", length=2, pad=2, width=LINE_PT)
    return fig, ax


def fit_canvas(fig, ax):
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    layer = ax.get_window_extent(renderer)
    bounds = ax.get_tightbbox(renderer)
    pad = PADDING_PT / 72
    left = max(0, layer.x0 - bounds.x0) / DPI + pad
    bottom = max(0, layer.y0 - bounds.y0) / DPI + pad
    side = LAYER_CM / 2.54
    width = left + side + max(0, bounds.x1 - layer.x1) / DPI + pad
    height = bottom + side + max(0, bounds.y1 - layer.y1) / DPI + pad
    fig.set_size_inches(width, height)
    ax.set_position([left / width, bottom / height, side / width, side / height])
    fig.canvas.draw()
    size = ax.get_window_extent().size / DPI * 2.54
    np.testing.assert_allclose(size, [LAYER_CM, LAYER_CM], atol=1e-9)


def read_table(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        columns = {name: [] for name in reader.fieldnames}
        for row in reader:
            for name, value in row.items():
                numeric = int if name in ("lag_frames", "n_origins") else float
                columns[name].append(numeric(value))
    return {name: np.array(values) for name, values in columns.items()}


def plot(root, stride, short, name):
    columns = read_table(root / f"Ct_stride{stride}.csv")
    mapping = {}
    for bond in COLORS:
        with (root / f"mapping_{bond}.csv").open(newline="") as handle:
            mapping[bond] = [list(map(int, row)) for row in csv.reader(handle)]
    time = columns["time_ps"]
    if short and stride == 100:
        mask = (time > 0) & (time < 20)
    elif short:
        mask = time <= 20
    else:
        mask = np.ones(len(time), dtype=bool)
    x = time[mask] if short else time[mask] / 1000
    fig, ax = fixed_layer()
    for bond, color in COLORS.items():
        ax.plot(x, columns[bond][mask], label=bond.replace("-", "–"), color=color)
    ax.set_ylabel("C(t)")
    ax.set_xlabel("Lag time (ps)" if short else "Lag time (ns)")
    if short:
        ax.set(xlim=(0, 20), ylim=(0.5, 1.015), xticks=[0, 5, 10, 15, 20],
               yticks=np.arange(0.5, 1.01, 0.1))
        legend_pos = "lower left"
    else:
        low = min(columns[bond].min() for bond in COLORS)
        ax.set(xlim=(0, 2), ylim=(min(-0.015, low - 0.012), 1.03),
               xticks=[0, 0.5, 1, 1.5, 2], yticks=np.arange(0, 1.01, 0.2))
        legend_pos = "upper right"
    ax.yaxis.set_major_formatter(FormatStrFormatter("%.1f"))
    ax.legend(loc=legend_pos, frameon=False, handlelength=1.4, handletextpad=0.4,
              labelspacing=0.3, borderaxespad=0.3)
    fit_canvas(fig, ax)
    data = {"temperature_K": 600, **columns, "mapping": mapping,
            "plotted_lag_frames": columns["lag_frames"][mask]}
    if not short:
        data["time_ns"] = x
    metadata = {
        "plot_type": "Framework-bond orientation autocorrelation",
        "system": "NTP_3_1",
        "time_step_fs": 2, "step_skip": 100, "frame_interval_fs": 200,
        "origin_stride_frames": stride, "n_frames": len(time),
        "x_column": "time_ps" if short else "time_ns", "y_columns": list(COLORS),
        "selection": "CrystalNN, all initial ligands of each retained center present at last frame",
        "mapping_format": "0-based atom indices, rows [center, ligand1, ...]",
        "average": "Equal bond weights and equal valid time-origin weights, first-order dot product",
        "layer_cm": [LAYER_CM, LAYER_CM], "font": "Arial", "font_pt": FONT_PT,
        "linewidth_pt": LINE_PT, "dpi": DPI, "colors": COLORS,
    }
    checksum = root / "trajectory.sha256"
    if checksum.exists():
        metadata["sha256"], metadata["trajectory"] = checksum.read_text(encoding="utf-8").strip().split("  ", 1)
    # 全时域的 x/y 数组已完整保存于 data，避免重复写入超过 Pillow 单块文本上限。
    save_plot_with_data(fig, data=data, metadata=metadata, include_curves=short,
                        filename=root / name, dpi=DPI)
    print(name, len(x), "points/curve", ax.get_window_extent().size / DPI * 2.54, "cm")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", type=Path, default=Path("NTP_3_1_600K"))
    args = parser.parse_args()
    setup_style()
    plot(args.directory, 1, False, "Ct_600K_2ns.png")
    plot(args.directory, 1, True, "Ct_600K_20ps.png")
    plot(args.directory, 100, True, "Ct_600K_Wuzhen.png")
