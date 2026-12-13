"""Plot total bond correlations from the NT/NTP comparison directory."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter
import numpy as np

from plot_utils import save_plot_with_data

SYSTEMS = {"1p5Na2O": r"1.5 Na$_2$O", "NTP_1_1": "NTP 1:1", "NTP_3_1": "NTP 3:1"}
SHORT_NAMES = {"1p5Na2O": "NT", "NTP_3_1": "NTP-3:1", "NTP_1_1": "NTP-1:1"}
BONDS = {"Ta-Cl": "Ta–Cl", "Ta-O": "Ta–O", "P-O": "P–O"}
BOND_COLORS = {"Ta-Cl": "#BE4D15", "Ta-O": "#1566A8", "P-O": "#00836B"}
SYSTEM_COLORS = {"1p5Na2O": "#7045AC", "NTP_1_1": "#CB4C52", "NTP_3_1": "#087F89"}
TEMPS = (300, 600)
SIDE_CM, DPI, FONT, WIDTH = 4.5, 600, 6, 0.5
SIDE = SIDE_CM / 2.54
PAD = 3 / 72
LEGEND = dict(frameon=False, handlelength=1.4, handletextpad=0.4, labelspacing=0.3,
              borderaxespad=0.3, columnspacing=1.6)


def set_style():
    font_manager.findfont("Arial", fallback_to_default=False)
    plt.rcParams.update({
        "font.family": "Arial", "font.size": FONT, "figure.dpi": DPI,
        "mathtext.fontset": "custom", "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold",
        "mathtext.default": "regular", "axes.labelsize": FONT,
        "axes.titlesize": FONT, "axes.linewidth": WIDTH, "axes.titlepad": 4,
        "legend.fontsize": FONT, "lines.markersize": 3, "lines.linewidth": WIDTH,
        "path.simplify": False,
    })
    for tick in ("xtick", "ytick"):
        plt.rcParams.update({f"{tick}.labelsize": FONT, f"{tick}.major.width": WIDTH,
                             f"{tick}.minor.width": WIDTH})


def read_curves(root):
    hashes = {}
    for line in (root / "trajectory.sha256").read_text().splitlines():
        sha, trajectory = line.split("  ", 1)
        hashes[trajectory] = sha
    curves = {}
    for system in SYSTEMS:
        for temp in TEMPS:
            for bond in BONDS:
                if system == "1p5Na2O" and bond == "P-O":
                    continue
                folder = root / "data" / system / f"{temp}K" / bond
                with (folder / "mapping.csv").open(newline="") as handle:
                    mapping = [list(map(int, row)) for row in csv.reader(handle)]
                with (folder / "Ct.csv").open(newline="") as handle:
                    rows = list(csv.DictReader(handle))
                trajectory = f"{system}/XDATCAR_{temp}K"
                curve = dict(system=system, temperature_K=temp, bond=bond, mapping=mapping,
                             n_centers=len(mapping), trajectory=trajectory, sha256=hashes[trajectory])
                for column in rows[0]:
                    convert = float if column in ("time_ps", "time_fs", "C(t)") else int
                    curve[column] = [convert(row[column]) for row in rows]
                curves[system, temp, bond] = curve
    return curves


def finish(fig, panels, path):
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    # 按真实文本边界收紧整张画布，保持每个绘图区的物理尺寸。
    bbox = fig.get_tightbbox(renderer).padded(PAD)
    for ax in fig.axes:
        size = ax.get_window_extent(renderer).size / DPI * 2.54
        np.testing.assert_allclose(size, [SIDE_CM, SIDE_CM], atol=1e-8)
    metadata = {
        "plot_type": "First-order framework-bond orientation autocorrelation",
        "frame_interval_fs": 200, "time_step_fs": 2, "step_skip": 100, "n_frames": 10001,
        "origin_stride_frames": 100, "first_origin_frame": 0, "lag_stop_ps_exclusive": 20,
        "selection": "CrystalNN on first and last frames, all initial target ligands retained per center",
        "mapping": "zero-based atom indices [center, ligand1, ...]",
        "weighting": "equal bonds, equal valid origins",
        "font": "Arial", "font_pt": FONT, "line_width_pt": WIDTH, "dpi": DPI,
        "layer_cm": [SIDE_CM, SIDE_CM], "panel_order": "row-major",
    }
    save_plot_with_data(fig, data={"panels": panels}, filename=path, dpi=DPI,
                        metadata=metadata, include_curves=True, bbox_inches=bbox)
    print(path.name, len(panels), "panels", sum(len(p["curves"]) for p in panels), "curves")
    plt.close(fig)


def panel(ax, title, series, ticks):
    for label, color, curve in series:
        ax.plot(curve["time_ps"], curve["C(t)"], color=color, label=label)
    ax.set(xlim=(0, 20), xticks=[0, 5, 10, 15, 20], xlabel="Lag time (ps)", ylabel="C(t)")
    ax.set_title(title)
    step = ticks[1] - ticks[0]
    ax.set_yticks(ticks)
    ax.set_ylim(ticks[0], 1 + 0.10 * step)
    for _, _, curve in series:
        if min(curve["C(t)"]) < ticks[0]:
            raise ValueError(f"Expand y-axis range for {title}")
    digits = 3 if step < 0.009 else 2 if step < 0.099 else 1
    ax.yaxis.set_major_formatter(FormatStrFormatter(f"%.{digits}f"))
    ax.tick_params(axis="both", length=2, pad=2, width=WIDTH)
    return {"title": title, "curves": [curve for _, _, curve in series]}


def compare(root, curves, by_bond=False):
    groups, labels, colors = (BONDS, SYSTEMS, SYSTEM_COLORS) if by_bond else (SYSTEMS, BONDS, BOND_COLORS)
    dx, dy = SIDE + 0.59, SIDE + 0.61
    width, height = 2 * dx + SIDE + 0.85, dy + SIDE + 0.85
    fig = plt.figure(figsize=(width, height))
    panels = []
    for row, temp in enumerate(TEMPS):
        for col, group in enumerate(groups):
            ax = fig.add_axes([(0.6 + col * dx) / width, (0.40 + (1-row) * dy) / height,
                               SIDE / width, SIDE / height])
            series = []
            for key, label in labels.items():
                index = (key, temp, group) if by_bond else (group, temp, key)
                if index in curves:
                    series.append((label, colors[key], curves[index]))
            ticks = np.linspace(0.85, 1, 6) if temp == 300 else np.linspace(0.4, 1, 7)
            if by_bond and group == "Ta-O":
                ticks = np.linspace(0.975, 1, 6) if temp == 300 else np.linspace(0.9, 1, 6)
            if by_bond and group == "P-O":
                ticks = np.linspace(0.96, 1, 5) if temp == 300 else np.linspace(0.75, 1, 6)
            panels.append(panel(ax, f"{groups[group]}  ·  {temp} K", series, ticks))
    handles = [Line2D([], [], color=colors[k], label=v) for k, v in labels.items()]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.53, 0.991),
               ncol=len(handles), **LEGEND)
    finish(fig, panels, root / ("Ct_by_bond.png" if by_bond else "Ct_by_system.png"))


def square_figure():
    edge = SIDE + 1
    fig = plt.figure(figsize=(edge, edge))
    ax = fig.add_axes([0.5 / edge, 0.5 / edge, SIDE / edge, SIDE / edge])
    return fig, ax


def single(root, curves, system, temp):
    fig, ax = square_figure()
    series = [(label, BOND_COLORS[bond], curves[system, temp, bond])
              for bond, label in BONDS.items() if (system, temp, bond) in curves]
    ticks = np.linspace(0.85, 1, 6) if temp == 300 else np.linspace(0.4, 1, 7)
    if system == "1p5Na2O":
        ticks = np.linspace(0.98, 1, 6) if temp == 300 else np.linspace(0.9, 1, 6)
    info = panel(ax, f"{SYSTEMS[system]}  ·  {temp} K", series, ticks)
    ax.legend(loc="lower left", **LEGEND)
    finish(fig, [info], root / "individual" / f"Ct_{system}_{temp}K.png")


def compare_chloride(root, curves, temp):
    fig, ax = square_figure()
    series = [(label, SYSTEM_COLORS[system], curves[system, temp, "Ta-Cl"])
              for system, label in SHORT_NAMES.items()]
    ticks = np.linspace(0.86, 1, 8) if temp == 300 else np.linspace(0.4, 1, 7)
    info = panel(ax, f"Ta–Cl  ·  {temp} K", series, ticks)
    ax.set_ylim(ticks[0], 1)
    ax.lines[2].set_dashes([4, 2.5])
    ax.legend(loc="lower left", **LEGEND)
    finish(fig, [info], root / f"Ct_TaCl_{temp}K.png")


def compare_oxides(root, curves):
    width, height = 2 * SIDE + 1.38, SIDE + 0.84
    fig = plt.figure(figsize=(width, height))
    panels = []
    columns = {"time_ps": curves["1p5Na2O", 300, "Ta-O"]["time_ps"]}
    handles = []
    for col, temp in enumerate(TEMPS):
        left = 0.55 + col * (SIDE + 0.57)
        ax = fig.add_axes([left / width, 0.4 / height, SIDE / width, SIDE / height])
        series = []
        for system, name in SHORT_NAMES.items():
            bond = "Ta-O" if system == "1p5Na2O" else "P-O"
            curve = curves[system, temp, bond]
            if columns["time_ps"] != curve["time_ps"]:
                raise ValueError("Inconsistent time grid between oxide curves.")
            series.append((f"{name}  {BONDS[bond]}", SYSTEM_COLORS[system], curve))
            columns[f"{temp}K_{name}_{bond}"] = curve["C(t)"]
        ticks = np.linspace(0.965, 1, 8) if temp == 300 else np.linspace(0.75, 1, 6)
        panels.append(panel(ax, f"{temp} K", series, ticks))
        if col == 0:
            handles = list(ax.lines)
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.522, 1), ncol=3, **LEGEND)
    finish(fig, panels, root / "Ct_NT_NTP.png")
    with (root / "Ct_NT_NTP.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(columns)
        writer.writerows(zip(*columns.values(), strict=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", type=Path, default=Path("NTP_Ct_20ps"))
    root = parser.parse_args().directory
    set_style()
    curves = read_curves(root)
    compare(root, curves)
    compare(root, curves, by_bond=True)
    compare_oxides(root, curves)
    for temp in TEMPS:
        compare_chloride(root, curves, temp)
    for system in SYSTEMS:
        for temperature in TEMPS:
            single(root, curves, system, temperature)
