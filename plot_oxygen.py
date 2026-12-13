"""Plot initial bridging and terminal oxygen groups for the NTP/NT comparison."""
import argparse
import csv
from pathlib import Path

import numpy as np
from plot_comparison import (BONDS, DPI, LEGEND, PAD, SHORT_NAMES, SIDE, SYSTEM_COLORS,
                             TEMPS, set_style, square_figure)
from matplotlib import pyplot as plt
from matplotlib.ticker import FormatStrFormatter
from plot_utils import save_plot_with_data


STYLES = {"OB": ("Bridging", "#12669E"), "OT": ("Terminal", "#C34D15")}


def read_panel(root, system, temp, bond):
    folder = root / "data" / system / f"{temp}K" / bond
    with (folder / "Ct_oxygen.csv").open(newline="") as f:
        rows = list(csv.DictReader(f))
    columns = {}
    for name in rows[0]:
        convert = int if name.startswith("n_") or name == "lag_frames" else float
        columns[name] = [convert(r[name]) if r[name] else None for r in rows]
    with (folder / "oxygen_bonds.csv").open(newline="") as f:
        bonds = list(csv.DictReader(f))
    return dict(system=system, temperature_K=temp, bond=bond, columns=columns, bonds=bonds)


def draw_panel(ax, data, ticks):
    cols = data["columns"]
    system = SHORT_NAMES[data["system"]]
    bond = data["bond"].replace("-", "–")
    ax.set_title(f"{system}   {bond}   ·   {data['temperature_K']} K", pad=4)
    for key, (label, color) in STYLES.items():
        count = cols[f"n_{key}"][0]
        if count:
            ax.plot(cols["time_ps"], cols[f"C_{key}"], color=color, label=f"{label} ({count})")
        else:
            ax.text(0.05, 0.19, f"{label} (0)", transform=ax.transAxes, color="#555555")
    ax.set(xlim=(0, 20), xticks=[0, 5, 10, 15, 20], xlabel="Lag time (ps)", ylabel="C(t)")
    ax.set_yticks(ticks)
    ax.set_ylim(ticks[0], 1.0 + (ticks[1] - ticks[0]) * 0.1)
    ax.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    ax.tick_params(axis="both", length=2, pad=2, width=0.5)
    ax.legend(loc="lower left", **LEGEND)


def draw_grid(root, systems, ticks, filename):
    dx, dy = SIDE + 0.56, SIDE + 0.59
    width, height = dx * len(systems) + 0.2, dy * 2 + 0.1
    fig = plt.figure(figsize=(width, height), dpi=DPI)
    panels = []
    for row, temp in enumerate(TEMPS):
        for col, (system, bond) in enumerate(systems):
            data = read_panel(root, system, temp, bond)
            ax = fig.add_axes([(0.49 + col * dx) / width, (0.38 + (1-row) * dy) / height,
                               SIDE / width, SIDE / height])
            draw_panel(ax, data, ticks[row])
            panels.append(data)
    save_oxygen(fig, root, filename, {"panels": panels})
    return panels


def save_oxygen(fig, root, filename, data):
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for ax in fig.axes:
        np.testing.assert_allclose(ax.get_window_extent(renderer).size / DPI * 2.54, [4.5, 4.5])
    metadata = {
        "method": "O-centered CrystalNN on first frame without Li/Na. Types fixed over time.",
        "selection": "Original center-subset endpoint screen. Each retained bond weighted equally.",
        "OB": ">=2 framework cation neighbors", "OT": "1 framework cation neighbor",
        "OU": "0 framework cation neighbors", "legend_counts": "bonds",
        "n_frames": 10001, "time_step_fs": 2, "step_skip": 100, "origin_stride_frames": 100,
        "lag_ps": [0.2, 19.8], "font": "Arial", "font_pt": 6, "linewidth_pt": 0.5,
        "layer_cm": [4.5, 4.5], "dpi": DPI, "panel_order": "row-major",
        "trajectory_hashes": (root / "trajectory.sha256").read_text().splitlines(),
    }
    save_plot_with_data(fig, data=data, filename=root / filename,
                        include_curves=True, metadata=metadata, dpi=DPI,
                        bbox_inches=fig.get_tightbbox(renderer).padded(PAD))
    plt.close(fig)


def draw_terminal(root, panels, temp):
    fig, ax = square_figure()
    curves = []
    for panel in panels:
        if panel["temperature_K"] != temp:
            continue
        system, bond = panel["system"], panel["bond"]
        label = f"{SHORT_NAMES[system]}  {BONDS[bond]}"
        cols = panel["columns"]
        pairs = [b for b in panel["bonds"] if b["type"] == "OT"]
        if pairs:
            ax.plot(cols["time_ps"], cols["C_OT"], color=SYSTEM_COLORS[system], label=label)
        values = {key: cols[key] for key in ("time_ps", "time_fs", "lag_frames", "n_origins", "n_OT", "C_OT")}
        curves.append(dict(system=system, bond=bond, label=label, oxygen_type="OT", bonds=pairs, **values))
    ax.set_title(f"Terminal bonds  ·  {temp} K")
    ax.set(xlabel="Lag time (ps)", ylabel="C(t)", xticks=[0, 5, 10, 15, 20], xlim=(0, 20))
    ticks = np.linspace(0.96, 0.99, 7) if temp == 300 else np.linspace(0.65, 1, 8)
    ax.set_yticks(ticks)
    ax.set_ylim(ticks[0], ticks[-1])
    ax.yaxis.set_major_formatter(FormatStrFormatter("%.3f" if temp == 300 else "%.2f"))
    ax.tick_params(length=2, pad=2, width=0.5)
    if ax.lines:
        ax.legend(loc="lower left", **LEGEND)
    save_oxygen(fig, root, f"Ct_terminal_{temp}K.png", {"temperature_K": temp, "curves": curves})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", type=Path, default=Path("NTP_Ct_20ps"))
    root = parser.parse_args().directory
    set_style()
    panels = draw_grid(
        root, [("1p5Na2O", "Ta-O"), ("NTP_3_1", "P-O"), ("NTP_1_1", "P-O")],
        [np.linspace(0.96, 1, 5), np.linspace(0.65, 1, 8)], "NT_TaO_NTP_PO.png")
    for temp in TEMPS:
        draw_terminal(root, panels, temp)
    panels += draw_grid(
        root, [("NTP_3_1", "Ta-O"), ("NTP_1_1", "Ta-O")],
        [np.linspace(0.92, 1, 5), np.linspace(0.75, 1, 6)], "NTP_TaO.png")
    with (root / "oxygen_summary.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["system", "temperature_K", "bond", "type", "n_bonds",
                         "n_unique_oxygen", "C_0.2ps", "C_1ps", "C_5ps", "C_10ps", "C_19.8ps"])
        for panel in panels:
            cols = panel["columns"]
            for key in ("OB", "OT", "OU"):
                unique = {b["oxygen_index"] for b in panel["bonds"] if b["type"] == key}
                writer.writerow([panel["system"], panel["temperature_K"], panel["bond"], key,
                                 cols[f"n_{key}"][0], len(unique),
                                 *(cols[f"C_{key}"][i] for i in (0, 4, 24, 49, 98))])


if __name__ == "__main__":
    main()
