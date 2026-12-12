"""计算 NTP 3:1 的 600 K 示例，合并三种键的两套时间原点采样结果。"""

import argparse
import csv
import hashlib
from pathlib import Path
import shutil
import subprocess
import sys


BONDS = ("Ta-Cl", "Ta-O", "P-O")
CALCULATOR = Path(__file__).with_name("framework_bond_acf.py")


def calculate(trajectory, output, bond, stride):
    center, ligand = bond.split("-")
    folder = output / bond / f"origins_{stride}"
    command = [
        sys.executable, str(CALCULATOR), str(trajectory),
        "--center", center, "--ligand", ligand,
        "--time-step", "2", "--step-skip", "100",
        "--all-lags", "--include-zero", "--origin-stride", str(stride),
        "--out-dir", str(folder),
    ]
    mapping = output / f"mapping_{bond}.csv"
    if stride == 100:
        command.extend(["--mapping", str(mapping)])
    subprocess.run(command, check=True)
    if stride == 1:
        shutil.copyfile(folder / "mapping.csv", mapping)
    with (folder / "Ct.csv").open(newline="") as handle:
        return list(csv.DictReader(handle))


def merge(tables, output, stride):
    time_fields = ("lag_frames", "time_fs", "time_ps", "n_origins")
    combined = []
    for rows in zip(*(tables[bond] for bond in BONDS), strict=True):
        if any(row[k] != rows[0][k] for row in rows for k in time_fields):
            raise ValueError("Inconsistent lag grids or time-origin counts across bonds.")
        time_values = [rows[0][k] for k in time_fields]
        combined.append(time_values + [row["C(t)"] for row in rows])
    if len(combined) != 10001:
        raise ValueError("The 600 K example expects 10,001 frames at 200 fs per frame.")

    def save(name, values):
        with (output / name).open("w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow([*time_fields, *BONDS])
            writer.writerows(values)

    save(f"Ct_stride{stride}.csv", combined)
    if stride == 100:
        save("Ct_Wuzhen_0.2-19.8ps.csv", [row for row in combined if 0 < float(row[2]) < 20])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("xdatcar", type=Path)
    parser.add_argument("--out-dir", type=Path, default=Path("NTP_3_1_600K"))
    args = parser.parse_args()
    for stride in (1, 100):
        tables = {bond: calculate(args.xdatcar, args.out_dir, bond, stride) for bond in BONDS}
        merge(tables, args.out_dir, stride)
    digest = hashlib.sha256()
    with args.xdatcar.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    (args.out_dir / "trajectory.sha256").write_text(
        f"{digest.hexdigest()}  {args.xdatcar.name}\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
