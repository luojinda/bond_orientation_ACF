"""Calculate the 300/600 K NT and NTP comparison from six 2 ns trajectories."""
import argparse
import csv
import hashlib
from pathlib import Path
import subprocess
import sys


def calculate(trajectory, bond, folder):
    center, ligand = bond.split("-")
    command = [
        sys.executable, str(Path(__file__).with_name("framework_bond_acf.py")),
        str(trajectory), "--center", center, "--ligand", ligand,
        "--time-step", "2", "--step-skip", "100", "--origin-stride", "100",
        "--lag-stop-ps", "20", "--out-dir", str(folder),
    ]
    if ligand == "O":
        command.append("--split-oxygen")
    subprocess.run(command, check=True)
    with (folder / "Ct.csv").open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    if len(rows) != 99 or any(int(r["n_origins"]) != 100 for r in rows):
        raise ValueError(f"Unexpected time grid for {trajectory}. Check the 2 ns input.")
    return [r["C(t)"] for r in rows]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_dir", type=Path, help="Parent of 1p5Na2O, NTP_3_1 and NTP_1_1.")
    parser.add_argument("--out-dir", type=Path, default=Path("NTP_Ct_20ps"))
    args = parser.parse_args()
    columns = {}
    checksums = []
    for temp in ("300K", "600K"):
        for system in ("1p5Na2O", "NTP_1_1", "NTP_3_1"):
            relative = Path(system) / f"XDATCAR_{temp}"
            trajectory = args.input_dir / relative
            digest = hashlib.sha256()
            frames = 0
            with trajectory.open("rb") as handle:
                for line in handle:
                    digest.update(line)
                    if line.startswith(b"Direct configuration"):
                        frames += 1
            if frames != 10001:
                raise ValueError(f"Expected 10,001 saved frames in {trajectory}, found {frames}.")
            checksums.append(f"{digest.hexdigest()}  {relative.as_posix()}\n")
            bonds = ("Ta-Cl", "Ta-O") if system == "1p5Na2O" else ("Ta-Cl", "Ta-O", "P-O")
            for bond in bonds:
                folder = args.out_dir / "data" / system / temp / bond
                columns[f"{system}_{temp}_{bond}"] = calculate(trajectory, bond, folder)

    with (args.out_dir / "Ct_all.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["lag_frames", "time_fs", "time_ps", "n_origins", *columns])
        for lag, values in enumerate(zip(*columns.values(), strict=True), start=1):
            writer.writerow([lag, lag * 200, lag / 5, 100, *values])
    (args.out_dir / "trajectory.sha256").write_text("".join(checksums), encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
