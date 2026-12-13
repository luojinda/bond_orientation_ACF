#!/usr/bin/env python3
"""Calculate first-order framework-bond orientation ACF from a VASP XDATCAR.

Requires NumPy, SciPy and pymatgen. Run with --help for usage.
Atom indices in the optional input mapping and the output mapping are zero-based
XDATCAR indices. Each headerless row is center,ligand1,ligand2,...
Use --split-oxygen to group retained M-O bonds by first-frame O coordination.
"""

import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
import gzip
from itertools import islice
import math
import os
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np
from scipy.fft import irfft, next_fast_len, rfft
from pymatgen.analysis.local_env import CrystalNN
from pymatgen.core import Lattice, Structure
from pymatgen.util.coord import pbc_shortest_vectors


FRAME = re.compile(rb"\s*Direct\s+configuration\s*=\s*(\d+)\s*", re.IGNORECASE)
OXYGEN_TYPES = ("OB", "OT", "OU")
SPLIT_FILES = ("Ct_oxygen.csv", "oxygen_bonds.csv", "mapping_OB.csv", "mapping_OT.csv", "mapping_OU.csv")


@dataclass
class FrameBatch:
    species: tuple
    lattice: Lattice
    coordinates: np.ndarray


def read_header(handle):
    scale_tokens = handle.readline().split()
    basis = np.array([handle.readline().split() for _ in range(3)], dtype=float)
    names = handle.readline().decode("ascii").split()
    counts = [int(field) for field in handle.readline().split()]
    if basis.shape != (3, 3) or not names or len(names) != len(counts) or min(counts) < 1:
        raise ValueError("Invalid XDATCAR header. Expected VASP 5 species and atom counts.")

    scale = np.array(scale_tokens, dtype=float)
    volume = abs(np.linalg.det(basis))
    if not np.isfinite(volume) or volume == 0 or not np.all(np.isfinite(scale)):
        raise ValueError("Invalid lattice in XDATCAR header.")
    if scale.size == 1 and scale[0] < 0:
        scale[0] = (-scale[0] / volume) ** (1 / 3)
    if scale.size not in (1, 3) or np.any(scale <= 0):
        raise ValueError("Invalid lattice scaling in XDATCAR header.")
    species = tuple(name for name, count in zip(names, counts) for _ in range(count))
    return species, Lattice(basis * scale)


def decode_frames(species, lattice, lines):
    expected_values = len(lines) * 3
    # Some exporters append an element symbol to every position.
    if len(lines[0].split()) == 4:
        symbols = [symbol.encode("ascii") for symbol in species]
        for index, line in enumerate(lines):
            coords, label = line.rsplit(None, 1)
            if label != symbols[index % len(symbols)]:
                raise ValueError("Coordinate label disagrees with the XDATCAR species order.")
            lines[index] = coords + b"\n"
    coords = np.fromstring(b"".join(lines), dtype=np.float64, sep=" ")
    if coords.size != expected_values or not np.all(np.isfinite(coords)):
        raise ValueError("Malformed coordinate data. Expected three finite fractional values per atom.")
    return FrameBatch(species, lattice, coords.reshape(-1, len(species), 3))


def frame_batches(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as handle:
        if not handle.readline():
            raise ValueError("Empty trajectory.")
        species, lattice = read_header(handle)
        atoms = len(species)
        batch_size = min(256, max(1, 131072 // atoms))
        lines = []
        last_id = None
        id_stride = None
        resets = 0
        for line in handle:
            if not line.strip():
                continue
            marker = FRAME.fullmatch(line)
            if marker is None:
                # Concatenated and variable-cell XDATCARs can contain another header.
                if lines:
                    yield decode_frames(species, lattice, lines)
                    lines = []
                new_species, lattice = read_header(handle)
                if new_species != species:
                    raise ValueError("Atom ordering or species changed in a repeated XDATCAR header.")
                marker = FRAME.fullmatch(handle.readline())
                if marker is None:
                    raise ValueError("Expected a Direct configuration marker after the XDATCAR header.")
            frame_id = int(marker.group(1))
            if last_id is not None:
                delta = frame_id - last_id
                if delta <= 0:
                    resets += 1
                elif id_stride is None:
                    id_stride = delta
                elif delta != id_stride:
                    raise ValueError(
                        f"Configuration number jumps from {last_id} to {frame_id}. "
                        "Check that the trajectory has uniform frame spacing."
                    )
            last_id = frame_id
            frame_lines = list(islice(handle, atoms))
            if len(frame_lines) != atoms:
                raise ValueError(f"Truncated XDATCAR at configuration {frame_id}.")
            lines.extend(frame_lines)
            if len(lines) == batch_size * atoms:
                yield decode_frames(species, lattice, lines)
                lines = []
        if lines:
            yield decode_frames(species, lattice, lines)
        if resets:
            print(f"Configuration numbers restart {resets} time(s). "
                  "Using file order and the supplied frame interval across joins.", file=sys.stderr)


def crystalnn_pairs(species, lattice, coords, center, ligand):
    structure = Structure(lattice, species, coords, to_unit_cell=True)
    cnn = CrystalNN()
    pairs = []
    for i, element in enumerate(species):
        if element == center:
            try:
                neighbors = cnn.get_nn_info(structure, i)
            except Exception as error:
                raise ValueError(f"CrystalNN failed for {center} at atom index {i}: {error}") from error
            matching = {item["site_index"] for item in neighbors if species[item["site_index"]] == ligand}
            pairs.extend((i, j) for j in sorted(matching))
    return pairs


@dataclass(frozen=True)
class OxygenSite:
    category: str
    motif: str
    neighbors: tuple


def classify_oxygen(batch, oxygen_indices, framework_cations=None):
    """Use first-frame O-centered neighborhoods, independently of M-centered bond screening."""
    species = batch.species
    excluded = {"Li", "Na", "O", "Cl"}
    allowed = set(framework_cations) if framework_cations else set(species) - excluded
    if allowed & excluded or not allowed.intersection(species):
        raise ValueError("Specify framework cations present in the trajectory, excluding Li/Na/O/Cl.")
    keep = [i for i, symbol in enumerate(species) if symbol not in {"Li", "Na"}]
    compact_index = {original: compact for compact, original in enumerate(keep)}
    structure = Structure(batch.lattice, [species[i] for i in keep],
                          batch.coordinates[0, keep], to_unit_cell=True)
    cnn = CrystalNN()
    result = {}
    for oxygen in sorted(set(oxygen_indices)):
        try:
            info = cnn.get_nn_info(structure, compact_index[oxygen])
        except Exception as error:
            raise ValueError(f"CrystalNN failed for O at original index {oxygen}: {error}") from error
        # Count each physical periodic image once and retain the original XDATCAR index.
        neighbors = set()
        for entry in info:
            original = keep[entry["site_index"]]
            if species[original] in allowed:
                image = tuple(int(round(v)) for v in entry["image"])
                neighbors.add((original, image))
        counts = Counter(species[index] for index, _ in neighbors)
        motif = "-".join(f"{symbol}{count}" for symbol, count in sorted(counts.items())) or "none"
        category = "OB" if len(neighbors) >= 2 else "OT" if neighbors else "OU"
        result[oxygen] = OxygenSite(category, motif, tuple(sorted(neighbors)))
    return result


def read_mapping(path, species, center, ligand):
    pairs = []
    centers_seen = set()
    with path.open(newline="", encoding="utf-8-sig") as handle:
        for row_number, row in enumerate(csv.reader(handle), 1):
            if not any(field.strip() for field in row):
                continue
            try:
                i = int(row[0])
                ligand_ids = [int(field) for field in row[1:] if field.strip()]
            except ValueError as error:
                raise ValueError(f"Expected integer atom indices on mapping line {row_number}.") from error
            if not (0 <= i < len(species) and species[i] == center):
                raise ValueError(f"Mapping line {row_number}: atom {i} is not a valid {center} index.")
            if i in centers_seen or len(ligand_ids) != len(set(ligand_ids)):
                raise ValueError(f"Mapping line {row_number}: duplicate center row or ligand index.")
            if any(not (0 <= j < len(species) and species[j] == ligand) for j in ligand_ids):
                raise ValueError(f"Mapping line {row_number}: expected valid {ligand} ligand indices.")
            centers_seen.add(i)
            pairs.extend((i, j) for j in ligand_ids)
    return pairs


def bond_vectors(batch, centers, ligands):
    delta = batch.coordinates[:, ligands] - batch.coordinates[:, centers]
    matrix = batch.lattice.matrix
    metric = matrix @ matrix.T
    if np.allclose(metric, np.diag(np.diag(metric)), rtol=0, atol=1e-10):
        # For orthogonal axes, the shortest image can be chosen componentwise.
        delta -= np.rint(delta)
        return delta @ matrix
    # One origin against many displacements avoids an all-by-all atom distance matrix.
    return pbc_shortest_vectors(batch.lattice, [0, 0, 0], delta.reshape(-1, 3)).reshape(delta.shape)


def endpoint_mask(initial_pairs, final_pairs, endpoint_filter):
    final_pairs = set(final_pairs)
    present = [pair in final_pairs for pair in initial_pairs]
    if endpoint_filter == "pair-intersection":
        return np.array(present, dtype=bool)
    changed_centers = {center for (center, _), exists in zip(initial_pairs, present) if not exists}
    return np.array([center not in changed_centers for center, _ in initial_pairs], dtype=bool)


def stage_vectors(args, vector_path):
    pairs = None
    oxygen = {}
    frame_count = 0
    with vector_path.open("wb") as handle:
        for batch in frame_batches(args.xdatcar):
            if pairs is None:
                if args.center not in batch.species or args.ligand not in batch.species:
                    raise ValueError("The requested center and ligand species must both exist in the XDATCAR.")
                if args.mapping:
                    pairs = read_mapping(args.mapping, batch.species, args.center, args.ligand)
                else:
                    pairs = crystalnn_pairs(
                        batch.species, batch.lattice, batch.coordinates[0], args.center, args.ligand
                    )
                if not pairs:
                    raise ValueError("No input or first-frame bonds were found.")
                centers, ligands = np.asarray(pairs, dtype=np.intp).T
                if args.split_oxygen:
                    oxygen = classify_oxygen(batch, ligands, args.framework_cations)
                valid_lengths = np.ones(len(pairs), dtype=bool)
                zero_lengths = np.zeros(len(pairs), dtype=bool)
                print(f"Reading trajectory for {len(pairs)} candidate bonds.", flush=True)
            vectors = bond_vectors(batch, centers, ligands)
            lengths = np.linalg.norm(vectors, axis=2)
            zero_lengths |= np.any(lengths == 0, axis=0)
            if args.max_bond_length_angstrom is not None:
                valid_lengths &= np.all(lengths <= args.max_bond_length_angstrom, axis=0)
            np.divide(vectors, lengths[..., None], out=vectors, where=lengths[..., None] != 0)
            vectors.tofile(handle)
            frame_count += len(batch.coordinates)
            last_lattice = batch.lattice
            last_coords = batch.coordinates[-1]
    if frame_count < 2:
        raise ValueError("At least two complete frames are required.")

    if not args.mapping:
        final_pairs = crystalnn_pairs(batch.species, last_lattice, last_coords, args.center, args.ligand)
        at_endpoints = endpoint_mask(pairs, final_pairs, args.endpoint_filter)
        print(f"Endpoint screening retained {int(at_endpoints.sum())}/{len(pairs)} bonds.", flush=True)
        valid_lengths &= at_endpoints
    if np.any(zero_lengths & valid_lengths):
        i, j = pairs[int(np.flatnonzero(zero_lengths & valid_lengths)[0])]
        raise ValueError(f"Coincident atoms {i} and {j} in a retained bond; its orientation is undefined.")
    indices = np.flatnonzero(valid_lengths)
    if not indices.size:
        raise ValueError("No bonds passed the mapping and length selection.")
    return frame_count, pairs, indices, oxygen


def autocorrelation(vectors, indices, max_lag, origin_stride, workers):
    nframes = vectors.shape[0]
    nfft = next_fast_len(2 * nframes - 1, real=True)
    spectral_sum = np.zeros(nfft // 2 + 1, dtype=np.complex128)
    # Restrict the temporary working set for long trajectories.
    bytes_per_bond = 3 * (8 * nframes + 3 * 16 * len(spectral_sum))
    batch_bonds = max(1, min(32, (192 * 1024**2) // bytes_per_bond))
    mask = np.arange(nframes) % origin_stride == 0 if origin_stride != 1 else None
    for start in range(0, len(indices), batch_bonds):
        selection = indices[start:start + batch_bonds]
        components = np.ascontiguousarray(vectors[:, selection, :].transpose(1, 2, 0))
        spectrum = rfft(components, n=nfft, axis=-1, workers=workers)
        if mask is None:
            spectral_sum += np.einsum("ijk,ijk->k", spectrum.conj(), spectrum)
        else:
            components *= mask
            origin_spectrum = rfft(components, n=nfft, axis=-1, workers=workers)
            spectral_sum += np.einsum("ijk,ijk->k", origin_spectrum.conj(), spectrum)
    sums = irfft(spectral_sum, n=nfft, workers=workers)[:max_lag + 1]
    lags = np.arange(max_lag + 1)
    n_origins = (nframes - 1 - lags) // origin_stride + 1
    return sums / (n_origins * len(indices)), n_origins


def write_mapping(path, pairs):
    by_center = defaultdict(list)
    for i, j in pairs:
        by_center[i].append(j)
    with path.open("w", encoding="utf-8", newline="") as handle:
        csv.writer(handle).writerows((i, *ligands) for i, ligands in by_center.items())
    return len(by_center)


def split_correlations(vectors, indices, pairs, oxygen, max_lag, args, temp_dir):
    """Transform each bond once. Empty groups have a zero count and no numerical Ct."""
    groups = {category: [] for category in OXYGEN_TYPES}
    with (temp_dir / "oxygen_bonds.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["center_index", "oxygen_index", "type", "coordination", "motif",
                         "framework_index_and_image"])
        for index in indices:
            center, ligand = pairs[index]
            site = oxygen[ligand]
            groups[site.category].append(index)
            detail = " ".join(f"{i}@({x},{y},{z})" for i, (x, y, z) in site.neighbors)
            writer.writerow([center, ligand, site.category, len(site.neighbors), site.motif, detail])

    total = np.zeros(max_lag + 1)
    curves = {}
    for category, selected in groups.items():
        write_mapping(temp_dir / f"mapping_{category}.csv", (pairs[i] for i in selected))
        if selected:
            ct, n_origins = autocorrelation(vectors, selected, max_lag, args.origin_stride, args.workers)
            total += len(selected) * ct
            curves[category] = ct
        print(f"{category}: {len(selected)} bonds", flush=True)
    total /= len(indices)
    with (temp_dir / "Ct_oxygen.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["lag_frames", "time_fs", "time_ps", "n_origins", "C_all", "n_all",
                         "C_OB", "n_OB", "C_OT", "n_OT", "C_OU", "n_OU"])
        for lag in range(0 if args.include_zero else 1, max_lag + 1):
            dt = lag * (args.time_step * args.step_skip)
            row = [lag, f"{dt:.15g}", f"{dt/1000:.15g}", n_origins[lag], f"{total[lag]:.15g}", len(indices)]
            for category, selected in groups.items():
                row.extend([f"{curves[category][lag]:.15g}" if selected else "", len(selected)])
            writer.writerow(row)
    return total, n_origins


def write_results(out_dir, pairs, lags, frame_dt_fs, ct, n_origins, temp_dir, files):
    n_centers = write_mapping(temp_dir / "mapping.csv", pairs)
    with (temp_dir / "Ct.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["lag_frames", "time_fs", "time_ps", "C(t)", "n_origins", "n_bonds"])
        for lag, value, count in zip(lags, ct, n_origins):
            dt = lag * frame_dt_fs
            writer.writerow([lag, f"{dt:.15g}", f"{dt / 1000:.15g}", f"{value:.15g}", count, len(pairs)])
    for name in files:
        (temp_dir / name).replace(out_dir / name)
    return n_centers


def positive_int(value):
    number = int(value)
    if number < 1:
        raise argparse.ArgumentTypeError("Expected a positive integer.")
    return number


def positive_float(value):
    number = float(value)
    if not math.isfinite(number) or number <= 0:
        raise argparse.ArgumentTypeError("Expected a finite positive number.")
    return number


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("xdatcar", type=Path, help="Input XDATCAR or XDATCAR.gz.")
    parser.add_argument("--center", required=True, help="Center element, e.g. Ta or P.")
    parser.add_argument("--ligand", choices=("Cl", "O"), required=True)
    parser.add_argument("--split-oxygen", action="store_true",
                        help="Group retained M-O bonds by first-frame CrystalNN: OB >=2, OT=1, OU=0.")
    parser.add_argument("--framework-cations", nargs="+", metavar="ELEMENT",
                        help="With --split-oxygen: default all elements except Li, Na, O and Cl.")
    parser.add_argument("--time-step", type=positive_float, required=True, metavar="FS",
                        help="MD integration timestep in fs.")
    parser.add_argument("--step-skip", type=positive_int, required=True, metavar="STEPS",
                        help="MD steps per saved frame. Frame interval = time-step * step-skip.")
    parser.add_argument("--origin-stride", type=positive_int, default=100, metavar="FRAMES",
                        help="Time-origin stride in saved frames (default: 100, matching Wuzhen; use 1 for every frame).")
    lag_limit = parser.add_mutually_exclusive_group()
    lag_limit.add_argument("--lag-stop-ps", type=positive_float, default=20.0, metavar="PS",
                           help="Exclusive lag limit in ps (default: 20, matching Wuzhen).")
    lag_limit.add_argument("--all-lags", action="store_true", help="Calculate up to the last available frame lag.")
    parser.add_argument("--include-zero", action="store_true", help="Include the zero-lag row C(0) = 1.")
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument("--mapping", type=Path, help="Use a final mapping instead of M-centered screening.")
    selection.add_argument("--endpoint-filter", choices=("center-subset", "pair-intersection"),
                           default="center-subset",
                           help="Keep an entire initial row if all ligands survive (default), or keep each common bond.")
    parser.add_argument("--max-bond-length-angstrom", type=positive_float, metavar="ANGSTROM",
                        help="Also discard any bond over this distance in any saved frame.")
    parser.add_argument("--workers", type=positive_int,
                        default=os.environ.get("SLURM_CPUS_PER_TASK", "1"),
                        help="FFT threads (default: SLURM_CPUS_PER_TASK or 1).")
    parser.add_argument("--out-dir", type=Path, help="Output directory (default: Ct_CENTER-LIGAND).")
    return parser.parse_args()


def main():
    args = parse_args()
    start = perf_counter()
    if args.center == args.ligand:
        raise ValueError("Center and ligand elements must be different.")
    if args.split_oxygen and (args.ligand != "O" or args.center in {"Li", "Na", "Cl"}):
        raise ValueError("--split-oxygen requires a framework center and --ligand O.")
    if args.framework_cations and (not args.split_oxygen or args.center not in args.framework_cations):
        raise ValueError("--framework-cations requires --split-oxygen and must include the center.")
    suffix = "_oxygen" if args.split_oxygen else ""
    out_dir = args.out_dir or Path(f"Ct_{args.center}-{args.ligand}{suffix}")
    files = ("mapping.csv", "Ct.csv") + (SPLIT_FILES if args.split_oxygen else ())
    for name in files:
        destination = (out_dir / name).resolve()
        if args.xdatcar.resolve() == destination or (args.mapping and args.mapping.resolve() == destination):
            raise ValueError("Choose an output directory whose outputs do not overwrite inputs.")
    out_dir.mkdir(parents=True, exist_ok=True)
    frame_dt_fs = args.time_step * args.step_skip
    if not math.isfinite(frame_dt_fs):
        raise ValueError("The XDATCAR frame interval must be finite.")
    with TemporaryDirectory(prefix=".acf-", dir=out_dir) as scratch:
        temp_dir = Path(scratch)
        vector_path = temp_dir / "vectors.bin"
        nframes, initial_pairs, indices, oxygen = stage_vectors(args, vector_path)
        pairs = [initial_pairs[i] for i in indices]
        first_lag = 0 if args.include_zero else 1
        max_lag = nframes - 1
        if not args.all_lags and args.lag_stop_ps <= max_lag * frame_dt_fs / 1000:
            lag_frames = args.lag_stop_ps / (frame_dt_fs / 1000)
            max_lag = min(max_lag, math.ceil(math.nextafter(lag_frames, -math.inf)) - 1)
        if max_lag < first_lag:
            raise ValueError("No output lags. Increase --lag-stop-ps, use --all-lags, or add --include-zero.")
        print(f"Correlating {len(pairs)} bonds over {nframes} frames, "
              f"frame interval {frame_dt_fs:g} fs, origin stride {args.origin_stride} frames.", flush=True)
        vectors = np.memmap(vector_path, dtype=np.float64, mode="r", shape=(nframes, len(initial_pairs), 3))
        try:
            if args.split_oxygen:
                ct, n_origins = split_correlations(vectors, indices, initial_pairs, oxygen, max_lag, args, temp_dir)
            else:
                ct, n_origins = autocorrelation(vectors, indices, max_lag, args.origin_stride, args.workers)
        finally:
            del vectors
        n_centers = write_results(
            out_dir, pairs, range(first_lag, max_lag + 1), frame_dt_fs, ct[first_lag:], n_origins[first_lag:],
            temp_dir, files
        )
    print(f"Wrote {out_dir / 'Ct.csv'} and mapping.csv ({n_centers} centers, {len(pairs)} bonds) "
          f"in {perf_counter() - start:.2f} s.", flush=True)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as error:
        sys.exit(f"Error: {error}")
