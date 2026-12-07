#!/usr/bin/env python3

import argparse
import json
import math
from pathlib import Path


BOHR_TO_ANGSTROM = 0.529177210903
NM_TO_ANGSTROM = 10.0
DEFAULT_SCALE_FACTORS = [1.4, 1.6, 1.8, 2.0]
DEFAULT_POINT_DENSITY = 2.0  # points / Angstrom^2 on each atom sphere
DEFAULT_MIN_POINT_DISTANCE = 0.35  # Angstrom

DEFAULT_GEOMETRY = """
0 1
O    0.000000    0.000000    0.000000
H    0.758602    0.000000    0.504284
H   -0.758602    0.000000    0.504284
noreorient
nocom
symmetry c1
"""


def parse_run_calcs_geometry(text):
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    if not lines:
        raise ValueError("geometry block is empty")

    charge = 0
    multiplicity = 1
    start = 0
    first = lines[0].split()
    if len(first) >= 2:
        try:
            charge = int(float(first[0]))
            multiplicity = int(float(first[1]))
            start = 1
        except ValueError:
            pass

    symbols = []
    coords = []
    units = "angstrom"
    ignored = {"noreorient", "nocom"}

    for line in lines[start:]:
        parts = line.split()
        key = parts[0].lower()
        if key in ignored:
            continue
        if key == "symmetry":
            continue
        if key == "units" and len(parts) >= 2:
            units = parts[1].lower()
            continue
        if len(parts) < 4:
            continue

        try:
            xyz = [float(parts[1]), float(parts[2]), float(parts[3])]
        except ValueError:
            continue

        symbols.append(parts[0])
        coords.append(xyz)

    if not symbols:
        raise ValueError("no atoms found in geometry block")

    if units == "bohr":
        coords = [[value * BOHR_TO_ANGSTROM for value in xyz] for xyz in coords]
    elif units not in {"angstrom", "ang", "a"}:
        raise ValueError(f"unsupported units '{units}'")

    return symbols, coords, charge, multiplicity


def read_xyz(path):
    lines = [line.strip() for line in path.read_text().splitlines() if line.strip()]
    if len(lines) < 3:
        raise ValueError(f"{path} does not look like an xyz file")
    natoms = int(lines[0])
    symbols = []
    coords = []
    for line in lines[2 : 2 + natoms]:
        parts = line.split()
        if len(parts) < 4:
            raise ValueError(f"invalid xyz line '{line}'")
        symbols.append(parts[0])
        coords.append([float(parts[1]), float(parts[2]), float(parts[3])])
    return symbols, coords, 0, 1


def load_geometry(geometry_file=None, xyz_file=None):
    if geometry_file is not None and xyz_file is not None:
        raise ValueError("use either --geometry-file or --xyz-file, not both")
    if geometry_file is not None:
        return parse_run_calcs_geometry(geometry_file.read_text())
    if xyz_file is not None:
        return read_xyz(xyz_file)
    return parse_run_calcs_geometry(DEFAULT_GEOMETRY)


def get_vdw_radii(vdwradii_file):
    radii = {}
    for line in vdwradii_file.read_text().splitlines():
        parts = line.split()
        if len(parts) != 3:
            continue
        try:
            radii[parts[1]] = float(parts[2]) * NM_TO_ANGSTROM
        except ValueError:
            continue
    if not radii:
        raise ValueError(f"no radii read from {vdwradii_file}")
    return radii


def fibonacci_sphere_points(npoints, radius, center):
    if npoints <= 1:
        return [list(center)]

    points = []
    golden_angle = math.pi * (3.0 - math.sqrt(5.0))
    for idx in range(npoints):
        y = 1.0 - (2.0 * idx) / (npoints - 1)
        radial = math.sqrt(max(0.0, 1.0 - y * y))
        theta = golden_angle * idx
        x = math.cos(theta) * radial
        z = math.sin(theta) * radial
        points.append(
            [
                center[0] + radius * x,
                center[1] + radius * y,
                center[2] + radius * z,
            ]
        )
    return points


def point_count_for_radius(radius, point_density):
    area = 4.0 * math.pi * radius * radius
    return max(1, int(round(area * point_density)))


def is_point_buried(point, atom_index, centers, scaled_radii, tol=1.0e-10):
    px, py, pz = point
    for other_index, center in enumerate(centers):
        if other_index == atom_index:
            continue
        dx = px - center[0]
        dy = py - center[1]
        dz = pz - center[2]
        if dx * dx + dy * dy + dz * dz < scaled_radii[other_index] ** 2 - tol:
            return True
    return False


def deduplicate_points(points, decimals=8):
    seen = set()
    unique = []
    for point in points:
        key = tuple(round(value, decimals) for value in point)
        if key in seen:
            continue
        seen.add(key)
        unique.append(list(key))
    return unique


def thin_points_by_min_distance(points, min_distance):
    if min_distance <= 0:
        return points, 0

    kept = []
    min_distance2 = min_distance * min_distance
    rejected = 0

    for point in points:
        keep = True
        for other in kept:
            dx = point[0] - other[0]
            dy = point[1] - other[1]
            dz = point[2] - other[2]
            if dx * dx + dy * dy + dz * dz < min_distance2:
                keep = False
                rejected += 1
                break
        if keep:
            kept.append(point)
    return kept, rejected


def generate_shell_points(
    symbols, coords, base_radii, scale_factor, point_density, min_point_distance
):
    centers = coords
    scaled_radii = [base_radii[symbol] * scale_factor for symbol in symbols]
    shell_points = []
    candidate_counts = []
    kept_counts = []

    for atom_index, center in enumerate(centers):
        radius = scaled_radii[atom_index]
        npoints = point_count_for_radius(radius, point_density)
        candidate_counts.append(npoints)
        candidates = fibonacci_sphere_points(npoints, radius, center)
        kept = 0
        for point in candidates:
            if is_point_buried(point, atom_index, centers, scaled_radii):
                continue
            shell_points.append(point)
            kept += 1
        kept_counts.append(kept)

    shell_points = deduplicate_points(shell_points)
    shell_points, thinning_rejected = thin_points_by_min_distance(
        shell_points, min_point_distance
    )
    return shell_points, candidate_counts, kept_counts, thinning_rejected, scaled_radii


def format_factor(scale_factor):
    text = f"{scale_factor:.6f}".rstrip("0").rstrip(".")
    return text if text else "0"


def shell_tag(scale_factor):
    return int(round(scale_factor * 10.0))


def estimate_shell_area_angstrom2(scaled_radii, candidate_counts, kept_counts):
    area = 0.0
    for radius, ncand, nkept in zip(scaled_radii, candidate_counts, kept_counts):
        if ncand <= 0:
            continue
        area += (float(nkept) / float(ncand)) * (4.0 * math.pi * radius * radius)
    return area


def write_molecule_pdb(path, symbols, coords):
    with open(path, "w") as handle:
        handle.write("MODEL  1\n")
        for idx, (symbol, xyz) in enumerate(zip(symbols, coords), start=1):
            handle.write(
                "%6s%5d %4s%1s%3s %1s%4d%1s   %8.3f%8.3f%8.3f%6.2f%6.2f          %2s%2s\n"
                % (
                    "HETATM",
                    idx,
                    symbol,
                    " ",
                    "RES",
                    "A",
                    1,
                    " ",
                    xyz[0],
                    xyz[1],
                    xyz[2],
                    0.0,
                    0.0,
                    symbol,
                    "0",
                )
            )
        handle.write("ENDMDL\n")


def write_surface_pdb(path, points):
    with open(path, "w") as handle:
        handle.write("TITLE     Pure Python vdW dot surface\n")
        handle.write("MODEL        1\n")
        for idx, point in enumerate(points, start=1):
            handle.write(
                "ATOM  {idx:5d}  DOT DOT A{resid:4d}    "
                "{x:8.3f}{y:8.3f}{z:8.3f}{occ:6.2f}{beta:6.2f}\n".format(
                    idx=idx,
                    resid=1,
                    x=point[0],
                    y=point[1],
                    z=point[2],
                    occ=1.0,
                    beta=0.0,
                )
            )
        handle.write("ENDMDL\n")


def write_xyz_points(path, points):
    with open(path, "w") as handle:
        for point in points:
            handle.write(f"{point[0]: .8f} {point[1]: .8f} {point[2]: .8f}\n")


def write_scaled_vdwradii(path, base_radii_angstrom, scale_factor):
    with open(path, "w") as handle:
        for symbol in sorted(base_radii_angstrom):
            scaled_radius_nm = (base_radii_angstrom[symbol] * scale_factor) / NM_TO_ANGSTROM
            handle.write(f"??? {symbol} {scaled_radius_nm:g}\n")


def write_area_xvg(path, area_angstrom2, scale_factor):
    area_nm2 = area_angstrom2 / (NM_TO_ANGSTROM * NM_TO_ANGSTROM)
    with open(path, "w") as handle:
        handle.write("# This file was created by generate_vdw_surface_grid.py\n")
        handle.write("# Surface area estimated from surviving surface-point fractions\n")
        handle.write(f"# Shell factor: {scale_factor:g}\n")
        handle.write('@    title "Solvent Accessible Surface"\n')
        handle.write('@    xaxis  label "Time (ps)"\n')
        handle.write('@    yaxis  label "Area (nm\\S2\\N)"\n')
        handle.write("@TYPE xy\n")
        handle.write('@    s0 legend "Total"\n')
        handle.write(f"      0.000    {area_nm2:.6f}\n")


def write_combined_grid(path, coords, shell_points):
    with open(path, "w") as handle:
        for xyz in coords:
            handle.write(f"{xyz[0]: .10f} {xyz[1]: .10f} {xyz[2]: .10f}\n")
        for point in shell_points:
            handle.write(f"{point[0]: .10f} {point[1]: .10f} {point[2]: .10f}\n")


def build_parser():
    parser = argparse.ArgumentParser(
        description="Generate vdW shell surface grids in pure Python using per-atom point densities."
    )
    parser.add_argument(
        "--geometry-file",
        type=Path,
        default=None,
        help="Geometry block in the same style used in run_calcs.py.",
    )
    parser.add_argument(
        "--xyz-file",
        type=Path,
        default=None,
        help="Alternative input as a plain xyz file.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("python_vdw_grid"),
        help="Directory where grid.dat and shell files will be written.",
    )
    parser.add_argument(
        "--vdwradii",
        type=Path,
        default=Path(__file__).resolve().parent / "data" / "vdwradii.dat",
        help="vdW radii table in the same format as Psi4_ACT/data/vdwradii.dat.",
    )
    parser.add_argument(
        "--scale-factors",
        nargs="+",
        type=float,
        default=DEFAULT_SCALE_FACTORS,
        help="vdW shell scale factors.",
    )
    parser.add_argument(
        "--point-density",
        type=float,
        default=DEFAULT_POINT_DENSITY,
        help="Target candidate-point density on each atom sphere in points/Angstrom^2.",
    )
    parser.add_argument(
        "--min-point-distance",
        type=float,
        default=DEFAULT_MIN_POINT_DISTANCE,
        help="Global minimum separation in Angstrom used to thin the surviving surface-point cloud. Set to 0 to disable.",
    )
    return parser


def main():
    args = build_parser().parse_args()
    if args.point_density <= 0:
        raise SystemExit("--point-density must be positive")
    if args.min_point_distance < 0:
        raise SystemExit("--min-point-distance must be non-negative")

    symbols, coords, charge, multiplicity = load_geometry(
        geometry_file=args.geometry_file,
        xyz_file=args.xyz_file,
    )
    radii = get_vdw_radii(args.vdwradii)

    missing = sorted({symbol for symbol in symbols if symbol not in radii})
    if missing:
        raise SystemExit(
            "Missing vdW radii for: " + ", ".join(missing) + f" in {args.vdwradii}"
        )

    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    all_shell_points = []
    write_molecule_pdb(output_dir / "mymol.pdb", symbols, coords)
    summary = {
        "charge": charge,
        "multiplicity": multiplicity,
        "symbols": symbols,
        "scale_factors": args.scale_factors,
        "point_density_per_angstrom2": args.point_density,
        "min_point_distance_angstrom": args.min_point_distance,
        "shells": [],
    }

    for scale_factor in args.scale_factors:
        points, candidate_counts, kept_counts, thinning_rejected, scaled_radii = generate_shell_points(
            symbols=symbols,
            coords=coords,
            base_radii=radii,
            scale_factor=scale_factor,
            point_density=args.point_density,
            min_point_distance=args.min_point_distance,
        )
        area_angstrom2 = estimate_shell_area_angstrom2(
            scaled_radii=scaled_radii,
            candidate_counts=candidate_counts,
            kept_counts=kept_counts,
        )

        shell_name = f"vdW_{format_factor(scale_factor)}"
        shell_dir = output_dir / shell_name
        shell_dir.mkdir(exist_ok=True)
        pdb_name = f"surface_{shell_tag(scale_factor)}.pdb"
        dat_name = f"surface_{shell_tag(scale_factor)}.dat"
        area_name = f"area_{scale_factor:g}.xvg"

        write_molecule_pdb(shell_dir / "mymol.pdb", symbols, coords)
        write_surface_pdb(shell_dir / pdb_name, points)
        write_xyz_points(shell_dir / dat_name, points)
        write_scaled_vdwradii(shell_dir / "vdwradii.dat", radii, scale_factor)
        write_area_xvg(shell_dir / area_name, area_angstrom2, scale_factor)
        all_shell_points.extend(points)

        shell_summary = {
            "scale_factor": scale_factor,
            "shell_dir": shell_name,
            "surface_pdb": pdb_name,
            "surface_dat": dat_name,
            "area_xvg": area_name,
            "estimated_area_angstrom2": area_angstrom2,
            "n_surface_points": len(points),
            "candidate_points_per_atom": candidate_counts,
            "kept_points_per_atom": kept_counts,
            "candidate_points_total": sum(candidate_counts),
            "thinning_rejected_total": thinning_rejected,
        }
        summary["shells"].append(shell_summary)

    write_combined_grid(output_dir / "grid.dat", coords, all_shell_points)
    with open(output_dir / "grid_summary.json", "w") as handle:
        json.dump(summary, handle, indent=2)

    print(f"Wrote combined grid to {output_dir / 'grid.dat'}")
    for shell in summary["shells"]:
        print(
            "Shell {scale_factor:g}: {n_surface_points} points "
            "from {candidate_points_total} candidates".format(**shell)
        )
    print(f"Wrote summary to {output_dir / 'grid_summary.json'}")


if __name__ == "__main__":
    main()
