"""Command-line interface: ``hcp-gen`` or ``python -m hcp_generator.cli``."""
from __future__ import annotations

import argparse
from collections import Counter

from .export import write_xyz
from .lattice import ELEMENTS, IDEAL_C_OVER_A, generate_hcp
from .neighbours import coordination_numbers, shell_summary


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="hcp-gen", description="HCP crystal structure generator")
    p.add_argument("--element", choices=sorted(ELEMENTS), help="use real lattice parameters")
    p.add_argument("--a", type=float, default=1.0, help="lattice constant a (default 1.0)")
    p.add_argument("--c-over-a", type=float, default=IDEAL_C_OVER_A, help="c/a ratio (default ideal 1.633)")
    p.add_argument("--reps", type=int, nargs=3, default=(4, 3, 3), metavar=("NX", "NY", "NZ"))
    p.add_argument("--tol", type=float, default=0.05, help="first-shell tolerance (default 0.05 = 5%%)")
    p.add_argument("--plot", action="store_true", help="show the 3D plot")
    p.add_argument("--save", metavar="PNG", help="save the 3D plot to a PNG file")
    p.add_argument("--xyz", metavar="FILE", help="export atoms to an extended-XYZ file")
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    a, c_over_a = args.a, args.c_over_a
    if args.element:
        a, c = ELEMENTS[args.element]
        c_over_a = c / a

    positions, box = generate_hcp(a, c_over_a, tuple(args.reps))
    cn, d_nn = coordination_numbers(positions, box, args.tol)

    print(f"atoms           : {len(positions)}")
    print(f"a, c/a          : {a:.4f}, {c_over_a:.4f} (ideal {IDEAL_C_OVER_A:.4f})")
    print(f"nearest-neighbour distance : {d_nn:.4f}")
    print(f"coordination numbers       : {dict(Counter(cn.tolist()))}")
    print(f"first shell of atom 0      : {shell_summary(positions, box, 0, args.tol)}")
    ok = set(cn.tolist()) == {12}
    print("CN = 12 verified" if ok else "CN != 12 (check c/a and --tol)")

    if args.xyz:
        write_xyz(args.xyz, positions, box, symbol=args.element or "X")
        print(f"wrote {args.xyz}")
    if args.plot or args.save:
        from .visualise import plot_structure

        plot_structure(positions, box, tol=args.tol, save=args.save, show=args.plot)
        if args.save:
            print(f"saved {args.save}")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
