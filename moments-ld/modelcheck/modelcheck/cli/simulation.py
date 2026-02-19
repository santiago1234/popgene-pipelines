#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path

from modelcheck import simulation  # asumes que ahí vive run_simulation/save_tree_sequence


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="modelcheck-neutral-sim",
        description="Run an msprime simulation from a YAML config and write a .trees file.",
    )
    p.add_argument("sim_yaml", type=Path, help="YAML file with simulation parameters.")
    p.add_argument("out_trees", type=Path, help="Output path (.trees).")
    return p


def main(sim_yaml: Path, out_trees: Path) -> None:
    sim_yaml = sim_yaml.expanduser().resolve()
    out_trees = out_trees.expanduser().resolve()
    out_trees.parent.mkdir(parents=True, exist_ok=True)

    sim_params = simulation.load_sim_params(str(sim_yaml))
    ts = simulation.run_simulation(sim_params)
    simulation.save_tree_sequence(ts, str(out_trees))

    print(f"Saved tree sequence to: {out_trees}")
    print(f"num_samples={ts.num_samples} num_trees={ts.num_trees} num_sites={ts.num_sites}")


def cli(argv=None) -> None:
    args = build_parser().parse_args(argv)
    main(args.sim_yaml, args.out_trees)


if __name__ == "__main__":
    cli()

