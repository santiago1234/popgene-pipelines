#!/usr/bin/env python3

import argparse
import pickle
import demes
import demesdraw
import numpy as np
import matplotlib.pyplot as plt
import moments.LD

def main():
    parser = argparse.ArgumentParser(description="Plot inferred demographic model and LD statistics.")
    parser.add_argument("--model", required=True, help="Path to the inferred model YAML file.")
    parser.add_argument("--ld-stats", required=True, help="Path to the LD statistics pickle file.")
    parser.add_argument("--model-fig", required=True, help="Path to save the model figure (e.g., model.png).")
    parser.add_argument("--ld-fig", required=True, help="Path to save the LD figure (e.g., ld_plot.png).")
    args = parser.parse_args()

    # Load LD stats
    with open(args.ld_stats, "rb") as f:
        mv = pickle.load(f)

    # Load inferred model
    model = demes.load(args.model)

    # Save demographic model plot
    fig, ax = plt.subplots(figsize=(8, 4))
    demesdraw.tubes(model, log_time=True, ax=ax)
    plt.savefig(args.model_fig, dpi=600)
    plt.close(fig)

    # Generate LD decay curves at the bin edges of the data
    r_bins = np.array([b[0] for b in mv["bins"]] + [mv["bins"][-1][1]])
    y = moments.Demes.LD(
        model,
        sampled_demes=mv['pops'],
        r=r_bins,
    )
    y = moments.LD.LDstats(
        [(y_l + y_r) / 2 for y_l, y_r in zip(y[:-2], y[1:-1])] + [y[-1]],
        num_pops=y.num_pops,
        pop_ids=y.pop_ids,
    )
    y = moments.LD.Inference.sigmaD2(y)

    # Save LD decay plot
    fig = moments.LD.Plotting.plot_ld_curves_comp(
        y,
        mv['means'],
        [],
        rs=r_bins,
        stats_to_plot=[
            ["DD_0_0", "DD_0_1", "DD_1_1"],
            ["Dz_0_0_0", "Dz_0_1_1", "Dz_1_1_1"],
            ["pi2_0_0_1_1", "pi2_0_1_0_1", "pi2_1_1_1_1"]
        ],
        labels=[
            [r"$D_0^2$", r"$D_0 D_1$", r"$D_1^2$"],
            [r"$Dz_{0,0,0}$", r"$Dz_{0,1,1}$", r"$Dz_{1,1,1}$"],
            [r"$\pi_{2;0,0,1,1}$", r"$\pi_{2;0,1,0,1}$", r"$\pi_{2;1,1,1,1}$"]
        ],
        plot_vcs=False,
        fig_size=(8, 3),
        show=False,
    )
    fig.savefig(args.ld_fig, dpi=600)
    plt.close(fig)

if __name__ == "__main__":
    main()

