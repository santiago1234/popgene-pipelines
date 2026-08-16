"""
Merge panel + target Q matrices with sample metadata into one long table,
and draw a stacked-bar ancestry plot for a quick visual sanity check.

Usage:
    python merge_and_plot.py \
        --panel-fam scratch/plink/panel.fam --panel-q results/panel/panel.4.Q \
        --target-fam scratch/plink/target.fam --target-q results/target/target.4.Q \
        --meta test-data/sample_metadata.tsv \
        --out-table results/admixture.4.tsv --out-plot results/admixture.4.png
"""
import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd


def load_q(fam_path, q_path, group):
    fam = pd.read_csv(fam_path, sep=r"\s+", header=None, names=["fid", "iid", "pat", "mat", "sex", "phe"])
    q = pd.read_csv(q_path, sep=r"\s+", header=None)
    q.columns = [f"anc{i}" for i in range(q.shape[1])]
    q.insert(0, "sample_id", fam["iid"].values)
    q.insert(1, "group", group)
    return q


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--panel-fam", required=True)
    ap.add_argument("--panel-q", required=True)
    ap.add_argument("--target-fam", required=True)
    ap.add_argument("--target-q", required=True)
    ap.add_argument("--meta", required=True)
    ap.add_argument("--out-table", required=True)
    ap.add_argument("--out-plot", required=True)
    args = ap.parse_args()

    q = pd.concat(
        [
            load_q(args.panel_fam, args.panel_q, "panel"),
            load_q(args.target_fam, args.target_q, "target"),
        ],
        ignore_index=True,
    )

    meta = pd.read_csv(args.meta, sep="\t")[["sample_id", "population"]]
    q = q.merge(meta, on="sample_id", how="left")

    anc_cols = [c for c in q.columns if c.startswith("anc")]
    q = q.sort_values(["group", "population", "sample_id"]).reset_index(drop=True)
    q.to_csv(args.out_table, sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(0.15 * len(q) + 2, 4))
    bottom = pd.Series(0.0, index=q.index)
    for col in anc_cols:
        ax.bar(range(len(q)), q[col], bottom=bottom, width=1.0, label=col)
        bottom += q[col]

    # population group boundaries as vertical lines + xtick labels
    boundaries = q.groupby(["group", "population"], sort=False).size().cumsum()
    for b in boundaries[:-1]:
        ax.axvline(b - 0.5, color="white", linewidth=1)
    centers = boundaries - boundaries.diff().fillna(boundaries.iloc[0]) / 2
    ax.set_xticks(centers.values)
    ax.set_xticklabels([f"{p}\n({g})" for g, p in boundaries.index], rotation=90, fontsize=7)

    ax.set_xlim(-0.5, len(q) - 0.5)
    ax.set_ylim(0, 1)
    ax.set_ylabel("ancestry proportion")
    ax.legend(bbox_to_anchor=(1.01, 1), loc="upper left", fontsize=8)
    fig.tight_layout()
    fig.savefig(args.out_plot, dpi=150)
    print(f"[ok] wrote {args.out_table} and {args.out_plot}")


if __name__ == "__main__":
    main()
