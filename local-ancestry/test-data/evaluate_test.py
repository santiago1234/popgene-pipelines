"""
Compare gnomix predictions (.msp) on the simulated chr22 against the true local
ancestry written by simulate_test_data.py.

Reports bp-weighted haplotype accuracy, phase-invariant diploid accuracy (gnomix
re-phases the query when phase=True, so haplotypes 0/1 can be swapped), global
ancestry per ancestry, and a window-level confusion matrix.

    python test-data/evaluate_test.py \
        ~/scratch/local-ancestry-test/results/query_results_chr22.msp \
        test-data/data/truth_local_ancestry.tsv
"""
import sys

import numpy as np
import pandas as pd

msp_f, truth_f = sys.argv[1:3]
truth = pd.read_csv(truth_f, sep="\t")
codes = dict(kv.split("=") for kv in open(msp_f).readline().split(":")[1].split())
inv = {int(v): k for k, v in codes.items()}
msp = pd.read_csv(msp_f, sep="\t", skiprows=1)
mid = ((msp.spos + msp.epos) // 2).values
w = (msp.epos - msp.spos).values.astype(float)

def truth_at(sample, hap):
    t = truth[(truth["sample"] == sample) & (truth.haplotype == hap)]
    idx = np.searchsorted(t.epos.values, mid)
    return t.ancestry.values[np.clip(idx, 0, len(t) - 1)]

samples = sorted({c.rsplit(".", 1)[0] for c in msp.columns[6:]})
hap_acc, dip_acc, rows = [], [], []
pred_all, true_all = [], []
for s in samples:
    p = [np.vectorize(inv.get)(msp[f"{s}.{h}"].values) for h in (0, 1)]
    t = [truth_at(s, h) for h in (0, 1)]
    hap_acc += [np.average(p[h] == t[h], weights=w) for h in (0, 1)]
    # phase-invariant: unordered pair of ancestries per window
    dip_ok = ((p[0] == t[0]) & (p[1] == t[1])) | ((p[0] == t[1]) & (p[1] == t[0]))
    dip_acc.append(np.average(dip_ok, weights=w))
    for name, arr in (("pred", p), ("true", t)):
        for anc in ["IBS", "CHB", "YRI", "MXB"]:
            rows.append({"sample": s, "kind": name, "anc": anc,
                         "prop": (np.average(arr[0] == anc, weights=w) + np.average(arr[1] == anc, weights=w)) / 2})
    pred_all += list(p[0]) + list(p[1]); true_all += list(t[0]) + list(t[1])

print(f"windows: {len(msp)}, MXL individuals: {len(samples)}")
print(f"haplotype accuracy (bp-weighted): mean {np.mean(hap_acc):.3f}  min {np.min(hap_acc):.3f}")
print(f"diploid accuracy (phase-invariant): mean {np.mean(dip_acc):.3f}  min {np.min(dip_acc):.3f}")
g = pd.DataFrame(rows).pivot_table(index=["sample", "anc"], columns="kind", values="prop").reset_index()
print("\nglobal ancestry, mean over MXL (true vs pred) and per-individual correlation:")
for anc, d in g.groupby("anc"):
    r = np.corrcoef(d.true, d.pred)[0, 1] if d.true.std() > 0 else float("nan")
    print(f"  {anc}: true {d.true.mean():.3f}  pred {d.pred.mean():.3f}  r={r:.3f}  max|err|={np.abs(d.true-d.pred).max():.3f}")
print("\nconfusion (rows=true, cols=pred, window counts):")
print(pd.crosstab(pd.Series(true_all, name="true"), pd.Series(pred_all, name="pred")))
