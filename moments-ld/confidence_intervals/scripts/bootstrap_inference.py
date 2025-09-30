import moments
import numpy as np
import demes
import glob
import os
import re
import pickle

def load_region_stats(pkl_files):
    region_stats = {}
    for file_path in pkl_files:
        match = re.search(r"ld_stats_chunk_(\d+)\.pkl", os.path.basename(file_path))
        if match:
            idx = int(match.group(1))
            with open(file_path, "rb") as f:
                region_stats[idx] = pickle.load(f)
    return region_stats

# with ld stats data
input_dir = '/data/tmp/smedina/250529-ThreeAcestriesFinal/ld_stats'
pkl_files = sorted(glob.glob(os.path.join(input_dir, "ld_stats_chunk_*.pkl")))

# I use this data to infer parameters
region_stats = load_region_stats(pkl_files)
mv = moments.LD.Parsing.bootstrap_data(region_stats)

norm_idx = 0

bootstrap_set = moments.LD.Parsing.get_bootstrap_sets( region_stats,
    num_bootstraps=1, normalization=norm_idx)

demes_graph = '/home/smedina/treesdemography/inference-moments-ld/models/250920-ThreeAcestriesFinal/results/optimization/noconstrain_top1.yaml'
params = '/home/smedina/treesdemography/inference-moments-ld/models/250920-ThreeAcestriesFinal/demes/params_noconstrain.yaml'
output_model = 'test.yaml'

# === Fixed recombination bins ===
r_bins = np.logspace(-6, -3, 15)


means, varcovs = moments.LD.Inference.remove_normalized_data(
        mv["means"], # here we use the bootstrap data
        mv["varcovs"],
        normalization=0,
        num_pops=len(mv["pops"])
    )

result = moments.Demes.Inference.optimize_LD(
        deme_graph=demes_graph,
        inference_options=params,
        rs=r_bins,
        means=bootstrap_set[0],
        varcovs=varcovs,
        pop_ids=mv["pops"],
        normalization=mv["pops"][0],
        output=output_model,
        verbose=100,
        perturb=0,
        log=True,
        maxiter=10000,
        overwrite=True,
		method='lbfgsb'
    )

# === Save results ===
param_names, optimal_values, log_likelihood = result

results_df = pd.DataFrame({
    "parameter": param_names + ["log_likelihood"],
    "value": list(optimal_values) + [log_likelihood]
})

results_df.to_csv(args.output_csv, index=False)

print("Inference complete.")
print("Log-likelihood:", log_likelihood)
print(results_df)

