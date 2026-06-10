"""
Code to generate PCA decomposition.
usage:
    python pca_decomposition.py <callset.h5> <outfile.csv>

NOTES:
    - I use the fast PCA algorithm
"""

import sys

import allel
import h5py
import pandas as pd

print(sys.argv)
callset_fn, outfile = sys.argv[1:]

callset = h5py.File(callset_fn, mode="r")
# get a list of sample names
sample_names = callset["samples"][:].astype(str)

gno = allel.GenotypeChunkedArray(callset["calldata"]["GT"])
allel_counts = gno.count_alleles()[:]

# we remove singletons and multiallelics SNPs.
# Singletons are not informative for PCA,
# and the analysis is simpler if we restrict to biallelic SNPs.

flt = (allel_counts.max_allele() == 1) & (allel_counts[:, :2].min(axis=1) > 1)
gf = gno.compress(flt, axis=0)

# Finally, transform the genotype data into a 2-dimensional matrix
# where each cell has the number of non-reference alleles per call.
# This is what we’ll use as the input to PCA.

gn = gf.to_n_alt()

# Perform PCA without LD pruning

n_components = 20
coords, model = allel.randomized_pca(gn, n_components=n_components, scaler="patterson")

# Print explained variance ratio
print("\n=== Varianza explicada por componente ===")
cumsum_var = 0
for i, var in enumerate(model.explained_variance_ratio_, 1):
    cumsum_var += var
    print(f"PC_{i}: {var*100:.2f}% (acumulada: {cumsum_var*100:.2f}%)")

# put the results in pandas data frame

colnames = [f"PC_{x+1}" for x in range(n_components)]
pca_data = pd.DataFrame(coords, columns=colnames)
pca_data["sample_name"] = sample_names

pca_data.to_csv(outfile, index=False)
