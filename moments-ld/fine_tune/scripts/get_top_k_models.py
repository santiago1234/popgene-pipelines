#!/usr/bin/env python3

import pandas as pd
import sys

# Usage:
# python get_top_k_models.py file1.csv file2.csv ... K
# Prints the top K CSV file paths based on lowest negative log-likelihood

param_files = sys.argv[1:-1]
top_k = int(sys.argv[-1])

def get_score(file):
    try:
        df = pd.read_csv(file)
        score = df.loc[df['parameter'] == 'log_likelihood', 'value'].iloc[0]
        return score
    except Exception as e:
        print(f"Error reading {file}: {e}", file=sys.stderr)
        return float('inf')

# Collect scores for each file
scored = [(f, get_score(f)) for f in param_files]

# Sort by score (lower is better)
scored = sorted(scored, key=lambda x: x[1])

# Print the top K file paths (CSV files)
for f, _ in scored[:top_k]:
    print(f)

