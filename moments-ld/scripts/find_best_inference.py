import pandas as pd
import sys

param_files = sys.argv[1:]

def find_best(param_files):
    best_score = float('inf')
    best_file = ''
    for file in param_files:
        df = pd.read_csv(file)
        score = df.loc[df['parameter'] == 'log_likelihood', 'value'].iloc[0]
        if score < best_score:
            best_score = score
            best_file = file
    return best_file

best = find_best(param_files)
print(best)
