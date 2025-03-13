"""
samples to include in the QC analysis
"""
import pandas as pd

meta = pd.read_csv('../../data/resources/24-10-08-MetadataFreeze2/meta-freeze2-tmp.csv')

# reference samples
eur = ['GBR', 'CEU', 'IBS']
afr = ['Yoruba', 'MKK']
eas = ['Japanese', 'Chinese']


americas = meta[meta.Region == 'America']

references = meta[meta.Ethnicity.isin(eur + afr + eas)]

analysis_samples = pd.concat([references, americas])

analysis_samples['Genome Asia ID'].to_csv('test-data/analysis_samples.txt', header=None, index=False)

