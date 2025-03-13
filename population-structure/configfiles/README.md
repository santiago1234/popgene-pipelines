## Admixture americas

Thu Nov 21 06:43:06 PM UTC 2024

Run admixture in the samples from the americas with more than 90% Indigenous
ancestries in the masked data.
Exclude also related samples.

```bash
less ../../../data/generated/24-12-03-PopSubset/sample_subset.csv  |grep America |cut -f1 -d',' >data/2411-samples.txt
```
