## Local Ancestry Pipeline with Gnomix 

A Snakemake pipeline for [Gnomix](https://github.com/AI-sandbox/gnomix)

To run this pipeline activate the conda environment.

```bash
conda activate gnomix
```

The pipelines parameters are in the [config file](config/config.yaml)

Output files will be written to results and scratch directories.

## Local ancestry visualization

Visualizing karyograms with predicted local ancestry.

```bash
# example
Rscript scripts/plot-karyogram.R 4YUC_AT06_S4_0.bed 4YUC_AT06_S4_1.bed
 ```

## NOTES

- `2025-02-25 18:01`  I got the following error for large chromosomes (1-2):

    ```bash
    1072/1077^MPhasing individual 1073/1077^MPhasing individual 1074/1077^MPhasing individual 1075/1077^MPhasing individual 1076/1077^MPhasing individual 1077/1077
    Writing phased SNPs to disk...
    /data/users/smedina/proyectos/popgene-pipelines/local-ancestry/bin/gnomix/src/utils.py:313: PerformanceWarning: DataFrame is highly fragmented.  This is usually the result of calling `frame.insert` many times, which has poor performance.  Consider joining all columns at once using pd.concat(axis=1) instead.  To get a de-fragmented frame, use `newframe = frame.copy()`
      df[data_samples[i]] = genotype_person]]))
    ...
	self._send_bytes(_ForkingPickler.dumps(obj))
  	File "/data/users/smedina/miniforge3/envs/gnomix/lib/python3.7/multiprocessing/connection.py", line 393, in 
    header = struct.pack("!i", n)
	struct.error: 'i' format requires -2147483648 <= number <= 2147483647
    ```
	
	A solution is just to simply increase the number of cores, that seems to
solve the problem, I was using 10 to 30 for example.
- `2025-02-15 01:16` the config file for gnomix should be in this direcoty if
  not then sing a pretrained model does not work. This is just in the case that
  i make batches of the query data, but see the note above.
