## Local Ancestry Pipeline with Gnomix 

To run this pipeline activate the conda env.

```bash
conda activate gnomix
```

The pipelines parameter are in the [config file](config/config.yaml)

## NOTES

- `2025-02-25 18:01`  I got the following error for large chromosomes (1-2):

    ```bash
	ual 1072/1077^MPhasing individual 1073/1077^MPhasing individual 1074/1077^MPhasing individual 1075/1077^MPhasing individual 1076/1077^MPhasing individual 1077/1077
Writing phased SNPs to disk...
/data/users/smedina/proyectos/popgene-pipelines/local-ancestry/bin/gnomix/src/utils.py:313: PerformanceWarning: DataFrame is highly fragmented.  This is usually the result of calling `frame.insert` many times, which has poor performance.  Consider joining all columns at once using pd.concat(axis=1) instead.  To get a de-fragmented frame, use `newframe = frame.copy()`
  df[data_samples[i]] = genotype_person
Error.  nthreads cannot be larger than environment variable "NUMEXPR_MAX_THREADS" (64)Error.  nthreads cannot be larger than environment variable "NUMEXPR_MAX_THREADS" (64)Error.  nthreads cannot be larger than environment variable "NUMEXPR_MAX_THREADS" (64)Error.  nthreads cannot be larger than environment variable "NUMEXPR_MAX_THREADS" (64)Error.  nthreads cannot be larger than environment variable "NUMEXPR_MAX_THREADS" (64)Error.  nthreads cannot be larger than environment variable "NUMEXPR_MAX_THREADS" (64)Error.  nthreads cannot be larger than environment varia
ble "NUMEXPR_MAX_THREADS" (64)Error.  nthreads cannot be larger than environment variable "NUMEXPR_MAX_THREADS" (64)Error.  nthreads cannot be larger than environment variable "NUMEXPR_MAX_THREADS" (64)Error.  nthreads cannot be larger than environment variable "NUMEXPR_MAX_THREADS" (64)Traceback (most recent call last):
  File "bin/gnomix/gnomix.py", line 413, in <module>
    verbose=True)
  File "bin/gnomix/gnomix.py", line 72, in run_inference
    y_proba_query = model.predict_proba(X_query_phased)
  File "/data/users/smedina/proyectos/popgene-pipelines/local-ancestry/bin/gnomix/src/model.py", line 177, in predict_proba
    B = self.base.predict_proba(X)
  File "/data/users/smedina/proyectos/popgene-pipelines/local-ancestry/bin/gnomix/src/Base/base.py", line 139, in predict_proba
    return self.predict_proba_vectorized(X)
  File "/data/users/smedina/proyectos/popgene-pipelines/local-ancestry/bin/gnomix/src/Base/base.py", line 172, in predict_proba_vectorized
    B = np.array(pool.starmap(self.predict_proba_base_model, base_args))
  File "/data/users/smedina/miniforge3/envs/gnomix/lib/python3.7/multiprocessing/pool.py", line 276, in starmap
    return self._map_async(func, iterable, starmapstar, chunksize).get()
  File "/data/users/smedina/miniforge3/envs/gnomix/lib/python3.7/multiprocessing/pool.py", line 657, in get
    raise self._value
  File "/data/users/smedina/miniforge3/envs/gnomix/lib/python3.7/multiprocessing/pool.py", line 431, in _handle_tasks
    put(task)
  File "/data/users/smedina/miniforge3/envs/gnomix/lib/python3.7/multiprocessing/connection.py", line 206, in send
    self._send_bytes(_ForkingPickler.dumps(obj))
  File "/data/users/smedina/miniforge3/envs/gnomix/lib/python3.7/multiprocessing/connection.py", line 393, in _send_bytes
    header = struct.pack("!i", n)
struct.error: 'i' format requires -2147483648 <= number <= 2147483647
    ```
	
	A solution is just to simply increase the number of cores, that seems to
solve the problem, I was using 10 to 30 for example.
- `2025-02-15 01:16` the config file for gnomix should be in this direcoty if
  not then sing a pretrained model does not work. This is just in the case that
  i make batches of the query data, but see the note above.
