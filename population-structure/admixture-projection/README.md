# admixture-projection

ADMIXTURE projection analysis (manual section 2.14), run in two stages
instead of one pooled unsupervised run:

1. **Panel**: fit plain *unsupervised* ADMIXTURE on a reference panel
   (e.g. 1000 Genomes / HapMap-style reference populations) to learn K
   ancestral clusters -- the allele-frequency matrix `P` and the panel's
   own `Q`. No population labels are used at this stage.
2. **Projection**: project a separate TARGET (study/query) set onto that
   fixed `P` (`admixture -P`) -- only `Q` is estimated for the target,
   `P` is held fixed to what the panel learned. Cheap, and the standard
   way to place new samples onto population structure learned from a
   large reference panel without rerunning ADMIXTURE on everything.

Panel and target must share the *exact* same SNP set/order (the manual's
`diff -s reference.bim study.bim` check). This pipeline guarantees that by
construction: both are `plink --keep` subsets of one jointly-filtered
`full` bed file (`rules/prepare.smk`), so splitting by sample never
touches the site list.

Real data arrives split by chromosome, same as the parent
`population-structure` pipeline this one is derived from: `vcf` in the
config is a `{chrn}` template. Real VCFs often also carry extra
individuals beyond the ones being analyzed, so the first step pulls the
actual analysis sample list (panel + target union) from
`sample_metadata`, and every downstream `bcftools` call subsets to it
(`--force-samples -S`). Per chromosome: subset samples + MAC/biallelic
filter (`filter_vcf_chr`) -> optional random SNP subsampling
(`sample_snps_chr`, for large panels/marker sets -- `snp_frac` in the
config, default 0.5) -> LD-prune (`prune_vcf_chr`). The per-chromosome
results are then `bcftools concat`-ed into one genome-wide VCF
(`concat_vcf`) *before* the panel/target split -- so the "identical SNP
set" guarantee above holds genome-wide, not just per chromosome.

## Layout

```
Snakefile                    # rule all / plot_k / pong_inputs, includes rules below
rules/prepare.smk            # vcf{chrn} -> analysis_samples -> filter/sample_snps/prune per chrom -> concat -> full.bed -> panel.bed / target.bed
rules/admixture.smk          # admixture_panel -> prepare_projection_input -> admixture_projection
rules/pong.smk               # combined panel+target Q/fam/popinfo, one per K, for pong (see below)
scripts/merge_and_plot.py    # merges panel+target Q with sample_metadata, draws a stacked bar plot
configfiles/config-test.yaml # default config, points at the toy test-data
profiles/slurm/config.yaml   # Snakemake workflow profile for submitting to SLURM (see below)
test-data/
  m6-All-admixture.yml       # demes model (santiago1234/mxb-genomes, m6-All-admixture)
  simulate_test_data.py      # msprime simulation under that model -> toy per-chromosome VCFs
  simulated_chr{1,2}.vcf.gz  # generated (gitignored, deterministic w/ seed=42)
  sample_metadata.tsv        # generated: sample_id, population, group (panel|target)
  truth_admixture_proportions.tsv  # generated: nominal founding ancestry proportions
```

## Test data

`test-data/simulate_test_data.py` simulates under the mxb-genomes
`m6-All-admixture` demography: 4 reference populations (YRI, IBS, CHB, MXB)
and 4 admixed Latin American populations (MXL, CLM, PEL, PUR) formed by
migration pulses from the references. Reference populations become the
PANEL (known labels), admixed populations become the TARGET to project.
Each chromosome (`--n-chroms`, default 2) is its own independent
coalescent simulation over the same individuals, written to
`simulated_chr{n}.vcf.gz` -- so the pipeline's per-chromosome
preprocessing + concat step (see above) is exercised for real, not just on
paper. `truth_admixture_proportions.tsv` has each admixed population's
nominal founding ancestry proportions straight from the model -- a rough
sanity check for projected `Q`, not an exact target (later migration
pulses/continuous migration shift realized ancestry away from the founding
proportions -- see the caveat in the script's docstring).

Regenerate (needs msprime + demes + pandas -- all in `environment.yml`, see
below):

```bash
conda run -n admixture-projection python test-data/simulate_test_data.py --outdir test-data
```

Bump `SEQ_LENGTH` in that script if projected ancestry looks muddled
between MXB and CHB (they're on a moderately recent branch in this model,
~1100 generations apart, and with only ~20 Mb of toy sequence there may not
be enough drift/SNPs to fully separate them -- more sequence gives ADMIXTURE
more signal).

## Running

`environment.yml` pins everything this pipeline needs (`snakemake`,
`bcftools`, `plink=1.9`, `admixture`, `pandas`/`matplotlib` for
`scripts/merge_and_plot.py`, and `msprime`/`demes` to regenerate the toy
test data) -- self-contained, doesn't depend on this machine's
`module load` / `moments-ld` env setup:

```bash
conda env create -f environment.yml
conda activate admixture-projection

snakemake -n                              # dry run
snakemake --cores 40                      # full run, all K in configfiles/config-test.yaml
snakemake --cores 10 results/admixture.4.png   # just K=4
```

(Pin `bcftools>=1.20` matters: an unpinned `bcftools` on this conda config
resolved to a very old bioconda build (1.6) that's missing
`libcrypto.so.1.0.0` on this system and fails to even start.)

`--cores` is Snakemake's *total* core budget, not per-job -- each
`admixture_panel`/`admixture_projection` job asks for `admixture_cores`
threads (config, default 10), so give `--cores` enough headroom for the
parallelism you want (e.g. `--cores 40` to actually run 4 K's at 10
threads each simultaneously); `--cores 10` caps it to one K at a time.

Outputs land in `results/panel/`, `results/target/`, and
`results/admixture.{k}.{tsv,png}` (long-format table + stacked bar plot
across panel + target individuals).

## Running on SLURM

Uses [snakemake-executor-plugin-slurm](https://github.com/snakemake/snakemake-executor-plugin-slurm)
(Snakemake >=8 style -- not the old `--cluster "sbatch ..."` flag), via
the workflow profile at `profiles/slurm/config.yaml`:

```yaml
executor: slurm
jobs: 20                        # max concurrent SLURM jobs
slurm-status-command: squeue    # only needed if the cluster has no slurmdbd (sacct unusable)

default-resources:
  slurm_partition: heavy
  mem_mb: 4000
  runtime: 60                   # minutes
```

```bash
conda activate admixture-projection   # environment.yml already includes snakemake-executor-plugin-slurm
snakemake --workflow-profile profiles/slurm --cores 40
```

Each rule is submitted as its own SLURM job (`--jobs` caps how many run at
once); `admixture_panel`/`admixture_projection` pick up their
`threads`/`mem_mb` from the rule itself (see `rules/admixture.smk`),
everything else falls back to `default-resources` above. Tested end to
end on the toy data against this repo's own cluster (partition `heavy`,
single node, no slurmdbd -- hence `slurm-status-command: squeue`): all 29
jobs (`analysis_samples` through `plot_k`, K=3-6) completed successfully,
and every `results/target/*.log` confirmed the real projection ran
(`Read P input from target.<k>.P.in`). Adjust `slurm_partition` /
`slurm-status-command` in the profile for your own cluster.

## Visualizing with pong

`rules/pong.smk` (included by the main Snakefile) builds inputs for
[pong](https://github.com/ramachandran-lab/pong) -- panel + target
individuals concatenated into one Q matrix per K, in a fixed sample order
shared across all K's:

```bash
snakemake --cores 40 pong_inputs
```

This writes `results/pong/combined.{k}.Q` (for every K in `Ks`),
`results/pong/combined_samples.fam` (the shared sample order), and
`results/pong/popinfo.csv` (comma-separated copy of `sample_metadata.tsv`,
since `../../admixture-visualization/ind2pop.py` expects CSV).

From there, hand off to the sibling `admixture-visualization` pipeline
(needs its own `admixtureviz` conda env: `conda env create -f
../../admixture-visualization/admixtureviz_env.yml`) to build pong's
`file_map.txt` / `ind2pop.txt` / `pop_order.txt`, then launch pong itself:

```bash
cd results/pong
cp ../../../../admixture-visualization/{ind2pop.py,make-pong-file-map.py} .   # its Snakefile shells out to these by bare filename
conda run -n admixtureviz snakemake -s ../../../../admixture-visualization/Snakefile \
    --configfile=config.yaml -c1 all

conda run -n admixtureviz pong -m file_map.txt -i ind2pop.txt -n pop_order.txt \
    -o pong_output -f -p 4000
```

`results/pong/config.yaml` already points at the generated Q/fam/popinfo
files (`covariate: population`, `sample_id_col: sample_id`). Open
`http://localhost:4000` (pong serves its own D3.js visualization, nothing
to screenshot server-side) -- it renders all 4 K's, colored by population,
in the fixed order from `pop_order.txt` (panel populations first, then the
projected target populations).

## Using real data

Swap `vcf`, `chrom`, and `sample_metadata` in `configfiles/config-test.yaml`:
`vcf` is a per-chromosome path template (e.g.
`'../../data/raw/.../mex-per_chr{chrn}.vcf.gz'`, same convention as the
parent `population-structure` pipeline) and `chrom` lists the chromosomes
to concatenate. `sample_metadata` just needs `sample_id`, `population`,
`group` columns (`group` is `panel` or `target`; `population` is only used
for plot labels, not by ADMIXTURE itself -- the panel run is unsupervised).
