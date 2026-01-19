# Data preprocessing for running SINGER


## Pipeline input


See the example [config.yaml](config.yaml) file.

The following inputs are required:

- List of samples in txt
- A popinfo file, csv,  with the following required columns in that order:
    * `name`: sample id
    * `population`: population
    * `group` a groupd to compute the coalescence rates, I suggest to use continental grouping.

See the example [popinfo file](data/chr22.meta.csv)



## Polarize VCF for ancestral allele

- The script [scripts/highconf_sites_ancestral.py] will filter those sites in the VCF where the ancestral allele is known with high confidence.
- Then I use `bcftools norm` to make the REF allele match the ancestral genome.
- **Update**: This part is no longer needed, as the new SINGER pipeline handles this by passing the ancestral genome.

## Obtain mask and genetic map

- I use the the strict genome mask from the [1TGP](http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/working/20160622_genome_mask_GRCh38/) to get the accessible regions of the genome.
- The genetic map was obtained from [here](https://github.com/odelaneau/shapeit4/tree/master/maps)

**NOTES:**

- See the config where some inputs files are defines.

```bash
snakemake -c10 all
```

## Runs

```bash
# run on 26-01-19
snakemake --configfile /home/smedina/treesdemography/data/generated/250526-SINGERRUN-MX/config-generatedate.yaml  -c50 all
# run on larger sample size 430 on freeze 1
snakemake --configfile configs/241203-config.yaml -c10 all
```
