# SINGER pipeline


Here, we run SINGER:

First we generate the necessary data [here](generate-data/README.md).

Then we run Nate's SINGER pipeline:

```bash
git clone https://github.com/nspope/singer-snakemake.git
cd singer-snakemake/
snakemake --cores=20 --configfile=../example_config.yaml
# singer result
mv results/ ~/results/MxGentreesDemography/241111-SINGER-output-freeze1
```


