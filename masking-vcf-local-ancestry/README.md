# Masking a VCF with Local Ancestry

### What is masking?

Gnomix generates both a VCF file and an MSP file. The [MSP
file](https://github.com/AI-sandbox/gnomix#output) contains local ancestry
segment information. This pipeline masks alleles that fall within specific
ancestry segments by encoding them as missing data `(".|1")`. As a result, the
remaining non-missing alleles correspond exclusively to the ancestry of
interest.

```bash
conda activate mask-vcf-env
```

Next modify the [config file](config.yaml) for your data.

### Testing

Once the pipeline has run you can run a test.


```bash
msp_file="/data/data_vault/smedina/results/MxGentreesDemography/250210-LocalAncestryFreeze3/query_results_chr22.msp"
masked_vcf="/data/data_vault/smedina/results/MxGentreesDemography/250228-MaskedVCFs/masked_chr22.vcf.gz"
ancestry=0
iterations=10000
python test/test.py $masked_vcf $msp_file  $ancestry $iterations
```

### Notes

Since Gnomix is run with re-phasing, ensure that you mask the rephased query
VCF—not the original input VCF. If you did not use the rephase option, mask the
original query VCF instead.
