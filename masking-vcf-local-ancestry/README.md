# Masking a VCF with Local Ancestry

### What is masking?

Gnomix generates both a VCF file and an MSP file. The [MSP
file](https://github.com/AI-sandbox/gnomix#output) contains local ancestry
segment information. This pipeline masks alleles that fall within specific
ancestry segments by encoding them as missing data *(".|1")*. As a result, the
remaining non-missing alleles correspond exclusively to the ancestry of
interest.
