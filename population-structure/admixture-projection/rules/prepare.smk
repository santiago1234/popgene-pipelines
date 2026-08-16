rule analysis_samples:
    """
    Real VCFs often carry extra individuals beyond the ones being
    analyzed (other projects, unrelated samples in a joint call). Pull
    the list to actually keep -- the union of panel + target -- straight
    from SAMPLE_METADATA, so it's the single source of truth for who's in
    the analysis.
    """
    input:
        meta = SAMPLE_METADATA,
    output:
        f"{SCRATCH}/vcfs/analysis_samples.txt",
    shell:
        "tail -n +2 {input.meta} | cut -f1 > {output}"


rule filter_vcf_chr:
    """
    Real data arrives split by chromosome (VCF is a `{chrn}` template, see
    config). Subset to the analysis samples + MAC/biallelic-SNP filter,
    per chromosome. LD-pruning happens later (prune_vcf_chr), after
    random SNP subsampling below -- so on a large panel/marker set you're
    not LD-pruning (which is O(markers^2)-ish) over the full site list.
    """
    input:
        vcf = VCF,
        samples = f"{SCRATCH}/vcfs/analysis_samples.txt",
    output:
        f"{SCRATCH}/vcfs/filtered_chr{{chrn}}.vcf.gz",
    params:
        mac = MAC,
    shell:
        """
        bcftools view --force-samples -S {input.samples} \
            -c{params.mac} -m2 -M2 -v snps {input.vcf} \
            -Oz -o {output}
        """


rule sample_snps_chr:
    """
    Random SNP subsampling for working with a reduced marker set (large
    panels / dense marker sets can make LD-pruning + ADMIXTURE slow).
    `snp_frac=1.0` (config default) keeps every site -- i.e. disabled.
    """
    input:
        vcf = f"{SCRATCH}/vcfs/filtered_chr{{chrn}}.vcf.gz",
    output:
        f"{SCRATCH}/vcfs/snplist_chr{{chrn}}.txt",
    params:
        frac = SNPFRAC,
        seed = SNPSEED,
    shell:
        """
        bcftools query -f '%CHROM\t%POS\n' {input.vcf} \
            | awk -v seed={params.seed} -v frac={params.frac} \
                'BEGIN {{srand(seed)}} rand() < frac {{print}}' \
            > {output}
        """


rule prune_vcf_chr:
    """
    Restrict to the (possibly subsampled) SNP list, then LD-prune.
    """
    input:
        vcf = f"{SCRATCH}/vcfs/filtered_chr{{chrn}}.vcf.gz",
        snplist = f"{SCRATCH}/vcfs/snplist_chr{{chrn}}.txt",
    output:
        vcf = f"{SCRATCH}/vcfs/preprocc_chr{{chrn}}.vcf.gz",
        tbi = f"{SCRATCH}/vcfs/preprocc_chr{{chrn}}.vcf.gz.tbi",
    params:
        ld = LD,
    shell:
        """
        bcftools view -T {input.snplist} {input.vcf} \
            | bcftools +prune -m {params.ld} -f MAX_R2 -Oz -o {output.vcf}
        bcftools index -t {output.vcf}
        """


rule concat_vcf:
    """
    Merge the per-chromosome, already-filtered VCFs into one genome-wide
    VCF -- this is what panel.bed/target.bed both get split from, so they
    end up with the identical SNP set/order that ADMIXTURE projection
    requires.
    """
    input:
        expand(f"{SCRATCH}/vcfs/preprocc_chr{{chrn}}.vcf.gz", chrn=CHROMS),
    output:
        f"{SCRATCH}/vcfs/preprocc.vcf.gz",
    shell:
        "bcftools concat {input} -Oz -o {output}"


rule vcf2plink_full:
    """
    All samples (panel + target), same SNP set/order for everyone.
    This is what makes ADMIXTURE projection valid later: panel.bed and
    target.bed are just row-subsets of this same file, so their .bim
    (SNP set, order, alleles) is guaranteed identical.
    """
    input:
        f"{SCRATCH}/vcfs/preprocc.vcf.gz",
    output:
        multiext(f"{SCRATCH}/plink/full", ".fam", ".bed", ".bim", ".log", ".nosex"),
    params:
        out = f"{SCRATCH}/plink/full",
    shell:
        """
        plink --vcf {input} \
            --const-fid \
            --keep-allele-order \
            --vcf-half-call m \
            --make-bed --out {params.out}
        """


rule sample_lists:
    """
    Split SAMPLE_METADATA into panel/target keep-lists (FID IID, matches
    --const-fid) for plink --keep. Assumes the sample_id/population/group
    column order from the header (same assumption as analysis_samples).
    """
    input:
        meta = SAMPLE_METADATA,
    output:
        panel = f"{SCRATCH}/plink/panel_keep.txt",
        target = f"{SCRATCH}/plink/target_keep.txt",
    shell:
        """
        tail -n +2 {input.meta} | awk -F'\t' '$3 == "panel" {{print "0\t"$1}}' > {output.panel}
        tail -n +2 {input.meta} | awk -F'\t' '$3 == "target" {{print "0\t"$1}}' > {output.target}
        """


rule split_panel:
    input:
        multiext(f"{SCRATCH}/plink/full", ".fam", ".bed", ".bim", ".log", ".nosex"),
        keep = f"{SCRATCH}/plink/panel_keep.txt",
    output:
        multiext(f"{SCRATCH}/plink/panel", ".fam", ".bed", ".bim", ".log", ".nosex"),
    params:
        infile = f"{SCRATCH}/plink/full",
        out = f"{SCRATCH}/plink/panel",
    shell:
        """
        plink --bfile {params.infile} --keep {input.keep} --make-bed --out {params.out}
        """


rule split_target:
    input:
        multiext(f"{SCRATCH}/plink/full", ".fam", ".bed", ".bim", ".log", ".nosex"),
        keep = f"{SCRATCH}/plink/target_keep.txt",
    output:
        multiext(f"{SCRATCH}/plink/target", ".fam", ".bed", ".bim", ".log", ".nosex"),
    params:
        infile = f"{SCRATCH}/plink/full",
        out = f"{SCRATCH}/plink/target",
    shell:
        """
        plink --bfile {params.infile} --keep {input.keep} --make-bed --out {params.out}
        """
