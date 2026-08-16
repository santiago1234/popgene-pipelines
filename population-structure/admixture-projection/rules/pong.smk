rule pong_combined_q:
    """
    pong wants one Q file per run with every individual in a fixed order
    shared across all K's. Concatenate panel.K.Q (rows) then target.K.Q
    (rows) -- same order as combined_samples.fam below -- into a single
    per-K Q matrix.
    """
    input:
        panel_q = f"{RESDIR}/panel/panel.{{k}}.Q",
        target_q = f"{RESDIR}/target/target.{{k}}.Q",
    output:
        f"{RESDIR}/pong/combined.{{k}}.Q",
    shell:
        "cat {input.panel_q} {input.target_q} > {output}"


rule pong_combined_samples:
    """
    Sample order matching pong_combined_q above (panel rows, then target
    rows) -- plink .fam format, which is exactly what pong's ind2pop.py
    expects for `sample_order`.
    """
    input:
        panel_fam = f"{SCRATCH}/plink/panel.fam",
        target_fam = f"{SCRATCH}/plink/target.fam",
    output:
        f"{RESDIR}/pong/combined_samples.fam",
    shell:
        "cat {input.panel_fam} {input.target_fam} > {output}"


rule pong_popinfo:
    """
    admixture-visualization's ind2pop.py reads popinfo as CSV
    (pandas.read_csv default) -- reformat our tab-separated
    sample_metadata into a comma-separated copy. Assumes no field
    contains a literal comma (true for our sample_id/population/group
    values) -- a straight tab->comma swap is enough, no CSV quoting needed.
    """
    input:
        SAMPLE_METADATA,
    output:
        f"{RESDIR}/pong/popinfo.csv",
    shell:
        "tr '\t' ',' < {input} > {output}"
