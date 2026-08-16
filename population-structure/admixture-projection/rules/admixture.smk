rule admixture_panel:
    """
    Fit the panel with plain unsupervised ADMIXTURE: learn K ancestral
    clusters (P) and the panel's own ancestry proportions (Q) from the
    reference samples, with no population labels used.

    ADMIXTURE always writes its output into the process's current working
    directory, named <basename-of-input>.<K>.{P,Q} (the input's directory
    is stripped) -- so it lands in the Snakefile's directory, and we then
    move it into RESDIR.
    """
    input:
        bed = f"{SCRATCH}/plink/panel.bed",
        aux = multiext(f"{SCRATCH}/plink/panel", ".bim", ".fam"),
    output:
        p = f"{RESDIR}/panel/panel.{{k}}.P",
        q = f"{RESDIR}/panel/panel.{{k}}.Q",
    log:
        f"{RESDIR}/panel/panel.{{k}}.log",
    params:
        k = "{k}",
        resdir = f"{RESDIR}/panel",
        cv_flag = "--cv" if ADXCV else "",
    threads: ADXCORES
    resources:
        mem_mb = 8000,
    shell:
        """
        admixture -j{threads} {params.cv_flag} \
            {input.bed} {params.k} | tee {log}
        mv panel.{params.k}.P panel.{params.k}.Q {params.resdir}/
        """


rule prepare_projection_input:
    """
    Take the panel's learned (fixed) allele frequencies and stage them as
    target.K.P.in -- same convention as `cp reference.K.P study.K.P.in` in
    the ADMIXTURE manual's projection-analysis recipe.
    """
    input:
        p = f"{RESDIR}/panel/panel.{{k}}.P",
        target = multiext(f"{SCRATCH}/plink/target", ".bed", ".bim", ".fam"),
    output:
        temp(f"target.{{k}}.P.in"),
    shell:
        "cp {input.p} {output}"


rule admixture_projection:
    """
    Project the target (query) individuals onto the panel's fixed P
    matrix: no new ancestral clusters are learned, only each target
    individual's Q is estimated against the panel's frequencies.

    The `-P` flag is what makes this a projection run -- it tells
    ADMIXTURE to load {input.pin} (it does NOT auto-detect that file by
    name alone) and hold P fixed instead of estimating it. Confirmed by
    the tool's own log line when {input.pin} is actually read:
    "Read P input from target.<k>.P.in" / "P parameters will be fixed at
    initial values." Without `-P`, ADMIXTURE ignores the .P.in file
    entirely and estimates a fresh, independent P for the target -- i.e.
    plain unsupervised ADMIXTURE on the target alone, not a projection.
    """
    input:
        bed = f"{SCRATCH}/plink/target.bed",
        aux = multiext(f"{SCRATCH}/plink/target", ".bim", ".fam"),
        pin = f"target.{{k}}.P.in",  # consumed by `-P` below via ADMIXTURE's <basename>.<K>.P.in filename convention; temp() -- Snakemake deletes it once this rule is done
    output:
        q = f"{RESDIR}/target/target.{{k}}.Q",
    log:
        f"{RESDIR}/target/target.{{k}}.log",
    params:
        k = "{k}",
        resdir = f"{RESDIR}/target",
    threads: ADXCORES
    resources:
        mem_mb = 8000,
    shell:
        """
        test -f {input.pin}  # {input.pin} isn't passed on the command line -- ADMIXTURE finds it by name; fail loudly if it's missing
        admixture -j{threads} -P {input.bed} {params.k} | tee {log}
        grep -q "Read P input from {input.pin}" {log}  # sanity check: -P actually fixed P to the panel's, didn't silently re-estimate it
        mv target.{params.k}.Q {params.resdir}/
        rm -f target.{params.k}.P
        """
