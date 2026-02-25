rule coal_model:
    """
    Compute within-population coalescence rates for simulations
    """
    input:
        trees = f"{SCRATCH}/simulations/mdl_{{mdl}}.ts"
    output:
        f"{RESULTS}/coal_rates_model/{{mdl}}_pop_{{population}}.csv"
    params:
        population = "{population}"
    resources:
        mem_mb = 5_000
    log:
        f"{SCRATCH}/logs/coal_model/{{mdl}}_pop_{{population}}.log"
    shell:
        """
        modelcheck-coal-rates {input.trees} \
          -p {params.population} \
          -o {output} > {log} 2>&1
        """


rule crosscoal_model:
    input:
        trees = f"{SCRATCH}/simulations/mdl_{{mdl}}.ts"
    output:
        f"{RESULTS}/rccr_rates_model/{{mdl}}_pair_{{pair}}.csv"
    params:
        pop1 = lambda wc: wc.pair.split("__")[0],
        pop2 = lambda wc: wc.pair.split("__")[1],
    log:
        f"{SCRATCH}/logs/crosscoal_model/{{mdl}}_pair_{{pair}}.log"
    shell:
        """
        modelcheck-coal-rates {input.trees} \
          -p {params.pop1} \
          --pop2 {params.pop2} \
          -o {output} > {log} 2>&1
        """


rule coal_data:
    """
    Compute within-population coalescence rates for data (SINGER-inferred TSZ).
    One output per (population, chain), concatenating across CHROMS for that chain.
    """
    input:
        singer_trees=lambda wc: [
            config["singer_trees"].format(chrn=chrn, chain=wc.chain)
            for chrn in CHROMS
        ]
    output:
        f"{RESULTS}/coal_rates_data/{{population}}_chain_{{chain}}.csv"
    params:
        population="{population}"
    resources:
        mem_mb=10_000
    log:
        f"{SCRATCH}/logs/coal_data/{{population}}_chain_{{chain}}.log"
    shell:
        """
        modelcheck-coal-rates {input.singer_trees} \
          -p {params.population} \
          -o {output} > {log} 2>&1
        """


rule crosscoal_data:
    """
    Compute cross-pop coalescence rates for data (AA/AB/BB + RCCR) for a pop pair.
    One output per (pair, chain), concatenating across CHROMS for that chain.
    """
    input:
        singer_trees=lambda wc: [
            config["singer_trees"].format(chrn=chrn, chain=wc.chain)
            for chrn in CHROMS
        ]
    output:
        f"{RESULTS}/rccr_rates_data/pair_{{pair}}_chain_{{chain}}.csv"
    params:
        pop1=lambda wc: wc.pair.split("__")[0],
        pop2=lambda wc: wc.pair.split("__")[1],
    resources:
        mem_mb=10_000
    log:
        f"{SCRATCH}/logs/crosscoal_data/pair_{{pair}}_chain_{{chain}}.log"
    shell:
        r"""
        modelcheck-coal-rates {input.singer_trees} \
          -p {params.pop1} \
          --pop2 {params.pop2} \
          -o {output} > {log} 2>&1
        """
        

rule sfs_model:
    """
    Compute (branch) SFS for simulations.
    """
    input:
        trees = f"{SCRATCH}/simulations/mdl_{{mdl}}.ts"
    output:
        f"{RESULTS}/sfs_model/{{mdl}}_pop_{{population}}.csv"
    params:
        population = "{population}"
    resources:
        mem_mb = 5_000
    log:
        f"{SCRATCH}/logs/sfs_model/{{mdl}}_pop_{{population}}.log"
    shell:
        r"""
        modelcheck-sfs {input.trees} \
          -p {params.population} \
          -o {output} > {log} 2>&1
        """


rule sfs_data:
    """
    Compute (branch) SFS for data (SINGER-inferred TSZ).
    One output per (population, chain), concatenating across CHROMS for that chain.
    """
    input:
        singer_trees=lambda wc: [
            config["singer_trees"].format(chrn=chrn, chain=wc.chain)
            for chrn in CHROMS
        ]
    output:
        f"{RESULTS}/sfs_data/{{population}}_chain_{{chain}}.csv"
    params:
        population = "{population}"
    resources:
        mem_mb = 10_000
    log:
        f"{SCRATCH}/logs/sfs_data/{{population}}_chain_{{chain}}.log"
    shell:
        r"""
        modelcheck-sfs {input.singer_trees} \
          -p {params.population} \
          -o {output} > {log} 2>&1
        """
