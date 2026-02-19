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
