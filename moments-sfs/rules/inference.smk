N_runs = list(range(1, 2))

rule run_inference:
    input:
        sfs = f'{SCRATCH}/sfs_whole_genome.pkl',
        ml = config['mLgenome'],
        graph = lambda wildcards: config["models"][wildcards.model]["graph"],
        parameters = lambda wildcards: config["models"][wildcards.model]["params"]
    output:
        model = f"{SCRATCH}/inference/{{model}}_run{{runid}}.yaml",
        csv = f"{SCRATCH}/inference/{{model}}_run{{runid}}.csv"
    log:
        f"{SCRATCH}/inference/{{model}}_run{{runid}}.log"
    resources:
        runtime=2880,
        mem_mb=10000
    shell:
        """
        python scripts/inference.py \
            --model {input.graph} \
            --parameters {input.parameters} \
            --ml-file {input.ml} \
            --sfs-file {input.sfs} \
            --output-model {output.model} \
            --output-csv {output.csv} > {log} 2>&1
        """


rule select_best_inference:
    input:
        inferences=expand(f"{SCRATCH}/inference/{{{{model}}}}_run{{runid}}.csv", runid=N_runs)
    output:
        best_yaml=f"{RESULTSDIR}/inference/{{model}}.yaml",
        best_csv=f"{RESULTSDIR}/inference/{{model}}.csv",
        best_log=f"{RESULTSDIR}/inference/{{model}}.log"
    shell:
        """
        mkdir -p $(dirname {output.best_yaml})

        # Run the script to find the best .csv file
        best_csv=$(python ../moments-ld/scripts/find_best_inference.py {input.inferences})

        # Remove .csv extension to get base path
        base_prefix=${{best_csv%.csv}}

        cp $base_prefix.csv {output.best_csv}
        cp $base_prefix.yaml {output.best_yaml}
        cp $base_prefix.log {output.best_log}
        """

