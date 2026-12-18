# Inference (optional): included only if the config has `models`. Run it with `snakemake inference`.
N_runs = list(range(1, config['nruns'] + 1))


rule inference:
    input:
        models = expand(f"{RESULTSDIR}/inference/{{model}}.yaml", model=config["models"].keys()),
        plots  = expand(f"{RESULTSDIR}/inference/{{model}}_ld_plot.png", model=config["models"].keys()),


rule run_inference:
    input:
        ld_stats=f"{RESULTSDIR}/ld-stats/bootstrapped_ld_stats.pkl",
        graph=lambda wildcards: config["models"][wildcards.model]["graph"],
        parameters=lambda wildcards: config["models"][wildcards.model]["params"]
    output:
        model=f"{SCRATCH}/inference/{{model}}_run{{runid}}.yaml",
        csv=f"{SCRATCH}/inference/{{model}}_run{{runid}}.csv"
    resources:
        runtime=69120
    log:
        f"{SCRATCH}/inference/{{model}}_run{{runid}}.log"
    shell:
        """
        python {SCRIPTS}/inference.py \
            --demes-graph {input.graph} \
            --params {input.parameters} \
            --ld-stats {input.ld_stats} \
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
        best_csv=$(python {SCRIPTS}/find_best_inference.py {input.inferences})

        # Remove .csv extension to get base path
        base_prefix=${{best_csv%.csv}}

        cp $base_prefix.csv {output.best_csv}
        cp $base_prefix.yaml {output.best_yaml}
        cp $base_prefix.log {output.best_log}
        """



rule visualize_results:
    input:
        model=f"{RESULTSDIR}/inference/{{model}}.yaml",
        ld_stats=f"{RESULTSDIR}/ld-stats/bootstrapped_ld_stats.pkl"
    output:
        model_fig=f"{RESULTSDIR}/inference/{{model}}_model_plot.png",
        ld_fig=f"{RESULTSDIR}/inference/{{model}}_ld_plot.png"
    log:
        f"{RESULTSDIR}/inference/{{model}}_visualization.log"
    shell:
        """
        python {SCRIPTS}/vizualize_model.py \
            --model {input.model} \
            --ld-stats {input.ld_stats} \
            --model-fig {output.model_fig} \
            --ld-fig {output.ld_fig} > {log} 2>&1
        """
