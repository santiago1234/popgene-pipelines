rule run_inference:
    input:
        ld_stats=f"{RESULTSDIR}/ld-stats/bootstrapped_ld_stats.pkl",
        graph=lambda wildcards: config["models"][wildcards.model]["graph"],
        parameters=lambda wildcards: config["models"][wildcards.model]["params"]
    output:
        model=f"{RESULTSDIR}/inference/{{model}}.yaml",
        csv=f"{RESULTSDIR}/inference/{{model}}.csv"
    log:
        f"{RESULTSDIR}/inference/{{model}}.log"
    shell:
        """
        python scripts/inference.py \
            --demes-graph {input.graph} \
            --params {input.parameters} \
            --ld-stats {input.ld_stats} \
            --output-model {output.model} \
            --output-csv {output.csv} > {log} 2>&1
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
        python scripts/vizualize_model.py \
            --model {input.model} \
            --ld-stats {input.ld_stats} \
            --model-fig {output.model_fig} \
            --ld-fig {output.ld_fig} > {log} 2>&1
        """

