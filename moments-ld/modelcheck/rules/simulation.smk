
def write_sim_options(out_path, demes_graph_path):
    """
    Write a simulation options YAML matching the format you showed:
      mutation_rate, sequence_length, recombination_map_path,
      demes_graph_path, demes_mdl, samples
    """
    os.makedirs(os.path.dirname(out_path), exist_ok=True)

    opts = {
        "mutation_rate": float(MUT_RATE),
        "sequence_length": int(SEQ_LEN),
        "recombination_map_path": str(RECOMB_MAP),
        "demes_graph_path": str(demes_graph_path),
        "demes_mdl": None,  # keep None to write as null
        "samples": dict(config["sim_samples"]),
    }

    with open(out_path, "w") as f:
        yaml.safe_dump(opts, f, sort_keys=False)


rule make_sim_options:
    """
    Makes yaml file to run the simulations
    """
    input:
        model = lambda wc: MODELS[wc.mdl]
    output:
        options = f"{SCRATCH}/simulations/{{mdl}}.yaml"
    run:
        write_sim_options(output.options, input.model)


rule simulation:
    input:
        options = f"{SCRATCH}/simulations/{{mdl}}.yaml"
    output:
        f"{SCRATCH}/simulations/mdl_{{mdl}}.ts"
    shell:
        """
        modelcheck-simulate {input.options} {output}
        """
