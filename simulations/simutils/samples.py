def map_populations_to_individuals(ts, sample_map):
    """
    Map populations to individual IDs in a tree sequence.

    Parameters
    ----------
    ts : tskit.TreeSequence
        Tree sequence containing individuals.
    sample_map : pandas.DataFrame
        DataFrame with columns:
        - sample_id
        - population

    Returns
    -------
    dict
        Population -> list of individual IDs
    """

    # Build sample name -> individual id mapping
    individuals = {}

    for ind in ts.individuals():
        name = ind.metadata.get("name")

        if name is not None:
            individuals[name] = ind.id

    populations = {}

    missing = []

    for _, row in sample_map.iterrows():

        sample = row["sample_id"]
        population = row["population"]

        if sample not in individuals:
            missing.append(sample)
            continue

        populations.setdefault(population, []).append(
            individuals[sample]
        )

    if missing:
        raise ValueError(
            f"Samples not found in tree sequence: {missing}"
        )

    return populations


def individuals_to_nodes(ts, individual_ids):
    """
    Convert individual IDs to node IDs.
    """

    nodes = []

    for ind_id in individual_ids:
        nodes.extend(
            ts.individual(ind_id).nodes
        )

    return nodes
