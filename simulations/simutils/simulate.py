"""
Simulation module: produce a tskit tree sequence under a demes-based
demography, matching the same sample sizes (individuals per
population) as the real data's sample_map -- topology only (no
mutations, no accessibility mask), for use with the same GNN/RCCR
pipeline built for the real data.

Design note: this module takes an msprime.Demography, not a fixed
yaml path -- migration-rate scenarios (0 / intermediate / 0.003 for
Loja->NahuaWest) are meant to be built in a separate experiment
module by loading and modifying the demes.Graph in memory, then
converting to a Demography and passing it in here.
"""

import demes
import msprime


def load_demes_graph(path):
    """
    Load a demes graph from a yaml file (e.g. Best_Hosler.yaml).

    Parameters
    ----------
    path : str or pathlib.Path
        Path to the demes yaml file.

    Returns
    -------
    demes.Graph
    """
    return demes.load(path)


def demography_from_graph(graph):
    """
    Convert a demes.Graph into an msprime.Demography.

    Parameters
    ----------
    graph : demes.Graph

    Returns
    -------
    msprime.Demography
    """
    return msprime.Demography.from_demes(graph)


def sample_sizes_from_sample_map(sample_map, populations=None):
    """
    Count number of individuals per population from a sample map,
    to match real sample sizes in the simulation.

    Parameters
    ----------
    sample_map : pandas.DataFrame
        DataFrame with columns sample_id, population (same format
        used by simutils.samples.map_populations_to_individuals).
    populations : list, optional
        Restrict to (and order) these populations. If None, uses
        every population present in sample_map.

    Returns
    -------
    dict
        Population -> number of individuals.
    """
    counts = sample_map["population"].value_counts().to_dict()

    if populations is not None:
        counts = {pop: counts[pop] for pop in populations}

    return counts


def simulate_ancestry(
    demography,
    sample_sizes,
    sequence_length=50_000_000,
    recombination_rate=1e-8,
    ploidy=2,
    seed=None,
):
    """
    Simulate ancestry (topology only, no mutations) for the given
    populations/sample sizes under a demography.

    Parameters
    ----------
    demography : msprime.Demography
        Demography, e.g. from demography_from_graph.
    sample_sizes : dict
        Population name -> number of individuals to sample
        (diploid, matching real sample_map counts).
    sequence_length : float
        Length of the simulated chromosome, in bp. A representative
        value for an average human autosome by default -- since
        results are compared as averages/proportions, it does not
        need to match a specific real chromosome.
    recombination_rate : float
        Uniform recombination rate (per bp per generation).
    ploidy : int
        Ploidy for sim_ancestry (2 = diploid individuals, matching
        how real individuals map to nodes in simutils.samples).
    seed : int, optional
        Random seed.

    Returns
    -------
    tskit.TreeSequence
        Simulated tree sequence (no mutations, no accessibility
        mask -- the full simulated chromosome is "accessible").
    """
    return msprime.sim_ancestry(
        samples=sample_sizes,
        demography=demography,
        sequence_length=sequence_length,
        recombination_rate=recombination_rate,
        ploidy=ploidy,
        random_seed=seed,
    )


def population_nodes_from_ts(ts, demography, populations):
    """
    Build a population -> node IDs dict directly from a simulated
    tree sequence. This is the simulated analog of
    simutils.samples.map_populations_to_individuals +
    individuals_to_nodes -- no sample_map/metadata lookup is needed,
    since population membership is already known from the
    simulation itself.

    Parameters
    ----------
    ts : tskit.TreeSequence
        Simulated tree sequence.
    demography : msprime.Demography
        Demography used for the simulation (for population name ->
        id lookup).
    populations : list
        Population names to extract.

    Returns
    -------
    dict
        Population -> list of node IDs. Drop-in compatible with
        simutils.gnn.bootstrap_gnn's population_nodes argument.
    """
    return {
        pop: ts.samples(population=demography[pop].id)
        for pop in populations
    }
