"""
Experiment module: given a demes.Graph, locate a specific (target)
migration edge and produce modified copies of the graph with that
edge's rate set to different values -- for posterior predictive
checks that scan a migration rate grid (e.g. Loja -> NahuaWest).

demes.Graph is immutable, so editing goes through demes.Builder:
graph.asdict() -> Builder.fromdict(...) -> edit builder.data -> resolve().
"""

import numpy as np
import demes


def find_migration(graph, source, dest, start_time, end_time):
    """
    Find a single migration matching the given source/dest/start_time/
    end_time in a demes.Graph. Raises if zero or more than one match.

    Parameters
    ----------
    graph : demes.Graph
    source, dest : str
        Deme names.
    start_time, end_time : float
        Must match the migration's resolved (numeric) start_time/
        end_time exactly, as found in graph.asdict()["migrations"].

    Returns
    -------
    dict
        The matching migration entry, as found in graph.asdict().
    """
    matches = [
        m
        for m in graph.asdict()["migrations"]
        if m["source"] == source
        and m["dest"] == dest
        and m["start_time"] == start_time
        and m["end_time"] == end_time
    ]

    if len(matches) == 0:
        raise ValueError(
            f"No migration found matching source={source!r}, dest={dest!r}, "
            f"start_time={start_time!r}, end_time={end_time!r}"
        )
    if len(matches) > 1:
        raise ValueError(
            f"Multiple migrations match source={source!r}, dest={dest!r}, "
            f"start_time={start_time!r}, end_time={end_time!r} -- "
            "expected a unique match."
        )

    return matches[0]


def set_migration_rate(graph, source, dest, start_time, end_time, rate):
    """
    Return a new demes.Graph with a single target migration's rate
    replaced by `rate`, leaving everything else in the model
    unchanged.

    Parameters
    ----------
    graph : demes.Graph
        Original graph (e.g. loaded from Best_Hosler.yaml).
    source, dest : str
        Deme names identifying the target migration edge.
    start_time, end_time : float
        Must match the migration's resolved start_time/end_time
        exactly (see find_migration).
    rate : float
        New migration rate for this edge.

    Returns
    -------
    demes.Graph
        A new, independent graph with the target rate replaced.
    """
    # confirms exactly one match exists before mutating, and fails
    # loudly (via find_migration) if the target edge is missing
    find_migration(graph, source, dest, start_time, end_time)

    data = graph.asdict()
    builder = demes.Builder.fromdict(data)

    matched = 0
    for m in builder.data["migrations"]:
        if (
            m["source"] == source
            and m["dest"] == dest
            and m["start_time"] == start_time
            and m["end_time"] == end_time
        ):
            m["rate"] = rate
            matched += 1

    assert matched == 1  # sanity check, mirrors find_migration's check

    return builder.resolve()


def migration_rates_grid(min_rate, max_rate, n_points):
    """
    Generate a linearly spaced grid of migration rates to test.

    Parameters
    ----------
    min_rate : float
        Minimum migration rate (typically 0, the null scenario).
    max_rate : float
        Maximum migration rate (e.g. the value in the demes model).
    n_points : int
        Number of rates to generate, including both endpoints.

    Returns
    -------
    numpy.ndarray
        Array of n_points migration rates, linearly spaced between
        min_rate and max_rate.
    """
    return np.linspace(min_rate, max_rate, n_points)
