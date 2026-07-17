"""
Utilities copied over from singer-snakemake
Nate generated this code -> https://github.com/santiago1234/MxGentreesDemography/blob/main/arg-analyses/genealogical-nearest-neighbours/scripts/utils.py
"""
import tskit
import numpy as np

def multiply_ratemaps(ratemap: tskit.RateMap, other: tskit.RateMap) -> tskit.RateMap:
    """
    Create a new set of intervals from the intersection of two ratemaps, and then take the 
    product of the rates in each interval.
    """
    assert ratemap.sequence_length == other.sequence_length
    new_position = np.unique(np.append(ratemap.position, other.position))
    assert new_position[0] == 0.0 and new_position[-1] == ratemap.sequence_length
    new_rate = ratemap.get_rate(new_position[:-1]) * other.get_rate(new_position[:-1])
    new_ratemap = tskit.RateMap(position=new_position, rate=new_rate)
    return new_ratemap

def compactify_run_length_encoding(breaks: np.ndarray, values: np.ndarray) -> (np.ndarray, np.ndarray):
    """
    Combine adjacent runs in a run length encoding if they have the same value
    """
    assert breaks.size == values.size + 1
    left, right = breaks[:-1], breaks[1:]
    changepoints = np.append(True, values[1:] != values[:-1])
    new_breaks = np.append(left[changepoints], right[-1])
    new_values = values[changepoints]
    return new_breaks, new_values

def extract_accessible_ratemap(ts: tskit.TreeSequence) -> tskit.RateMap:
    """
    Return a ratemap where the rate is zero over masked segments in the tree
    sequence, and one otherwise.
    """
    breakpoints = ts.breakpoints(as_array=True)
    accessible = np.array([t.num_edges > 0 for t in ts.trees()])
    new_breakpoints, new_accessible = compactify_run_length_encoding(breakpoints, accessible)
    ratemap = tskit.RateMap(position=new_breakpoints, rate=new_accessible)
    return ratemap

def transform_coordinates(
    ts: tskit.TreeSequence, 
    ratemap: tskit.RateMap,
) -> tskit.TreeSequence:
    """
    Return a copy of the tree sequence `ts` with the coordinate system
    monotonically transformed according to `ratemap.get_cumulative_mass(x)`.
    Zero length edges are removed, and any nodes that are then disconnected are
    removed as well.  All sites and mutations that are within zero- or NaN-rate
    regions are removed.
    """
    assert ratemap.sequence_length == ts.sequence_length
    tab = ts.dump_tables()
    tab.sequence_length = ratemap.get_cumulative_mass(ts.sequence_length)
    # map edges to new coordinate system and remove those with zero length
    tab.edges.left = ratemap.get_cumulative_mass(tab.edges.left)
    tab.edges.right = ratemap.get_cumulative_mass(tab.edges.right)
    tab.edges.keep_rows(tab.edges.right > tab.edges.left)
    # remove disconnected nodes
    is_connected = np.full(tab.nodes.num_rows, False)
    is_connected[tab.edges.parent] = True
    is_connected[tab.edges.child] = True
    node_map = tab.nodes.keep_rows(is_connected)
    tab.edges.parent = node_map[tab.edges.parent]
    tab.edges.child = node_map[tab.edges.child]
    # map sites to new coordinate system and remove those in masked intervals
    site_rate = ratemap.get_rate(tab.sites.position)
    site_map = tab.sites.keep_rows(np.nan_to_num(site_rate).astype(bool))
    tab.sites.position = ratemap.get_cumulative_mass(tab.sites.position)
    # update mutation pointers and remove those without a node or site
    tab.mutations.node = node_map[tab.mutations.node]
    tab.mutations.site = site_map[tab.mutations.site]
    tab.mutations.keep_rows(
        np.logical_and(
            tab.mutations.site != tskit.NULL, 
            tab.mutations.node != tskit.NULL,
        )
    )
    tab.sort()
    tab.build_index()
    tab.compute_mutation_parents()
    return tab.tree_sequence()
