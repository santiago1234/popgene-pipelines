import pickle

import tskit
import tszip

from simutils.accessibility import (
    multiply_ratemaps,
    extract_accessible_ratemap,
    transform_coordinates,
)


def load_tree_sequence(path, inaccessible_mask=None):
    """
    Load a tree sequence and optionally transform it to
    accessible genome coordinates.

    Parameters
    ----------
    path : str or pathlib.Path
        Path to the tree sequence file.

    inaccessible_mask : str or pathlib.Path, optional
        Path to a pickled tskit.RateMap describing inaccessible
        regions of the genome.

    Returns
    -------
    tskit.TreeSequence
        Loaded (and optionally transformed) tree sequence.
    """

    ts = tszip.load(path)

    if inaccessible_mask is not None:

        with open(inaccessible_mask, "rb") as f:
            inaccessible = pickle.load(f)

        accessible = tskit.RateMap(
            position=inaccessible.position,
            rate=1 - inaccessible.rate,
        )

        accessible = multiply_ratemaps(
            accessible,
            extract_accessible_ratemap(ts),
        )

        ts = transform_coordinates(
            ts,
            accessible,
        )

    return ts
