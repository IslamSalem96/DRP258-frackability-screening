"""Shared brittle-group and calibrated-brittleness calculations.

The manuscript's calibrated brittleness proxy uses quartz and calcite only
through their sum.  Keeping the calculation here gives the production map
code and the invariance tests one implementation to exercise.
"""

import numpy as np


def compute_bical(quartz, calcite, clay_cal, om_cal):
    """Return ``(Q + C) / (Q + C + Clay_cal + OM_cal)`` safely.

    Inputs may be scalars or broadcast-compatible arrays. Locations with a
    zero denominator are returned as zero.
    """
    quartz = np.asarray(quartz, dtype=float)
    calcite = np.asarray(calcite, dtype=float)
    clay_cal = np.asarray(clay_cal, dtype=float)
    om_cal = np.asarray(om_cal, dtype=float)

    brittle = quartz + calcite
    denominator = brittle + clay_cal + om_cal
    return np.divide(
        brittle,
        denominator,
        out=np.zeros(np.broadcast_shapes(brittle.shape, denominator.shape), dtype=float),
        where=denominator > 0,
    )


def brittle_membership(labels):
    """Collapse mineral labels 1=quartz, 2=calcite, 3=pyrite to brittle/non-brittle."""
    labels = np.asarray(labels)
    return np.isin(labels, (1, 2)).astype(np.int8)
