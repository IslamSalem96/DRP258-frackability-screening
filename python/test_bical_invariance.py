"""
Unit test: BIcal is algebraically invariant to quartz<->calcite exchange.

This test demonstrates a structural property of the brittleness index used in
the manuscript. BIcal = (Quartz + Calcite) / (Quartz + Calcite + Clay + OM).
Because Quartz and Calcite appear ONLY as their sum in both numerator and
denominator, swapping a pixel's quartz and calcite assignments leaves BIcal
completely unchanged. This proves that a preserved BIcal (or brittle-group F1)
under strict transfer does NOT by itself demonstrate that the classifier learned
a robust brittleness representation -- the downstream summary is structurally
insensitive to the dominant quartz-calcite identity error.

Run:  python test_bical_invariance.py   (or: pytest test_bical_invariance.py)
"""
import numpy as np
from brittleness import brittle_membership, compute_bical


def test_bical_invariant_to_quartz_calcite_swap():
    rng = np.random.default_rng(0)
    n = 10000
    quartz = rng.random(n)
    calcite = rng.random(n)
    clay = rng.random(n)
    om = rng.random(n)

    original = compute_bical(quartz, calcite, clay, om)
    # Swap quartz <-> calcite for every pixel
    swapped = compute_bical(calcite, quartz, clay, om)

    assert np.allclose(original, swapped), "BIcal changed under Q<->C swap!"
    print("PASS: BIcal is invariant to quartz<->calcite exchange (max abs diff = "
          f"{np.max(np.abs(original - swapped)):.2e})")


def test_brittle_group_invariant_to_swap():
    """Brittle-group label (brittle vs non-brittle) is also swap-invariant."""
    rng = np.random.default_rng(1)
    n = 10000
    # Production encoding: 1=quartz, 2=calcite, 3=pyrite.
    labels = rng.integers(1, 4, n)
    brittle = brittle_membership(labels)
    # Swap all quartz<->calcite
    swapped_labels = labels.copy()
    swapped_labels[labels == 1] = 2
    swapped_labels[labels == 2] = 1
    brittle_swapped = brittle_membership(swapped_labels)
    assert np.array_equal(brittle, brittle_swapped)
    print("PASS: brittle-group membership is invariant to quartz<->calcite exchange")


def test_bical_zero_denominator_is_safe():
    result = compute_bical(np.zeros(3), np.zeros(3), np.zeros(3), np.zeros(3))
    assert np.array_equal(result, np.zeros(3))
    assert np.isfinite(result).all()
    print("PASS: zero-denominator BIcal locations return finite zeros")


if __name__ == "__main__":
    test_bical_invariant_to_quartz_calcite_swap()
    test_brittle_group_invariant_to_swap()
    test_bical_zero_denominator_is_safe()
    print("\nAll invariance tests passed.")
    print("Interpretation: preserved brittle F1 / BIcal under transfer reflects")
    print("structural metric insensitivity, NOT demonstrated classifier robustness.")
