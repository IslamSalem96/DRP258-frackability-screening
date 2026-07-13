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


def bical(quartz, calcite, clay, om):
    """Calibrated brittleness index. Quartz+Calcite are 'brittle' minerals."""
    num = quartz + calcite
    den = quartz + calcite + clay + om
    return np.divide(num, den, out=np.zeros_like(num, dtype=float), where=den > 0)


def test_bical_invariant_to_quartz_calcite_swap():
    rng = np.random.default_rng(0)
    n = 10000
    quartz = rng.random(n)
    calcite = rng.random(n)
    clay = rng.random(n)
    om = rng.random(n)

    original = bical(quartz, calcite, clay, om)
    # Swap quartz <-> calcite for every pixel
    swapped = bical(calcite, quartz, clay, om)

    assert np.allclose(original, swapped), "BIcal changed under Q<->C swap!"
    print("PASS: BIcal is invariant to quartz<->calcite exchange (max abs diff = "
          f"{np.max(np.abs(original - swapped)):.2e})")


def test_brittle_group_invariant_to_swap():
    """Brittle-group label (brittle vs non-brittle) is also swap-invariant."""
    rng = np.random.default_rng(1)
    n = 10000
    # 3-class labels: 0=quartz, 1=calcite, 2=pyrite. Brittle group = {quartz, calcite}.
    labels = rng.integers(0, 3, n)
    brittle = np.isin(labels, [0, 1]).astype(int)
    # Swap all quartz<->calcite
    swapped_labels = labels.copy()
    swapped_labels[labels == 0] = 1
    swapped_labels[labels == 1] = 0
    brittle_swapped = np.isin(swapped_labels, [0, 1]).astype(int)
    assert np.array_equal(brittle, brittle_swapped)
    print("PASS: brittle-group membership is invariant to quartz<->calcite exchange")


if __name__ == "__main__":
    test_bical_invariant_to_quartz_calcite_swap()
    test_brittle_group_invariant_to_swap()
    print("\nAll invariance tests passed.")
    print("Interpretation: preserved brittle F1 / BIcal under transfer reflects")
    print("structural metric insensitivity, NOT demonstrated classifier robustness.")
