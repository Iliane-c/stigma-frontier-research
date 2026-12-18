"""The smooth (Tikhonov) velocity agrees with the least-squares one away from singular points."""

import numpy as np
from chi2 import Chi2Family


def test_reg_matches_lstsq_at_generic_point():
    a, b = Chi2Family(10, pbc=False), Chi2Family(10, pbc=False, reg=1e-6)
    for th in ([1.2, 0.4], [0.7, 1.1]):
        assert np.allclose(a.velocity(th), b.velocity(th), atol=1e-9)


def test_reg_is_finite_and_matches_at_neel():
    a, b = Chi2Family(10, pbc=True), Chi2Family(10, pbc=True, reg=1e-6)
    va, vb = a.velocity([np.pi / 2, 0.0]), b.velocity([np.pi / 2, 0.0])
    assert np.all(np.isfinite(vb)) and np.allclose(va, vb, atol=1e-6)
