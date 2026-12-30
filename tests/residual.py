import numpy as np

from obm.model import m, ptr, solveci


def test():
    f = np.diag([0.0, 0.1, 0.2, 0.6, 2.0, 20.0])
    B = np.zeros((6, 6, 1))
    ci = m.CI(0, f, B, B, rank=0)
    roots = np.zeros((2, ci.d))
    E = np.zeros(2)
    stat = np.zeros(5)
    roots[0, ci.key == 63] = 1
    roots[0, ci.key == 4032] = 6.0e-15
    roots[1, ci.key == 111] = 1
    assert np.count_nonzero(roots) == 3
    rc = solveci(ci.ctx, 44, 200, 1e-13, *ptr(E, roots, stat), 1)
    print(rc, E, stat)
    assert rc == 0 and max(stat[:2]) < 1.0e-13
    np.testing.assert_allclose(E, [0.6, 1.0], atol=1e-13, rtol=0)


if __name__ == "__main__":
    test()
