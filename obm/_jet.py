"""Mixed second-order matrix jets."""

import numpy as np


class Jet:
    def __init__(self, v, a=None, b=None, h=None):
        self.v = v
        zero = np.zeros_like(v)
        self.a = zero if a is None else a
        self.b = zero if b is None else b
        self.h = zero if h is None else h

    def parts(self):
        return self.v, self.a, self.b, self.h

    def map(self, f):
        return Jet(*(f(x) for x in self.parts()))

    @property
    def T(self):
        return self.map(lambda x: x.T)

    def __add__(self, y):
        if not isinstance(y, Jet):
            return Jet(self.v + y, self.a, self.b, self.h)
        return Jet(*(a + b for a, b in zip(self.parts(), y.parts())))

    def __sub__(self, y):
        return self + (-1) * y

    def __rmul__(self, k):
        return self.map(lambda x: k * x)

    def prod(self, y, op):
        return Jet(
            op(self.v, y.v),
            op(self.a, y.v) + op(self.v, y.a),
            op(self.b, y.v) + op(self.v, y.b),
            op(self.h, y.v) + (op(self.a, y.b) + op(self.b, y.a)) + op(self.v, y.h),
        )

    def __matmul__(self, y):
        return self.prod(y, np.matmul)

    def root(self):
        e, U = np.linalg.eigh(self.v)
        if min(e) < 1e-11:
            raise ArithmeticError("Singular overlap")
        s = np.sqrt(e)

        def syl(y):
            return U @ ((U.T @ y @ U) / (s[:, None] + s)) @ U.T

        a, b = syl(self.a), syl(self.b)
        return Jet((U * s) @ U.T, a, b, syl(self.h - (a @ b + b @ a)))

    def inverse(self):
        r = np.linalg.inv(self.v)
        a, b = -r @ self.a @ r, -r @ self.b @ r
        return Jet(r, a, b, -r @ (self.h @ r + (self.a @ b + self.b @ a)))
