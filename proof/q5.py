"""Exact arithmetic in Q(sqrt5): numbers a + b*sqrt5 with rational a, b. Quaternions over it. Used to build 2I exactly."""
from fractions import Fraction as Fr
import math


class Q5:
    __slots__ = ('_na', '_nb', '_d')

    def __init__(self, a=0, b=0):
        fa = a if type(a) is Fr else Fr(a)
        fb = b if type(b) is Fr else Fr(b)
        da, db = fa.denominator, fb.denominator
        if da == db:
            na, nb, d = fa.numerator, fb.numerator, da
        else:
            g = math.gcd(da, db)
            na, nb, d = fa.numerator * (db // g), fb.numerator * (da // g), (da // g) * db
        g = math.gcd(na, nb, d)
        if g > 1:
            na //= g; nb //= g; d //= g
        self._na, self._nb, self._d = na, nb, d

    @staticmethod
    def _raw(na, nb, d):
        if d == 0:
            raise ZeroDivisionError('Q5 division by zero')
        if d < 0:
            na, nb, d = -na, -nb, -d
        g = math.gcd(na, nb, d)
        if g > 1:
            na //= g; nb //= g; d //= g
        obj = object.__new__(Q5)
        obj._na, obj._nb, obj._d = na, nb, d
        return obj

    @property
    def a(self):
        return Fr(self._na, self._d)

    @property
    def b(self):
        return Fr(self._nb, self._d)

    def __add__(s, o):
        if type(o) is not Q5:
            o = Q5(o)
        if s._d == o._d:
            return Q5._raw(s._na + o._na, s._nb + o._nb, s._d)
        return Q5._raw(s._na * o._d + o._na * s._d, s._nb * o._d + o._nb * s._d, s._d * o._d)
    __radd__ = __add__

    def __neg__(s):
        obj = object.__new__(Q5)
        obj._na, obj._nb, obj._d = -s._na, -s._nb, s._d
        return obj

    def __sub__(s, o):
        if type(o) is not Q5:
            o = Q5(o)
        if s._d == o._d:
            return Q5._raw(s._na - o._na, s._nb - o._nb, s._d)
        return Q5._raw(s._na * o._d - o._na * s._d, s._nb * o._d - o._nb * s._d, s._d * o._d)

    def __rsub__(s, o):
        if type(o) is not Q5:
            o = Q5(o)
        return o - s

    def __mul__(s, o):
        if type(o) is not Q5:
            o = Q5(o)
        return Q5._raw(s._na * o._na + 5 * s._nb * o._nb, s._na * o._nb + s._nb * o._na, s._d * o._d)
    __rmul__ = __mul__

    def __eq__(s, o):
        if type(o) is not Q5:
            if isinstance(o, (int, Fr)):
                o = Q5(o)
            else:
                return NotImplemented
        return s._na == o._na and s._nb == o._nb and s._d == o._d

    def __hash__(s):
        return hash((s._na, s._nb, s._d))

    def __repr__(s):
        return f'{s.a}+{s.b}*sqrt5' if s._nb else f'{s.a}'

    def inv(s):
        d = s._na * s._na - 5 * s._nb * s._nb
        return Q5._raw(s._na * s._d, -s._nb * s._d, d)

    def __truediv__(s, o):
        if type(o) is not Q5:
            o = Q5(o)
        return s * o.inv()

    def float(s):
        return (s._na + s._nb * 5 ** 0.5) / s._d


def q5(x):
    return x if type(x) is Q5 else Q5(x)


PHI = Q5(Fr(1, 2), Fr(1, 2))          # (1 + sqrt5)/2
HALF = Q5(Fr(1, 2))


def qmul(p, q):
    a1, b1, c1, d1 = p; a2, b2, c2, d2 = q
    return (a1 * a2 - b1 * b2 - c1 * c2 - d1 * d2,
            a1 * b2 + b1 * a2 + c1 * d2 - d1 * c2,
            a1 * c2 - b1 * d2 + c1 * a2 + d1 * b2,
            a1 * d2 + b1 * c2 - c1 * b2 + d1 * a2)


def qnorm2(q):
    a, b, c, d = q
    return a * a + b * b + c * c + d * d


def qconj(q):
    return (q[0], -q[1], -q[2], -q[3])
