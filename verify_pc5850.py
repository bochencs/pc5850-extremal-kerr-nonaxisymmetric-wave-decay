#!/usr/bin/env python3
"""Exact checks for the separated scalar equation on extremal Kerr.

Run with python3 -I -B verify_pc5850.py. Only the standard library is used.
A sparse polynomial ring in real indeterminates with rational coefficients
checks identities for arbitrary parameters, including the complex phases.
The analytic estimates, limiting arguments and PDE uniqueness are in PROOF.md.
"""

from fractions import Fraction as F


class Poly(dict):
    """A monomial is a sorted tuple of names, with repetitions for powers."""

    @staticmethod
    def coerce(x):
        if isinstance(x, Poly):
            return x
        return Poly({(): F(x)}) if x else Poly()

    def __neg__(self):
        return Poly((m, -c) for m, c in self.items())

    def __add__(self, other):
        result = Poly(self)
        for m, c in self.coerce(other).items():
            result[m] = result.get(m, 0) + c
            if not result[m]:
                del result[m]
        return result

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        result = Poly()
        for m, c in self.items():
            for n, d in self.coerce(other).items():
                key = tuple(sorted(m + n))
                result[key] = result.get(key, 0) + c * d
                if not result[key]:
                    del result[key]
        return result

    __rmul__ = __mul__

    def __pow__(self, degree):
        if not isinstance(degree, int) or degree < 0:
            raise ValueError("expected a nonnegative integer degree")
        result = self.coerce(1)
        for _ in range(degree):
            result = result * self
        return result


def variables(names):
    return [Poly({(name,): F(1)}) for name in names.split()]


def cmul(*pairs):
    a, b = Poly.coerce(1), Poly()
    for c, d in pairs:
        a, b = a*c - b*d, a*d + b*c
    return a, b


def conj(z):
    return z[0], -z[1]


def cadd(z, w):
    return z[0] + w[0], z[1] + w[1]


def csub(z, w):
    return z[0] - w[0], z[1] - w[1]


def square(z):
    return cmul(z, z)


def norm_sq(z):
    return cmul(z, conj(z))[0]


def flux(z, d):
    return cmul(conj(z), d)[1]


def wr(z, d, v, h):
    return csub(cmul(z, h), cmul(d, v))


def check(label, *residuals):
    for residual in residuals:
        if Poly.coerce(residual):
            raise ArithmeticError(f"{label} has nonzero residual {residual}")
    print("ok  " + label)


def geometry():
    z, m, w, s, g, gp, gpp = variables("z m w s g gp gpp")
    # Multiply identities involving inverse powers by the indicated powers of z.
    r = 1 + z
    delta = z**2
    k = 2*w - m
    qz = w*z**2 + 2*w*z + k
    check("radial frequency and conjugation", qz - ((r**2 + 1)*w - m),
          (gpp - gp + F(1, 4)*g) + (gp - F(1, 2)*g) - (gpp - F(1, 4)*g))
    check("regular time gradient near the horizon after multiplication by the radial factor",
          -(r**2+1)**2 + delta*s + (r**2+1-delta)**2 - delta*(s-2*(r**2+1)+delta))
    check("single barrier slope, after clearing denominators",
          (w*z**2 - k)**2 - (qz - 2*w*z)**2 + 4*w*k*delta)
    # s denotes the sine of the polar angle for these identities.
    check("angular square and lower bound for m at least w at nonnegative frequency",
          m**2 + w**2*s**4 - 2*m*w*s**2 - (m-w*s**2)**2,
          (m-w*s**2)**2 - s**2*(m-w)**2 - (1-s**2)*(m**2-w**2*s**2))


def phases():
    a, b, m, s, D, Q, t, c, d = variables("a b m s D Q t c d")
    w = (a, b)
    k = (2*a-m, 2*b)
    B = (c, d)
    q = (2*a + Q*c, 2*b + Q*d)
    H = (D + F(1, 4) + s*(a**2-b**2) - 2*m*a, 2*s*a*b - 2*m*b)
    P = csub(square(q), H)
    # The discarded multiple vanishes identically on the shifted contour.
    phase_constraint = csub(square(B), cmul(w, k, (t, 0)))
    target = norm_sq(w)*((4-s)*b + 4*Q*d + 2*b*Q**2*t) + (D+F(1, 4))*b
    check("imaginary part on the shifted radial line",
          cmul(P, conj(w))[1] - target - Q**2*cmul(phase_constraint, conj(w))[1])
    h, y = variables("h y")
    real_line = csub(square((a*h - m*y, b*h)), H)
    check("large complex frequency bulk identity",
          cmul(real_line, conj(w))[1] - b*((h**2-s)*norm_sq(w) + D + F(1, 4) - m**2*y**2))
    # Leading outgoing phase has logarithmic derivative -1/2 + i(B exp(s)+2w).
    J = (-F(1, 2)-d-2*b, c+2*a)
    Jp = (-d, c)
    residual = cadd(cadd(square(J), Jp), square((c+2*a, d+2*b)))
    check("cancellation in the outgoing Volterra equation",
          residual[0]-F(1, 4)-2*b, residual[1]+2*a)


def transfer():
    z, p, v, h = [variables(name + "r " + name + "i") for name in ("z", "p", "v", "h")]
    a, b, c, e = variables("a b c e")
    Z = (a*z[0]+b*p[0], a*z[1]+b*p[1])
    D = (c*z[0]+e*p[0], c*z[1]+e*p[1])
    check("transfer determinant and derivative entry",
          flux(Z, D)-(a*e-b*c)*flux(z, p), flux(D, p)-c*flux(z, p))
    W = wr(z, p, v, h)
    reflected = wr(z, p, conj(v), conj(h))
    check("reflected Wronskian identity",
          norm_sq(reflected) - norm_sq(W) - 4*flux(z, p)*flux(v, h))
    lhs = csub(cmul(W, conj(h)), cmul(reflected, h))
    rhs = cmul(p, (0, 2*flux(v, h)))
    check("elimination of the first component in the barrier bound", *csub(lhs, rhs))
    u, d, pref, other = variables("u d pref other")
    check("opposite derivatives at the common midpoint",
          (pref*u)*(other*d)-(-pref*d)*(other*u)-2*pref*other*u*d)
    # The first-column/first-row factor used in the product estimate.
    left, right, ltail, rtail, v0, v1, v2, v3 = variables("left right ltail rtail v0 v1 v2 v3")
    slack = (left*v0*right + left*v1*rtail + ltail*v2*right + ltail*v3*rtail)
    product = left*((1+v0)*right+v1*rtail)+ltail*(v2*right+v3*rtail)
    check("nonnegative remainder in the three-factor transfer bound", product-left*right-slack)
    if any(coefficient < 0 for coefficient in slack.values()):
        raise ArithmeticError("the transfer remainder has a negative coefficient")


if __name__ == "__main__":
    geometry()
    phases()
    transfer()
    print("All exact polynomial checks passed. The analytic proof is separate.")
