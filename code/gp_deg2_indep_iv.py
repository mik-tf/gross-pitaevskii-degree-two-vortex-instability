#!/usr/bin/env python3
"""Second, independent interval verification of the degree-2 GP vortex eigenvalue.

Shares no code and no intermediate number with gp_deg2_evans_cert.c.  The
method differs too:

  * arithmetic : mpmath.iv, 30 digits (the C uses doubles, directed rounding);
  * profile    : thin bracket of A*, followed to r = 20 (the C stops at 14);
  * modes      : the regular 2-plane is carried FORWARD ONLY, as a 2-form in
                 C^4, from r = 1/2 to r = 60 and paired there with the explicit
                 Jost data (the C integrates from both ends and matches);
  * omega      : point evaluations on a circle plus Cauchy estimates on a disc
                 of radius 0.1 (the C carries Taylor models in omega);
  * counting   : Rouche AND a winding number from summed argument increments.

The formulas and the proofs of the bounds are in
../paper.md, Section 7.2
(the Jost bounds: the lemma of Section 4).
Any failed check raises Fail.  Python 3 with mpmath only; about 160 s of CPU time,
split over two processes where the work allows it.
"""
import decimal
import multiprocessing
import sys
import time
from fractions import Fraction

import mpmath
from mpmath import iv, mp
from mpmath.libmp import mpi_add, mpi_mul, mpi_sub

iv.dps = 30
mp.dps = 40
PR = iv.prec
T = 44                       # top Taylor index kept in every step
R0, R1, R2 = 0.5, 20.0, 60.0  # start, end of computed profile, Jost radius
NG = 13                      # terms of the algebraic tail of f
NJ = 26                      # terms of the Jost expansions
NS = 16                      # sample points on the circle
W0 = (iv.mpf("0.43897"), iv.mpf("0.00243"))   # centre of the disc B
SRAD = iv.mpf("0.0015")      # radius of B
RHO = iv.mpf("0.1")          # radius of the disc for the Cauchy estimates
ZERO = iv.mpf(0)._mpi_


class Fail(Exception):
    pass


def need(cond, what):
    if not cond:
        raise Fail(what)


def up(x):
    """Upper end of a real interval, as a thin interval."""
    return iv.mpf(iv.mpf(x).b)


def lo(x):
    return iv.mpf(iv.mpf(x).a)


def sup(xs):
    m = iv.mpf(0)
    for x in xs:
        x = up(x)
        if x.b > m.b:
            m = x
    return m


def ball(r):
    r = up(r)
    return iv.mpf([(-r).a, r.b])


def cball(r):
    return iv.mpc(ball(r), ball(r))


def mag(z):
    return up(abs(z))


def frac(q):
    return iv.mpf(q.numerator) / iv.mpf(q.denominator)


def csqrt(z):
    """Principal square root of a box with positive real part."""
    need(z.real.a > 0, "csqrt: box leaves the right half plane")
    m = iv.sqrt(z.real ** 2 + z.imag ** 2)     # ** 2 keeps squares >= 0
    a = iv.sqrt((m + z.real) / 2)
    return iv.mpc(a, z.imag / (2 * a))


def conv(a, b, n):
    s = ZERO
    for k in range(n + 1):
        s = mpi_add(s, mpi_mul(a[k], b[n - k], PR), PR)
    return s


def raw(x):
    return iv.mpf(x)._mpi_


def wrap(t):
    return iv.make_mpf(t)


def horner(c, h):
    """Value and derivative of sum c_n h^n, c raw real intervals."""
    s = d = ZERO
    for x in reversed(c):
        d = mpi_add(mpi_mul(d, h, PR), s, PR)
        s = mpi_add(mpi_mul(s, h, PR), x, PR)
    return s, d


def geom_tail(B, beta, h):
    """Bounds of sum_{n>T} B beta^n h^n and of its h-derivative."""
    x = up(beta * h)
    need(x.b < 1, "step too long")
    v = B * x ** (T + 1) / (1 - x)
    d = B * beta * x ** T * (T + 1) / (1 - x) ** 2
    return up(v), up(d)


# ------------------------------------------------------------------ profile
def f_coeffs(r0, f0, p0):
    """Taylor coefficients of f at r0 from r^2 f'' + r f' - 4 f + r^2(f-f^3)=0."""
    f, F, g = [raw(f0), raw(p0)], [], []        # f, f^2, f - f^3
    r = iv.mpf(r0)
    r2, two = raw(r * r), raw(2 * r)
    for n in range(T - 1):
        F.append(conv(f, f, n))
        g.append(mpi_sub(f[n], conv(F, f, n), PR))
        s = mpi_mul(raw(r * ((2 * n + 1) * (n + 1))), f[n + 1], PR)
        s = mpi_add(s, mpi_mul(raw(n * n - 4), f[n], PR), PR)
        s = mpi_add(s, mpi_mul(r2, g[n], PR), PR)
        if n >= 1:
            s = mpi_add(s, mpi_mul(two, g[n - 1], PR), PR)
        if n >= 2:
            s = mpi_add(s, g[n - 2], PR)
        f.append((-(wrap(s) / (r * r * ((n + 2) * (n + 1)))))._mpi_)
    for n in range(T - 1, T + 1):
        F.append(conv(f, f, n))
    return f, F


def f_majorant(r0, f, beta):
    """C with |f_n| <= C beta^n/(n+1)^2 for ALL n (the lemma of Section 7.2)."""
    b = iv.mpf(beta)
    C = sup(abs(wrap(x)) * (n + 1) ** 2 / b ** n for n, x in enumerate(f))
    n = T - 1
    y = 1 / (b * r0)
    kap = iv.mpf("13.16") ** 2          # (8 zeta(2))^2, 8 zeta(2) = 13.1595
    q = 2 * y * iv.mpf(n + 3) / (n + 2) + y * y * iv.mpf(n + 3) / (n + 1) \
        + (1 + kap * C * C) / (b * b) * (1 + y) ** 2 \
        * iv.mpf((n + 3) ** 2) / ((n + 2) * (n + 1) * (n - 1) ** 2)
    need(q.b < 1, "f majorant at r=%s: %s" % (r0, q))
    return C


def beta_h(r0):
    """Majorant rate and step length: beta*h <= 1/4, beta*r0 >= 4."""
    e = 1.0
    while 2 * e <= r0:
        e *= 2
    while e > r0:
        e /= 2
    if r0 >= R1:
        return 0.25, 1.0
    if r0 >= 4:
        return 1.0, 0.25
    return 4 / e, e / 16


def f_norm(F, C, beta):
    """Bound of sum_n |F_n| beta^-n, F = f^2."""
    b = iv.mpf(beta)
    s = iv.mpf(0)
    for n, x in enumerate(F):
        s += up(abs(wrap(x))) / b ** n
    return up(s + iv.mpf("13.16") * C * C / (T + 1))


def var_step(r0, F, beta, h, Fn):
    """2x2 transition matrix of y'' = -y'/r + (4/r^2 + 3F - 1) y."""
    G = [mpi_mul(raw(3), x, PR) for x in F]
    G[0] = mpi_sub(G[0], raw(1), PR)
    r, b, cols = iv.mpf(r0), iv.mpf(beta), []
    r2, two = raw(r * r), raw(2 * r)
    for init in ((1, 0), (0, 1)):
        y, g = [raw(init[0]), raw(init[1])], []
        for n in range(T - 1):
            g.append(conv(G, y, n))
            s = mpi_mul(r2, g[n], PR)
            if n >= 1:
                s = mpi_add(s, mpi_mul(two, g[n - 1], PR), PR)
            if n >= 2:
                s = mpi_add(s, g[n - 2], PR)
            s = mpi_sub(s, mpi_mul(raw(r * ((2 * n + 1) * (n + 1))),
                                   y[n + 1], PR), PR)
            s = mpi_sub(s, mpi_mul(raw(n * n - 4), y[n], PR), PR)
            y.append((wrap(s) / (r * r * ((n + 2) * (n + 1))))._mpi_)
        B = sup(abs(wrap(x)) / b ** n for n, x in enumerate(y))
        n, z = T - 1, 1 / (b * r)
        q = 2 * z + z * z + (3 * Fn + 1) * (1 + z) ** 2 / (b * b * n * (n + 1))
        need(q.b < 1, "variational majorant")
        tv, td = geom_tail(B, b, h)
        v, d = horner(y, raw(h))
        cols.append((wrap(v) + ball(tv), wrap(d) + ball(td)))
    return cols


def f_start(A):
    """f, f' at r = 1/2 from f = sum c_n r^(2n+2), |c_n| <= A 4^-n."""
    M = 50
    c = [A]
    sq = []
    for n in range(1, M):
        s = -c[n - 1]
        if n >= 3:
            m = n - 3
            sq.append(sum((c[i] * c[m - i] for i in range(m + 1)), iv.mpf(0)))
            s += sum((sq[i] * c[m - i] for i in range(m + 1)), iv.mpf(0))
        c.append(s / (4 * n * (n + 2)))
    need(A.b < 0.16, "start")
    need((up(sum((abs(x) for x in c[1:]), iv.mpf(0))) + iv.mpf(4) ** (1 - M)).b
         < A.a, "f > 0 on (0, 1/2]")
    r = iv.mpf(R0)
    f = sum((c[n] * r ** (2 * n + 2) for n in range(M)), iv.mpf(0))
    p = sum((c[n] * (2 * n + 2) * r ** (2 * n + 1) for n in range(M)),
            iv.mpf(0))
    tail = up(A * iv.mpf(16) ** (-M) * (2 * M + 2) * 2)
    return f + ball(tail), p + ball(tail), c


def dA_start(A):
    """d(f,f')/dA at r = 1/2; NOT rigorous, used only by the Newton search."""
    e = iv.mpf(10) ** (-12)
    a, b = f_start(iv.mpf(A.mid) + e), f_start(iv.mpf(A.mid) - e)
    return [iv.mpf(((a[i] - b[i]) / (2 * e)).mid) for i in (0, 1)]


def f_run(A, stop, keep=False, sens=False, classify=None):
    """Follow f_A.  A may be an interval: the result covers all A in it."""
    f0, p0, c = f_start(A)
    r, data = R0, []
    dv = dA_start(A) if sens else None
    while r < stop:
        beta, h = beta_h(r)
        if r >= R1:
            beta, h = 1.0, 0.25
        fm, pm = iv.mpf(f0.mid), iv.mpf(p0.mid)
        cf, F = f_coeffs(r, f0, p0)                  # over the whole box
        C = f_majorant(r, cf, beta)
        Fn = f_norm(F, C, beta)
        J = var_step(r, F, beta, h, Fn)
        cm, _ = f_coeffs(r, fm, pm)                  # centre
        Cm = f_majorant(r, cm, beta)
        tv, td = geom_tail(Cm / (T + 2) ** 2, iv.mpf(beta), h)
        td = up(td * iv.mpf(2))
        v, d = horner(cm, raw(h))
        # positivity of f on the whole step
        osc = sum((up(abs(wrap(x))) * iv.mpf(h) ** n
                   for n, x in enumerate(cf) if n), iv.mpf(0)) + up(
                       C * iv.mpf(beta * h) ** (T + 1) * 2)
        need((f0 - up(osc)).a > 0, "positivity of f in a step")
        if keep:
            data.append((r, h, beta, F, Fn))
        df, dp = f0 - fm, p0 - pm
        f0, p0 = (wrap(v) + ball(tv) + J[0][0] * df + J[1][0] * dp,
                  wrap(d) + ball(td) + J[0][1] * df + J[1][1] * dp)
        if sens:
            dv = [iv.mpf((J[0][i] * dv[0] + J[1][i] * dv[1]).mid)
                  for i in (0, 1)]
        r += h
        if classify and f0.a > 1:
            return "above", r
        if classify and p0.b < 0:
            return "below", r
    if classify:
        return "undecided", r
    return f0, p0, c, data, dv


# --------------------------------------------------------- algebraic tail of f
def tail_coeffs():
    a = [Fraction(1)]
    for n in range(1, NG + 1):
        s = sum(a[i] * a[j] * a[n - i - j] for i in range(n) for j in range(n)
                if 0 <= n - i - j < n)
        a.append((((2 * n - 2) ** 2 - 4) * a[n - 1] - s) / 2)
    return a


def poly_mul(a, b):
    c = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return c


def tail(fR):
    """DEL with |f - g| <= DEL r^-8 for r >= R1, and phi = g^2 - 1."""
    a = tail_coeffs()
    need(all(x < 0 for x in a[1:]), "tail signs")   # so g increases in r
    g2 = poly_mul(a, a)
    g3 = poly_mul(g2, a)
    # residual g'' + g'/r - 4g/r^2 + g - g^3, as a polynomial in r^-2
    res = [Fraction(0)] * (3 * NG + 1)
    for n, x in enumerate(a):
        res[n] += x
        res[n + 1] += x * (4 * n * n - 4)
    for n, x in enumerate(g3):
        res[n] -= x
    need(all(x == 0 for x in res[:NG + 1]), "formal series")
    y = 1 / iv.mpf(R1) ** 2
    g = sum((frac(x) * y ** n for n, x in enumerate(a)), iv.mpf(0))
    gap = up(abs(fR - g))
    d = up(gap * iv.mpf("1.01"))
    rho = up(sum((abs(frac(x)) * y ** n for n, x in enumerate(res)),
                 iv.mpf(0)))
    margin = 3 * g * g - 1 - 60 * y - 3 * g * d - d * d
    need(margin.a > 0 and (margin * d - rho).a > 0, "tail barrier")
    zo = 3 * (g - d) ** 2 - 1
    need((g - d).a > 0 and zo.a > 0, "tail zero-order coefficient")
    print("tail at r=20: |f-g| <=", nst(gap, 5, "U"), " margin >=",
          nst(margin.a, 6, "D"), " zero-order coeff >=",
          nst(zo.a, 8, "D"))
    return up(d * iv.mpf(R1) ** 8), g2


def tail_F(r0, g2, beta):
    """Taylor coefficients of g^2 at r0 and a bound of sum |F_n| beta^-n."""
    y = 1 / iv.mpf(r0)
    F = [iv.mpf(0)] * (T + 1)
    for j, x in enumerate(g2):
        t = frac(x) * y ** (2 * j)
        for n in range(T + 1):
            F[n] += t
            t = -t * (2 * j + n) * y / (n + 1)
    s = iv.mpf(r0) - 1 / iv.mpf(beta)
    Fn = up(sum((abs(frac(x)) / s ** (2 * j) for j, x in enumerate(g2)),
                iv.mpf(0)))
    return [x._mpi_ for x in F], Fn


# -------------------------------------------------------------- linear system
def lin_step(r0, h, beta, F, Fn, om, eta):
    """4x4 transition matrix for (U,U',V,V') over [r0,r0+h].

    eta bounds |f^2 - F| on the step (zero when F already encloses f^2)."""
    wr, wi = om.real._mpi_, om.imag._mpi_
    r = iv.mpf(r0)
    r2, two = raw(r * r), raw(2 * r)
    b = iv.mpf(beta)
    p1 = raw(1 + om.real)
    m1 = raw(om.real - 1)
    x15, x25 = iv.mpf(63) / 4, iv.mpf(1) / 4
    amag = mag(om)
    cols = []

    def comb(c1, a, c2, bb):
        return mpi_add(mpi_mul(c1, a, PR), mpi_mul(c2, bb, PR), PR)

    t2, t1 = raw(2), raw(1)
    for col in range(4):
        # X[0..3] = Re U, Im U, Re V, Im V ; Q = r^2-free right-hand sides
        X = [[ZERO, ZERO] for _ in range(4)]
        X[0 if col < 2 else 2][col % 2] = raw(1)
        Q = [[], [], [], []]
        for n in range(T - 1):
            S = [conv(F, X[i], n) for i in range(4)]
            u, ui, v, vi = (X[i][n] for i in range(4))
            q0 = mpi_add(comb(t2, S[0], t1, S[2]),
                         mpi_sub(mpi_mul(wi, ui, PR), mpi_mul(p1, u, PR), PR),
                         PR)
            q1 = mpi_sub(comb(t2, S[1], t1, S[3]), comb(p1, ui, wi, u), PR)
            q2 = mpi_add(comb(t1, S[0], t2, S[2]),
                         mpi_sub(mpi_mul(m1, v, PR), mpi_mul(wi, vi, PR), PR),
                         PR)
            q3 = mpi_add(comb(t1, S[1], t2, S[3]), comb(m1, vi, wi, v), PR)
            den = r * r * ((n + 2) * (n + 1))
            k1 = raw(r * (2 * n * (n + 1)))
            for i, q in enumerate((q0, q1, q2, q3)):
                Q[i].append(q)
                s = mpi_mul(r2, q, PR)
                if n >= 1:
                    s = mpi_add(s, mpi_mul(two, Q[i][n - 1], PR), PR)
                if n >= 2:
                    s = mpi_add(s, Q[i][n - 2], PR)
                s = mpi_sub(s, mpi_mul(k1, X[i][n + 1], PR), PR)
                k0 = (x15 if i < 2 else -x25) - n * (n - 1)
                s = mpi_add(s, mpi_mul(k0._mpi_, X[i][n], PR), PR)
                X[i].append((wrap(s) / den)._mpi_)
        n, z = T - 1, 1 / (b * r)
        mg = [[up(iv.sqrt(wrap(X[i][m]) ** 2 + wrap(X[i + 1][m]) ** 2))
               for m in range(T + 1)] for i in (0, 2)]
        B = sup(mg[i][m] / b ** m for i in (0, 1) for m in range(T + 1))
        q = 2 * z + z * z + (3 * Fn + 1 + amag) * (1 + z) ** 2 \
            / (b * b * n * (n + 1))
        need(q.b < 1, "linear majorant at r=%s: %s" % (r0, q))
        tv, td = geom_tail(B, b, h)
        ev, ed = tv, td
        if eta is not None:
            # x'' <= a x + c for the error caused by replacing f^2 by g^2
            xm = up(sup(sum((mg[i][m] * iv.mpf(h) ** m
                             for m in range(T + 1)), iv.mpf(0))
                        for i in (0, 1)) + tv)
            a = up(x15 / (r * r) + 3 + 1 + amag)
            c = up(3 * eta * xm)
            q = iv.sqrt(a)
            ch = (iv.exp(q * h) + iv.exp(-q * h)) / 2
            sh = (iv.exp(q * h) - iv.exp(-q * h)) / 2
            ev, ed = up(ev + c / a * (ch - 1)), up(ed + c / q * sh)
        out = []
        for i in (0, 2):
            v, d = horner(X[i], raw(h))
            vi, di = horner(X[i + 1], raw(h))
            out.append(iv.mpc(wrap(v), wrap(vi)) + cball(ev))
            out.append(iv.mpc(wrap(d), wrap(di)) + cball(ed))
        cols.append(out)
    return [[cols[j][i] for j in range(4)] for i in range(4)]


PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
SIGNS = [1, -1, 1, 1, -1, 1]     # L ^ w = sum sign_p L_p w_(5-p)


def lift(M, L):
    """Action of a 4x4 matrix on a 2-form."""
    out = []
    for (i, j) in PAIRS:
        s = iv.mpc(0, 0)
        for p, (a, b) in enumerate(PAIRS):
            s += (M[i][a] * M[j][b] - M[i][b] * M[j][a]) * L[p]
        out.append(s)
    return out


def matmul(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(4)), iv.mpc(0, 0))
             for j in range(4)] for i in range(4)]


def wedge(x, y):
    return [x[i] * y[j] - x[j] * y[i] for (i, j) in PAIRS]


def pair(L, w):
    return sum((SIGNS[p] * L[p] * w[5 - p] for p in range(6)), iv.mpc(0, 0))


def lin_start(c, om):
    """2-form of the regular solutions at r = 1/2 (|u_n|,|v_n| <= 1)."""
    M = 50
    need((mag(om) + iv.mpf("0.2")).b < 2, "start: |omega|")
    F = [sum((c[i] * c[j - i] for i in range(j + 1)), iv.mpf(0))
         for j in range(M)]
    r = iv.mpf(R0)
    root = iv.sqrt(r)
    vecs = []
    zero = iv.mpc(0, 0)
    for init in ((1, 0), (0, 1)):
        u, v = [iv.mpc(init[0], 0)], [iv.mpc(init[1], 0)]

        def cv(x, m):
            return sum((x[m - j] * F[j] for j in range(m + 1)), zero)
        for n in range(1, M):
            a = -(1 + om) * u[n - 1] + 2 * cv(u, n - 3) + cv(v, n - 1)
            b = (om - 1) * v[n - 1] + 2 * cv(v, n - 3) + cv(u, n - 5)
            u.append(a / (4 * n * n + 16 * n))
            v.append(b / (4 * n * n))
        su = sum((u[n] * r ** (2 * n + 4) for n in range(M)), zero)
        du = sum((u[n] * (2 * n + 4) * r ** (2 * n + 3) for n in range(M)),
                 zero)
        sv = sum((v[n] * r ** (2 * n) for n in range(M)), zero)
        dv = sum((v[n] * (2 * n) * r ** (2 * n - 1) for n in range(1, M)),
                 zero)
        t = cball(iv.mpf(4) ** (-M) * (2 * M + 4) * 4)
        su, du, sv, dv = su + t, du + t, sv + t, dv + t
        vecs.append([root * su, root * (du + su / (2 * r)),
                     root * sv, root * (dv + sv / (2 * r))])
    return wedge(*vecs)


# -------------------------------------------------------------- modes at infinity
class Modes:
    def __init__(s, om):
        s.om = om
        s.Q = csqrt(1 + om * om)
        s.k = csqrt(s.Q - 1)
        s.K = csqrt(s.Q + 1)
        s.ik = iv.mpc(-s.k.imag, s.k.real)
        Q = s.Q
        s.P = [[iv.mpc(1, 0), iv.mpc(1, 0)], [om - Q, om + Q]]
        s.Pi = [[(om + Q) / (2 * Q), -1 / (2 * Q)],
                [(Q - om) / (2 * Q), 1 / (2 * Q)]]

    def conj2(s, M):
        """P^-1 M P for a real 2x2 matrix M."""
        t = [[sum((s.P[k][j] * M[i][k] for k in (0, 1)), iv.mpc(0, 0))
              for j in (0, 1)] for i in (0, 1)]
        return [[s.Pi[i][0] * t[0][j] + s.Pi[i][1] * t[1][j]
                 for j in (0, 1)] for i in (0, 1)]

    def to_modes(s):
        """(U,U',V,V') -> (s+, s-, f+, f-)."""
        rows = []
        for i, lam in ((0, s.ik), (1, s.K)):
            for sg in (1, -1):
                a = [s.Pi[i][0] / 2, sg * s.Pi[i][0] / (2 * lam),
                     s.Pi[i][1] / 2, sg * s.Pi[i][1] / (2 * lam)]
                rows.append(a)
        return rows

    def from_modes(s):
        cols = []
        for i, lam in ((0, s.ik), (1, s.K)):
            for sg in (1, -1):
                cols.append([s.P[0][i], sg * lam * s.P[0][i],
                             s.P[1][i], sg * lam * s.P[1][i]])
        return [[cols[j][i] for j in range(4)] for i in range(4)]


def nrm(M):
    return up(sup([abs(M[0][0]) + abs(M[0][1]), abs(M[1][0]) + abs(M[1][1])]))


def potentials(md, g2):
    """W_j of Y'' = Lambda Y + sum_j W_j r^-2j Y (f^2 replaced by g^2)."""
    W = [None]
    for j in range(1, len(g2)):
        p = frac(g2[j])
        M = [[2 * p, p], [p, 2 * p]]
        if j == 1:
            M[0][0] += iv.mpf(63) / 4
            M[1][1] -= iv.mpf(1) / 4
        W.append(md.conj2(M))
    return W


def jost(md, g2, DEL, rigorous):
    """Decaying solutions at r = R2 with exp(lam r) divided out, in modes.

    Returns (exact truncated data, error bounds) - the lemma of Section 4 of the paper."""
    W = potentials(md, g2)
    JW = len(W) - 1
    R = iv.mpf(R2)
    N2 = nrm(md.conj2([[iv.mpf(2), iv.mpf(1)], [iv.mpf(1), iv.mpf(2)]]))
    qtot = up(sum((nrm(W[j]) * R ** (2 - 2 * j) for j in range(1, JW + 1)),
                  iv.mpf(0)) + 2 * N2 * DEL * R ** (-6))
    zero = iv.mpc(0, 0)
    Lam = [1 - md.Q, 1 + md.Q]
    out, errs = [], []
    for i, lam in ((0, md.ik), (1, -md.K)):
        o = 1 - i
        dl = Lam[i] - Lam[o]
        c = [[zero, zero] for _ in range(NJ + 1)]
        c[0][i] = iv.mpc(1, 0)

        def wc(m, comp, c=c):
            s = zero
            for j in range(1, JW + 1):
                n = m - 2 * j
                if 0 <= n <= NJ:
                    s += W[j][comp][0] * c[n][0] + W[j][comp][1] * c[n][1]
            return s
        for m in range(1, NJ + 2):
            if m >= 2:
                c[m - 1][i] = ((m - 2) * (m - 1) * c[m - 2][i] - wc(m, i)) \
                    / (2 * (m - 1) * lam)
            if m <= NJ:
                t = 2 * (m - 1) * lam * c[m - 1][o] + wc(m, o)
                if m >= 2:
                    t -= (m - 2) * (m - 1) * c[m - 2][o]
                c[m][o] = t / dl
        y = [sum((c[n][q] * R ** (-n) for n in range(NJ + 1)), zero)
             for q in (0, 1)]
        dy = [lam * y[q] - sum((n * c[n][q] * R ** (-n - 1)
                                for n in range(1, NJ + 1)), zero)
              for q in (0, 1)]
        out.append(modes_of(md, y, dy))
        if not rigorous:
            continue
        # residual, order by order (orders above NJ; main order NJ+1 is solved)
        res = iv.mpf(0)
        for m in range(NJ + 1, NJ + 2 * JW + 1):
            worst = iv.mpf(0)
            for q in (0, 1):
                t = -wc(m, q)
                if m == NJ + 1:
                    if q == i:
                        continue
                    t += -2 * NJ * lam * c[NJ][q] \
                        + (NJ - 1) * NJ * c[NJ - 1][q]
                if m == NJ + 2:
                    t += NJ * (NJ + 1) * c[NJ][q]
                worst = sup([worst, abs(t)])
            res += worst * R ** (8 - m)
        big = sup(sum((abs(c[n][q]) * R ** (-n) for n in range(NJ + 1)),
                      iv.mpf(0)) for q in (0, 1))
        res = up(res + 2 * N2 * DEL * big)
        ka, Ka = lo(abs(md.k)), lo(abs(md.K))
        ReK, Imk = lo(md.K.real), up(md.k.imag)
        need(lo(md.k.imag).a > 0, "Im k > 0 on B")
        if i == 0:
            g = ReK - Imk - 8 / R
            need(g.a > 0, "Jost gap")
            sm = 1 / ReK + 1 / g
            # componentwise constants in units of r^-6 at r >= R
            val = [1 / (7 * R * ka), sm / (2 * Ka * R * R)]
            der = [1 / (7 * R), sm / (2 * R * R)]
        else:
            g = ReK - Imk
            need(g.a > 0, "Jost gap")
            val = [1 / (ka * g * R * R), 1 / (7 * R * Ka)]
            der = [1 / (g * R * R), 1 / (7 * R)]
        th = up(sup(val) * qtot)
        need(th.b < 0.9, "Jost contraction")
        E = up(sup(val) * res / (1 - th))
        G = up(qtot * E + res)
        ev = [up(v * G * R ** (-6)) for v in val]
        ed = [up(v * G * R ** (-6)) for v in der]
        print("  Jost %s: contraction %s, error at r=60 <= %s" % (
            "slow" if i == 0 else "fast", nst(th.b, 4, "U"),
            nst(sup(ev + ed).b, 4, "U")))
        e = [up((ev[0] + ed[0] / ka) / 2)] * 2 + [up((ev[1] + ed[1] / Ka) / 2)] * 2
        errs.append(e)
    return out, errs


def modes_of(md, y, dy):
    a, b = dy[0] / md.ik, dy[1] / md.K
    return [(y[0] + a) / 2, (y[0] - a) / 2, (y[1] + b) / 2, (y[1] - b) / 2]


# ------------------------------------------------------------------ evaluation
def phases(md, r, sign):
    """exp(sign i th_j r), th = (Re k, -Re k, 0, 0) in mode order; the four
    numbers th_j are thin intervals because omega is a point here."""
    t = md.k.real * iv.mpf(r)
    c, s = iv.cos(t), iv.sin(t)
    return [iv.mpc(c, sign * s), iv.mpc(c, -sign * s), iv.mpc(1, 0),
            iv.mpc(1, 0)]


def two_form_at_R2(om, c, prof, outer, DEL):
    L = lin_start(c, om)
    for (r, h, beta, F, Fn) in prof:
        L = lift(lin_step(r, h, beta, F, Fn, om, None), L)
    md = Modes(om)
    S, Si = md.from_modes(), md.to_modes()
    L = lift(Si, L)
    a = phases(md, R1, -1)
    L = [a[i] * a[j] * L[p] for p, (i, j) in enumerate(PAIRS)]
    for (r, h, beta, F, Fn) in outer:
        eta = up(2 * DEL / iv.mpf(r) ** 8)
        M = matmul(Si, matmul(lin_step(r, h, beta, F, Fn, om, eta), S))
        # carry x_i exp(-i th_i r) instead of x_i: without this the boxes
        # are rotated by e^{i Re(k) h} in every step and grow each time
        a, b = phases(md, r + h, -1), phases(md, r, 1)
        L = lift([[a[i] * M[i][j] * b[j] for j in range(4)]
                  for i in range(4)], L)
    a = phases(md, R2, 1)
    return md, [a[i] * a[j] * L[p] for p, (i, j) in enumerate(PAIRS)]


def fro(v):
    return up(iv.sqrt(sum((mag(x) ** 2 for x in v), iv.mpf(0))))


def crude_bound(c, g2, DEL):
    """M_p with |L_p(R2,omega)| <= M for |omega-W0| <= RHO, and same for D."""
    om = iv.mpc(W0[0] + ball(RHO), W0[1] + ball(RHO))
    md = Modes(om)
    L0 = lin_start(c, om)
    a2 = iv.mpf("3.6")
    a = iv.sqrt(a2)
    # weights (aU, U', aV, V'): positivity of a^2 + Re A for 1/2 <= r <= 20
    t = a2 - 1 - 1 - up(abs(om.real))       # -1/(4r^2) >= -1
    need(t.a > 0, "positive definiteness")  # diag >= t+2F, off-diag F
    wt = [a, iv.mpf(1), a, iv.mpf(1)]
    n0 = fro([L0[p] * wt[i] * wt[j] for p, (i, j) in enumerate(PAIRS)])
    mu = (2 * a2 + 2 + 2 * up(abs(om.imag))) / (2 * a)
    integ = mu * (iv.mpf(R1) - R0) + iv.mpf(31) / 2 / (2 * a) \
        * (1 / iv.mpf(R0) - 1 / iv.mpf(R1))
    n1 = up(n0 * iv.exp(integ))             # weights >= 1, so also unweighted
    Si = md.to_modes()
    fs = up(iv.sqrt(sum((mag(x) ** 2 for row in Si for x in row), iv.mpf(0))))
    n1 = up(n1 * fs * fs)
    W = potentials(md, g2)
    N2 = nrm(md.conj2([[iv.mpf(2), iv.mpf(1)], [iv.mpf(1), iv.mpf(2)]]))
    kap = [lo(abs(md.k)), lo(abs(md.K))]
    s = iv.mpf(0)
    for i in (0, 1):
        for j in (0, 1):
            e = sum((mag(W[m][i][j]) * iv.mpf(R1) ** (2 - 2 * m)
                     for m in range(1, len(W))), iv.mpf(0)) \
                + 2 * N2 * DEL * iv.mpf(R1) ** (-6)
            s += (e / kap[i]) ** 2
    nn = up(iv.sqrt(s))                     # |N(r)|_F <= nn/r^2
    integ = (up(md.K.real) + up(abs(md.k.imag))) * (iv.mpf(R2) - R1) \
        + 2 * nn * (1 / iv.mpf(R1) - 1 / iv.mpf(R2))
    ML = up(n1 * iv.exp(integ))
    (ws, wf), _ = jost(md, g2, DEL, False)
    MD = up(ML * fro(ws) * fro(wf) * 2)
    return ML, MD


def taylor(samples, M):
    """Coefficients d_0..d_(NS-1) with aliasing error |d_l| <= M RHO^-l."""
    x = up(SRAD / RHO)
    ali = up(x ** NS / (1 - x ** NS))
    d = []
    for n in range(NS):
        s = iv.mpc(0, 0)
        for j in range(NS):
            s += samples[j] * root_of_unity(-j * n)
        s = s / (NS * SRAD ** n)
        d.append(s + cball(M * RHO ** (-n) * ali))
    rem = up(M * x ** NS / (1 - x))
    return d, rem


def root_of_unity(m):
    t = 2 * iv.pi * (m % NS) / NS
    return iv.mpc(iv.cos(t), iv.sin(t))


def peval(d, z):
    s = iv.mpc(0, 0)
    for x in reversed(d):
        s = s * z + x
    return s


def arg(z):
    """Argument of a box that avoids the closed negative real axis."""
    x, y = z.real, z.imag
    if x.a > 0:
        return iv.atan2(y, x)
    if y.a > 0:
        return iv.pi / 2 - iv.atan2(x, y)
    need(y.b < 0, "argument undefined")
    return -iv.pi / 2 + iv.atan2(x, -y)


def winding(d, err, path):
    """Winding number of D along a closed path cut into arcs.

    The boxes d_n are replaced by their midpoints; the total change eps on
    |z| <= SRAD is carried by the test that eps < |polynomial| on each arc
    (Rouche), so it does not enter the sum of the arguments."""
    mid = [iv.mpc(iv.mpf(x.real.mid), iv.mpf(x.imag.mid)) for x in d]
    eps = up(err + sum((mag(x - y) * SRAD ** n
                        for n, (x, y) in enumerate(zip(d, mid))), iv.mpf(0)))
    d = mid
    tot, low = iv.mpf(0), None
    n = len(path)
    for j in range(n):
        p, q = path[j][0], path[(j + 1) % n][0]
        arc = peval(d, path[j][1]) + cball(eps)
        m = iv.sqrt(arc.real ** 2 + arc.imag ** 2)
        need(m.a > 0 and (arc.real.a > 0 or arc.real.b < 0 or arc.imag.a > 0
                          or arc.imag.b < 0), "0 on the contour")
        low = m.a if low is None else min(low, m.a)
        a, b = peval(d, p), peval(d, q)
        # both ends lie in the convex box "arc", which misses 0
        tot += arg(b / a)
    return tot / (2 * iv.pi), low


def circle(N):
    out = []
    for j in range(N):
        t = 2 * iv.pi * j / N
        u = 2 * iv.pi * iv.mpf([j, j + 1]) / N
        out.append((iv.mpc(SRAD * iv.cos(t), SRAD * iv.sin(t)),
                    iv.mpc(SRAD * iv.cos(u), SRAD * iv.sin(u))))
    return out


def square(N):
    a = iv.mpf("0.001")
    c = [(1, -1), (1, 1), (-1, 1), (-1, -1)]
    out = []
    for s in range(4):
        (x0, y0), (x1, y1) = c[s], c[(s + 1) % 4]
        for j in range(N):
            def pt(t):
                return iv.mpc(a * (x0 + (x1 - x0) * t),
                              a * (y0 + (y1 - y0) * t))
            out.append((pt(iv.mpf(j) / N), pt(iv.mpf([j, j + 1]) / N)))
    return out


def find_A():
    """Newton search for A* (not rigorous; only proposes the bracket)."""
    a = tail_coeffs()
    A = iv.mpf("0.1531")
    for R in (4.0, 6.0, 8.0, 10.0, 12.0, 14.0, 17.0, 20.0, 24.0, 28.0, 28.0):
        f, p, _, _, dv = f_run(A, R, sens=True)
        m = 3 if R < 12 else (6 if R < 20 else NG)
        g = sum((frac(a[n]) / iv.mpf(R) ** (2 * n) for n in range(m + 1)),
                iv.mpf(0))
        A = iv.mpf((A - (f - g) / dv[0]).mid)
    return A


def nst(x, n=25, way="N"):
    """n digits of a point or thin interval; way U / D rounds up / down."""
    x = mp.mpf(x._mpi_[0]) if hasattr(x, "_mpi_") else x
    mode = {"N": decimal.ROUND_HALF_EVEN, "U": decimal.ROUND_CEILING,
            "D": decimal.ROUND_FLOOR}[way]
    ctx = decimal.Context(prec=n, rounding=mode)
    return str(ctx.create_decimal(mpmath.nstr(x, 40)).normalize(ctx))


def two_procs(fn, n):
    """[fn(0), ..., fn(n-1)], computed by two forked processes."""
    def work(q, conn):
        try:
            conn.send([fn(j) for j in range(q, n, 2)])
        except Fail as e:
            conn.send(e)
    ctx = multiprocessing.get_context("fork")
    out = [None] * n
    jobs = []
    for q in (0, 1):
        a, b = ctx.Pipe(False)
        p = ctx.Process(target=work, args=(q, b))
        p.start()
        b.close()
        jobs.append((q, a, p))
    for q, a, p in jobs:
        got = a.recv()
        p.join()
        if isinstance(got, Fail):
            raise got
        out[q::2] = got
    return out


def main():
    t0 = time.time()
    print("independent verifier: mpmath", mpmath.__version__, "iv.dps =", iv.dps)
    A = find_A()
    dA = iv.mpf(10) ** (-24)
    lowA, highA = lo(A - dA), up(A + dA)
    (kl, rl), (kh, rh) = two_procs(
        lambda q: f_run((lowA, highA)[q], 48.0, classify=True), 2)
    need(kl == "below" and kh == "above", "bracket of A*: %s %s" % (kl, kh))
    Abox = iv.mpf([lowA.a, highA.b])
    print("A* in [%s, %s]" % (nst(lowA, 27, "D"), nst(highA, 27, "U")))
    print("  lower end turns down before r=%s, upper end passes 1 before r=%s"
          % (rl, rh))
    fR, pR, c, prof, _ = f_run(Abox, R1, keep=True)
    print("f(20) =", nst(fR.mid, 18), "width",
          nst(fR.delta.b, 3, "U"))
    DEL, g2 = tail(fR)
    outer, r = [], R1
    while r < R2:
        beta, h = beta_h(r)
        F, Fn = tail_F(r, g2, beta)
        outer.append((r, h, beta, F, Fn))
        r += h
    print("profile done, %.1f s" % (time.time() - t0), flush=True)

    omB = iv.mpc(W0[0] + ball(SRAD), W0[1] + ball(SRAD))
    mdB = Modes(omB)
    wB, eB = jost(mdB, g2, DEL, True)
    ML, MD = crude_bound(c, g2, DEL)
    print("crude bounds on |omega-W0| <= 0.1: |L| <=", nst(ML.b, 4, "U"),
          " |D| <=", nst(MD.b, 4, "U"))

    def evaluate(j):
        z = root_of_unity(j) * SRAD
        om = iv.mpc(W0[0] + z.real, W0[1] + z.imag)
        md, L = two_form_at_R2(om, c, prof, outer, DEL)
        (ws, wf), _ = jost(md, g2, DEL, False)
        return [(x.real._mpi_, x.imag._mpi_)
                for x in [pair(L, wedge(ws, wf))] + L]
    vals = [[iv.mpc(iv.make_mpf(a), iv.make_mpf(b)) for a, b in v]
            for v in two_procs(evaluate, NS)]
    Ds, Ls = [v[0] for v in vals], [v[1:] for v in vals]
    print("%d point evaluations done, %.1f s" % (NS, time.time() - t0),
          flush=True)
    # sup over B of the 2-form, then the effect of the Jost remainders on D
    Lsup = []
    for p in range(6):
        d, rem = taylor([L[p] for L in Ls], ML)
        Lsup.append(up(sum((mag(d[n]) * SRAD ** n for n in range(NS)),
                           iv.mpf(0)) + rem))
    dw = []
    a, b = [mag(x) for x in wB[0]], [mag(x) for x in wB[1]]
    ea, eb = eB
    for (i, j) in PAIRS:
        dw.append(up(a[i] * eb[j] + ea[i] * b[j] + ea[i] * eb[j]
                     + a[j] * eb[i] + ea[j] * b[i] + ea[j] * eb[i]))
    err = up(sum((Lsup[p] * dw[5 - p] for p in range(6)), iv.mpf(0)))
    d, rem = taylor(Ds, MD)
    err = up(err + rem)
    # normalise by |d_1| radius to print comparable numbers
    n1 = lo(abs(d[1]))
    need(n1.a > 0, "D_1")
    print("zero of the linear part: |D_0/D_1| =",
          nst((abs(d[0]) / abs(d[1])).mid, 12))
    print("ball |D - Taylor polynomial| / (|D_1| r_B) <=",
          nst((err / (n1 * SRAD)).b, 4, "U"))
    rest = up(abs(d[0]) + sum((abs(d[n]) * SRAD ** n for n in range(2, NS)),
                              iv.mpf(0)) + err)
    ratio = up(rest / (n1 * SRAD))
    need(ratio.b < 1, "Rouche: %s" % ratio)
    print("Rouche on |omega-W0| = 0.0015: other terms / linear term <= %s < 1"
          % nst(ratio.b, 8, "U"))
    for name, path in (("circle radius 0.0015, 256 arcs", circle(256)),
                       ("square half-width 0.001, 256 cells", square(64))):
        w, low = winding(d, err, path)
        need(w.a > 0.5 and w.b < 1.5, "winding %s" % w)
        print("winding on %s: in [%s, %s], min |D|/(|D_1| r_B) >= %s" % (
            name, nst(w.a, 15, "D"), nst(w.b, 15, "U"),
            nst((iv.mpf(low) / up(abs(d[1]) * SRAD)).a, 6, "D")))
    z = cball(SRAD)
    for _ in range(60):
        s = iv.mpc(0, 0)
        for x in reversed(d[2:]):
            s = s * z + x
        new = -(d[0] + s * z * z + cball(err)) / d[1]
        def cut(p, q):
            return iv.mpf([max(p.a, q.a), min(p.b, q.b)])
        z = iv.mpc(cut(z.real, new.real), cut(z.imag, new.imag))
    wr, wi = W0[0] + z.real, W0[1] + z.imag
    cr, ci = wr.mid, wi.mid
    rad = up(iv.sqrt((iv.mpf(wr.delta) / 2) ** 2 + (iv.mpf(wi.delta) / 2) ** 2))
    print("omega* = %s + %s i, radius <= %s" % (
        nst(cr, 18), nst(ci, 18), nst(rad.b, 4, "U")))
    # the statement printed by the C certifier, as a claim to be tested
    dist = iv.sqrt((wr - iv.mpf("0.43939659255855656")) ** 2
                   + (wi - iv.mpf("0.0024280461570040644")) ** 2)
    need(dist.b < iv.mpf("1.0763e-7").a, "outside the certified disc of the C")
    print("distance to the centre certified in C: <= %s (< 1.0763e-7)"
          % nst(dist.b, 6, "U"))
    need(wi.a > 0, "instability")
    print("Im omega* >=", nst(wi.a, 15, "D"))
    print("INDEPENDENTLY VERIFIED: exactly one eigenvalue in "
          "|omega - (0.43897+0.00243i)| < 0.0015, and it is unstable")
    print("time %.1f s" % (time.time() - t0), file=sys.stderr)


if __name__ == "__main__":
    try:
        main()
    except Fail as e:
        print("NOT VERIFIED:", e)
        sys.exit(1)
