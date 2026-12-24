/* gp_deg2_evans_cert.c
 *
 * Interval certifier: the degree-2 Gross-Pitaevskii vortex on the whole plane
 * has exactly one m=2 eigenvalue omega in the disc |omega - W0| < RHO, and that
 * disc lies in Im omega > 0.  The mathematics is in
 * ../paper.md (Sections 2 to 6).
 *
 * Arithmetic: SSE2 binary64 only, MXCSR set to round up once at start and never
 * changed before output.  No libm, no FMA, no sqrt instruction, no x87.
 * Two number types:
 *   iv : real interval [lo,hi], lower ends computed as -(upward of negation)
 *   tm : polynomial in zeta=(omega-W0)/RHO with POINT complex coefficients plus
 *        one error radius e, valid for the sup over |zeta|<=1.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define TINY 1e-280
#define U52 2.220446049250313e-16
#define P 8          /* degree in zeta */
#define T 20         /* Taylor order in r */

#ifndef RINF
#define RINF 40
#endif
#ifndef R1
#define R1 14
#endif

static void round_up(void) {
    unsigned cs = 0;
    __asm__ volatile("stmxcsr %0" : "=m"(cs));
    cs = (cs & ~0x6000u) | 0x4000u;      /* RC = 10b : toward +inf */
    __asm__ volatile("ldmxcsr %0" : : "m"(cs));
}
static void round_near(void) {
    unsigned cs = 0;
    __asm__ volatile("stmxcsr %0" : "=m"(cs));
    cs &= ~0x6000u;
    __asm__ volatile("ldmxcsr %0" : : "m"(cs));
}
static void die(const char *s) { printf("FAIL: %s\n", s); exit(1); }
static double dabs(double x) { return x < 0 ? -x : x; }
static double dmax(double a, double b) { return a > b ? a : b; }
static double dmin(double a, double b) { return a < b ? a : b; }

/* ---------- real intervals ---------- */
typedef struct { double lo, hi; } iv;
static iv I(double a) { iv r = { a, a }; return r; }
static iv I2(double a, double b) { iv r = { a, b }; return r; }
static iv iadd(iv a, iv b) { return I2(-((-a.lo) + (-b.lo)), a.hi + b.hi); }
static iv ineg(iv a) { return I2(-a.hi, -a.lo); }
static iv isub(iv a, iv b) { return iadd(a, ineg(b)); }
static iv imul(iv a, iv b) {
    double h = dmax(dmax(a.lo * b.lo, a.lo * b.hi), dmax(a.hi * b.lo, a.hi * b.hi));
    double l = dmax(dmax((-a.lo) * b.lo, (-a.lo) * b.hi), dmax((-a.hi) * b.lo, (-a.hi) * b.hi));
    return I2(-(l + TINY), h + TINY);
}
static iv iinv(iv a) {
    if (!(a.lo > 0)) die("interval inverse of nonpositive");
    return I2(-((-1.0) / a.hi), 1.0 / a.lo);
}
static iv idivi(iv a, double n) { return imul(a, iinv(I(n))); }
static double imag_(iv a) { return dmax(dabs(a.lo), dabs(a.hi)); }
static iv ihull(iv a, iv b) { return I2(dmin(a.lo, b.lo), dmax(a.hi, b.hi)); }
static double imid(iv a) { return 0.5 * a.lo + 0.5 * a.hi; }
static double irad(iv a) { double m = imid(a); return dmax(a.hi + (-m), m + (-a.lo)); }
static iv iball(iv a, double r) { return I2(-((-a.lo) + r), a.hi + r); }

/* ---------- models in zeta ---------- */
typedef struct { double re, im; } cd;
typedef struct { cd c[P + 1]; double e; } tm;
static double n1(cd a) { return dabs(a.re) + dabs(a.im); }                /* >= |a| */
static double n2(cd a) { double x = dabs(a.re), y = dabs(a.im);           /* >= |a| */
    return x > y ? x + 0.5 * y : y + 0.5 * x; }
static double nlo(cd a) { double x = dabs(a.re), y = dabs(a.im);          /* <= |a| */
    double s = -((-0.70703125) * x + (-0.70703125) * y);
    return dmax(dmax(x, y), s); }
static double tn1(const tm *a) { double s = 0; for (int k = 0; k <= P; k++) s += n1(a->c[k]); return s; }
static double tn2(const tm *a) { double s = 0; for (int k = 0; k <= P; k++) s += n2(a->c[k]); return s; }
static double tsup(const tm *a) { return tn2(a) + a->e; }
static double tlow(const tm *a) { double s = a->e; for (int k = 1; k <= P; k++) s += n2(a->c[k]);
    return -((-nlo(a->c[0])) + s); }
static tm t0(void) { tm r; memset(&r, 0, sizeof r); return r; }
static tm tc(double re, double im) { tm r = t0(); r.c[0].re = re; r.c[0].im = im; return r; }
static void tacc(tm *a, const tm *b, double s) {       /* a += s*b, s exact +-1 */
    double q = 0;
    for (int k = 0; k <= P; k++) {
        a->c[k].re += s * b->c[k].re; a->c[k].im += s * b->c[k].im; q += n1(a->c[k]);
    }
    a->e = a->e + b->e + 2 * U52 * q + TINY;
}
static tm tadd(tm a, tm b) { tacc(&a, &b, 1); return a; }
static tm tsub(tm a, tm b) { tacc(&a, &b, -1); return a; }
static tm tscale(const tm *a, iv s) {                   /* a * real interval */
    tm r; double m = imid(s), d = irad(s), q = tn1(a);
    for (int k = 0; k <= P; k++) { r.c[k].re = a->c[k].re * m; r.c[k].im = a->c[k].im * m; }
    r.e = (dabs(m) + d) * a->e + d * q + 2 * U52 * dabs(m) * q + TINY;
    return r;
}
static tm tscd(tm a, double s) { return tscale(&a, I(s)); }
static tm tmul(const tm *a, const tm *b) {
    tm r = t0(); double na = tn1(a), nb = tn1(b), hi = 0;
    for (int i = 0; i <= P; i++) for (int j = 0; j <= P; j++) {
        if (i + j <= P) {
            cd x = a->c[i], y = b->c[j];
            r.c[i + j].re += x.re * y.re; r.c[i + j].re += (-x.im) * y.im;
            r.c[i + j].im += x.re * y.im; r.c[i + j].im += x.im * y.re;
        } else hi += n1(a->c[i]) * n1(b->c[j]);
    }
    /* each real part is a dot product of <= 2(P+1)=18 terms: gamma_19 < 40 U52 */
    r.e = na * b->e + nb * a->e + a->e * b->e + hi + 40 * U52 * na * nb + TINY;
    return r;
}
static tm tmulv(tm a, tm b) { return tmul(&a, &b); }
static tm tball(tm a, double d) { a.e += d; return a; }

/* the arithmetic must really round up, and the negation trick must not be simplified away */
static void selftest(void) {
    volatile double one = 1.0, three = 3.0, tiny = 1e-30, m = -1.0;
    double up = one / three, dn = -(m / three);
    if (!(dn < up)) die("rounding self-test: division");
    up = one + tiny; dn = -(m + (-tiny));
    if (!(up > 1.0)) die("rounding self-test: addition up");
    dn = -((-one) + tiny); if (!(dn < 1.0)) die("rounding self-test: addition down");
    iv a = iadd(I(one), I(tiny)), b = imul(I(up), I(up)), c = iinv(I(three));
    if (!(a.lo == 1.0 && a.hi > 1.0 && b.lo < b.hi && c.lo < c.hi)) die("rounding self-test: intervals");
    double q = 1.0 / R1, z = -(-1.0 / R1);          /* compile-time constants must not be folded to nearest */
    if (R1 & (R1 - 1)) if (!(z < q)) die("rounding self-test: constant folding");
}
/* 1/a : approximate inverse x (not rigour-critical), then |1/a-x| <= |x| eta/(1-eta) */
static cd cinv(cd a) { double d = a.re * a.re + a.im * a.im; cd r = { a.re / d, -a.im / d }; return r; }
static tm tinv(tm a) {
    cd i0 = cinv(a.c[0]); tm x = tc(i0.re, i0.im), one = tc(1, 0);
    for (int it = 0; it < 6; it++) {
        tm ax = tmul(&a, &x), d = tsub(tscd(one, 2), ax); d.e = 0; x = tmul(&x, &d); x.e = 0;
    }
    tm res = tsub(one, tmul(&a, &x)); double eta = tsup(&res);
    if (!(eta < 0.5)) die("tinv");
    x.e = tsup(&x) * eta * 2 + TINY;
    return x;
}
/* sqrt branch near guess g: F = x^2(1+t), |t|<=eta<1 => |sqrt F - x| <= |x| eta */
static tm tsqrt(tm F, double gre, double gim) {
    cd g = { gre, gim };
    for (int it = 0; it < 60; it++) {
        cd i = cinv(g), f = F.c[0];
        cd q = { f.re * i.re - f.im * i.im, f.re * i.im + f.im * i.re };
        g.re = 0.5 * (g.re + q.re); g.im = 0.5 * (g.im + q.im);
    }
    tm x = tc(g.re, g.im), F0 = F; F0.e = 0;
    for (int it = 0; it < 6; it++) {
        tm q = tinv(x); q = tmul(&F0, &q); x = tscd(tadd(x, q), 0.5); x.e = 0;
    }
    tm res = tsub(F, tmul(&x, &x)); double m = tlow(&x);
    if (!(m > 0)) die("tsqrt low");
    double eta = tsup(&res) / -((-m) * m);
    if (!(eta < 0.5)) die("tsqrt");
    x.e = tsup(&x) * eta + TINY;
    return x;
}

/* ---------- vortex profile: Taylor step ---------- */
/* grid: r in [1/2,1) h=1/32, [1,2) h=1/16, then h=1/8 (all exact) */
static double hstep(double r) { return r < 1 ? 0.03125 : (r < 2 ? 0.0625 : 0.125); }
#define NG 400
static double GR[NG]; static iv GF[NG], GD[NG]; static int ng;

static void inv_pows(iv r, iv *a) { iv q = iinv(r); a[0] = q; for (int j = 1; j <= T + 2; j++) a[j] = imul(a[j - 1], q); }

/* Taylor coefficients c[0..n] of f at r from f(r), f'(r) */
static void f_coef(iv r, iv f, iv d, iv *c, int n) {
    iv ip[T + 3], s2[T + 1]; inv_pows(r, ip); c[0] = f; c[1] = d;
    for (int k = 0; k + 2 <= n; k++) {
        iv s = ineg(c[k]);
        s2[k] = I(0); for (int j = 0; j <= k; j++) s2[k] = iadd(s2[k], imul(c[j], c[k - j]));
        for (int j = 0; j <= k; j++) {
            s = iadd(s, imul(s2[j], c[k - j]));
            iv t = imul(imul(ip[j + 1], I(4.0 * (j + 1))), c[k - j]);
            iv u = imul(imul(ip[j], I(k + 1 - j)), c[k + 1 - j]);
            t = isub(t, u); s = (j & 1) ? isub(s, t) : iadd(s, t);
        }
        c[k + 2] = idivi(s, (double)((k + 1) * (k + 2)));
    }
}
/* magnitude majorant of |c_n(xi)|, xi in a step, given |f|<=B0,|f'|<=B1, 1/xi<=ir */
static void f_major(double ir, double B0, double B1, double *c, int n) {
    double ip[T + 3], s2[T + 1]; ip[0] = ir; for (int j = 1; j <= T + 2; j++) ip[j] = ip[j - 1] * ir;
    c[0] = B0; c[1] = B1;
    for (int k = 0; k + 2 <= n; k++) {
        double s = c[k]; s2[k] = 0; for (int j = 0; j <= k; j++) s2[k] += c[j] * c[k - j];
        for (int j = 0; j <= k; j++)
            s += s2[j] * c[k - j] + 4.0 * (j + 1) * ip[j + 1] * c[k - j] + (k + 1 - j) * ip[j] * c[k + 1 - j];
        c[k + 2] = s / (double)((k + 1) * (k + 2));
    }
}
/* a-priori box for |f|,|f'| on [r,r+h] */
static void f_box(double r, double h, double f, double d, double *B0, double *B1) {
    double b0 = f + 2 * h * d + 4 * h * h + 1e-3, b1 = 1.5 * d + 1.3 * h * b0 * (4 / (r * r) + 1 + b0 * b0) + 1e-3;
    double b2 = b1 / r + 4 * b0 / -((-r) * r) + b0 + b0 * b0 * b0;
    if (!(f + h * b1 <= b0 && d + h * b2 <= b1)) die("f_box");
    *B0 = b0; *B1 = b1;
}
static iv horner(const iv *c, int n, iv h) { iv s = c[n]; for (int k = n - 1; k >= 0; k--) s = iadd(imul(s, h), c[k]); return s; }
static iv horner_d(const iv *c, int n, iv h) { iv s = imul(c[n], I(n)); for (int k = n - 1; k >= 1; k--) s = iadd(imul(s, h), imul(c[k], I(k))); return s; }
static double relo(const tm *a) { double s = a->e; for (int k = 1; k <= P; k++) s += n2(a->c[k]); return -((-a->c[0].re) + s); } /* <= Re a on the disc */
static double upow(double h, int n) { double s = 1; while (n--) s *= h; return s; }

/* One step for f with centre (f0,d0) and radii (ef,ed): mean-value form via
 * the variational equation, whose Taylor coefficients use the hull of f. */
static void f_step(double r, double h, double *f0, double *d0, double *ef, double *ed) {
    iv c[T + 1], H = I(h); double B0, B1, m[T + 1];
    f_coef(I(r), I(*f0), I(*d0), c, T - 1);
    f_box(r, h, dabs(*f0) + *ef, dabs(*d0) + *ed, &B0, &B1);
    double ir = -((-1.0) / r); ir = 1.0 / r;
    f_major(ir, B0, B1, m, T);
    double hT1 = upow(h, T - 1), rem = m[T] * hT1 * h, remd = T * m[T] * hT1;
    iv fn = iball(horner(c, T - 1, H), rem), dn = iball(horner_d(c, T - 1, H), remd);
    double nf = 0, nd = 0;
    if (*ef > 0 || *ed > 0) {
        iv C[T + 1], ip[T + 3], g[T + 1]; inv_pows(I(r), ip);
        f_coef(I(r), iball(I(*f0), *ef), iball(I(*d0), *ed), C, T - 1);
        for (int k = 0; k < T; k++) { g[k] = I(0); for (int j = 0; j <= k; j++) g[k] = iadd(g[k], imul(C[j], C[k - j])); g[k] = imul(g[k], I(3)); }
        for (int col = 0; col < 2; col++) {
            iv w[T + 1]; double M[T + 1];
            w[0] = I(col == 0); w[1] = I(col == 1);
            for (int k = 0; k + 2 < T; k++) {
                iv s = ineg(w[k]);
                for (int j = 0; j <= k; j++) {
                    s = iadd(s, imul(g[j], w[k - j]));
                    iv t = isub(imul(imul(ip[j + 1], I(4.0 * (j + 1))), w[k - j]), imul(imul(ip[j], I(k + 1 - j)), w[k + 1 - j]));
                    s = (j & 1) ? isub(s, t) : iadd(s, t);
                }
                w[k + 2] = idivi(s, (double)((k + 1) * (k + 2)));
            }
            /* sup bounds of w,w' over the step (Gronwall-type closure) */
            double L = 4 * ir * ir + 1 + 3 * B0 * B0, a = -((h * L * h + h * ir) - 1.0);
            if (!(a > 0.25)) die("var box");
            double W1 = (1 + h * L) / a, W0b = 1 + h * W1;
            double gp[T + 1], ipm[T + 3]; ipm[0] = ir; for (int j = 1; j <= T + 2; j++) ipm[j] = ipm[j - 1] * ir;
            for (int k = 0; k <= T; k++) { gp[k] = 0; for (int j = 0; j <= k; j++) gp[k] += 3 * m[j] * m[k - j]; }
            M[0] = W0b; M[1] = W1;
            for (int k = 0; k + 2 <= T; k++) {
                double s = M[k];
                for (int j = 0; j <= k; j++) s += (gp[j] + 4.0 * (j + 1) * ipm[j + 1]) * M[k - j] + (k + 1 - j) * ipm[j] * M[k + 1 - j];
                M[k + 2] = s / (double)((k + 1) * (k + 2));
            }
            iv wv = iball(horner(w, T - 1, H), M[T] * hT1 * h), wd = iball(horner_d(w, T - 1, H), T * M[T] * hT1);
            double e = col ? *ed : *ef; nf += imag_(wv) * e; nd += imag_(wd) * e;
        }
    }
    *f0 = imid(fn); *d0 = imid(dn); *ef = nf + irad(fn); *ed = nd + irad(dn);
}
/* f = sum c_n r^{2n+2}, |c_n| <= A 4^{-n}; value at r=1/2 (r^2=1/4) */
#define NF 26
static void f_frob(double A, iv *c) {
    c[0] = I(A);
    for (int n = 1; n < NF; n++) {
        iv s = ineg(c[n - 1]);
        for (int i = 0; i <= n - 3; i++) for (int j = 0; i + j <= n - 3; j++) s = iadd(s, imul(imul(c[i], c[j]), c[n - 3 - i - j]));
        c[n] = idivi(s, 4.0 * n * (n + 2));
    }
}
static void f_start(double A, double *f0, double *d0, double *ef, double *ed) {
    iv c[NF], s = I(0), d = I(0); f_frob(A, c);
    for (int n = NF - 1; n >= 0; n--) { s = iadd(imul(s, I(0.25)), c[n]); d = iadd(imul(d, I(0.25)), imul(c[n], I(2 * n + 2))); }
    s = imul(s, I(0.25)); d = imul(d, I(0.5));
    double t = A * upow(0.0625, NF - 1);      /* covers sum_{n>=NF} (2n+2) A 16^{-n} (first term 54*16^-26 < 16^-25*3.4) */
    s = iball(s, 8 * t); d = iball(d, 8 * t);
    *f0 = imid(s); *d0 = imid(d); *ef = irad(s); *ed = irad(d);
}
/* +1: A certified above A*, -1: certified below, 0: undecided */
static int classify(double A, int store, iv *F, iv *D) {
    double r = 0.5, f, d, ef, ed; int i = 0; f_start(A, &f, &d, &ef, &ed);
    if (store) { GR[0] = r; F[0] = iball(I(f), ef); D[0] = iball(I(d), ed); }
    while (r < 34) {
        double h = hstep(r);
        if (ef > 0.01 || ed > 0.01) return 0;
        /* f > 0 at every grid point; w = sqrt(r) f has w'' = -(1-3.75/r^2-f^2) w, so its
           zeros are more than pi apart and f > 0 between grid points (spacing <= 1/8) too */
        if (!(-((-f) + ef) > 0)) return 0;
        f_step(r, h, &f, &d, &ef, &ed); r += h; i++;
        if (store && r <= R1) { GR[i] = r; F[i] = iball(I(f), ef); D[i] = iball(I(d), ed); ng = i; }
        if (-((-f) + ef) >= 1) return 1;
        if (d + ed < 0) return -1;
    }
    return 0;
}

/* ---------- profile tail: g_N +- DEL r^{-2 MW} ---------- */
#define NA 9
#define MW 4
static iv AN[NA + 1]; static double DEL, RESF;
static void tail_series(void) {
    AN[0] = I(1);
    for (int n = 1; n <= NA; n++) {
        AN[n] = I(0);
        iv s = imul(AN[n - 1], I((2.0 * n - 2) * (2.0 * n - 2) - 4));
        for (int i = 0; i <= n; i++) for (int j = 0; i + j <= n; j++) {
            int k = n - i - j; if (i == n || j == n || k == n) continue;
            s = isub(s, imul(imul(AN[i], AN[j]), AN[k]));
        }
        AN[n] = idivi(s, 2);
    }
    /* |residual of g_N| <= RESF * s^{NA+1}, s=r^-2 <= R1^-2 */
    double s1 = 1.0 / (R1 * R1); RESF = imag_(AN[NA]) * ((2.0 * NA) * (2.0 * NA) - 4);
    double w = 1;
    for (int n = NA + 1; n <= 3 * NA; n++) {
        iv c = I(0);
        for (int i = 0; i <= NA; i++) for (int j = 0; j <= NA; j++) { int k = n - i - j; if (k < 0 || k > NA) continue; c = iadd(c, imul(imul(AN[i], AN[j]), AN[k])); }
        RESF += imag_(c) * w; w *= s1;
    }
}
static iv g_tail(iv r) { iv s = iinv(imul(r, r)), v = AN[NA]; for (int n = NA - 1; n >= 0; n--) v = iadd(imul(v, s), AN[n]); return v; }
static iv gd_tail(iv r) { iv q = iinv(r), s = imul(q, q), v = imul(AN[NA], I(-2.0 * NA)); for (int n = NA - 1; n >= 1; n--) v = iadd(imul(v, s), imul(AN[n], I(-2.0 * n))); return imul(imul(v, s), q); }
static double del_at(double r) { double q = 1.0 / r; return DEL * upow(q * q, MW); }
static void f_tail(double r, iv *f, iv *d) {
    double M0 = del_at(r), q = 1.0 / r, Res = RESF * upow(q * q, NA + 1);
    /* Landau on [r,inf): M1 <= 1.5 M0 + M2/1.5 ; M2 <= M1/r + (2+4/r^2) M0 + Res */
    double den = -((q / 1.5 + 1e-15) - 1.0);
    double M1 = (1.5 * M0 + ((2 + 4 * q * q) * M0 + Res) / 1.5 * (1 + 1e-15)) / den;
    *f = iball(g_tail(I(r)), M0); *d = iball(gd_tail(I(r)), M1);
}

/* ---------- omega-dependent data ---------- */
static tm OM, Q, K, KA, N1[2][2], N2[2][2], DD[2], PI_[2][2];
static double RHO;
static void setup_omega(double wr, double wi, double rho) {
    tm one = tc(1, 0); RHO = rho;
    OM = tc(wr, wi); OM.c[1].re = rho;
    Q = tsqrt(tadd(one, tmul(&OM, &OM)), 1.09, 0);
    K = tsqrt(tsub(Q, one), 0.3, 0.002);
    KA = tsqrt(tadd(Q, one), 1.44, 0);
    tm i2q = tinv(tscd(Q, 2)), pr[2][2], a[2][2];
    pr[0][0] = one; pr[0][1] = one; pr[1][0] = tsub(OM, Q); pr[1][1] = tadd(OM, Q);
    PI_[0][0] = tmulv(tadd(OM, Q), i2q); PI_[0][1] = tscd(i2q, -1);
    PI_[1][0] = tmulv(tsub(Q, OM), i2q); PI_[1][1] = i2q;
    double A1[2][2] = { { 15.75, 0 }, { 0, -0.25 } }, A2[2][2] = { { 2, 1 }, { 1, 2 } };
    for (int w = 0; w < 2; w++) {
        for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) {
            a[i][j] = t0(); for (int l = 0; l < 2; l++) { double s = w ? A2[i][l] : A1[i][l]; if (s != 0) a[i][j] = tadd(a[i][j], tscd(pr[l][j], s)); }
        }
        for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) {
            tm x = tadd(tmulv(PI_[i][0], a[0][j]), tmulv(PI_[i][1], a[1][j]));
            if (w) N2[i][j] = x; else N1[i][j] = x;
        }
    }
    DD[0] = tsub(one, Q); DD[1] = tadd(one, Q);
}
/* transfer matrix M over r -> r+h (h of either sign); state (s,s',p,p') */
static void transfer(double r, double h, iv f, iv fd, tm M[4][4]) {
    iv c[T + 1], g[T + 1], ip[T + 3], al[T + 1]; double ah = dabs(h), mf[T + 1], mg[T + 1], ma[T + 1];
    double rl = h > 0 ? r : -((-r) + ah), ir = 1.0 / rl;
    f_coef(I(r), f, fd, c, T - 1); inv_pows(I(r), ip);
    for (int k = 0; k < T; k++) {
        g[k] = I(k == 0 ? -1 : 0); for (int j = 0; j <= k; j++) g[k] = iadd(g[k], imul(c[j], c[k - j]));
        al[k] = imul(ip[k + 1], I((k & 1) ? -(k + 1.0) : (k + 1.0)));
    }
    /* 0<f<1 and 0<=f' hold for the vortex; f' on the step bounded by box */
    double B1 = imag_(fd), b2 = (4 * ir * ir + 2) ;
    B1 = (B1 + ah * b2) / -((ah * ir) - 1.0);
    f_major(ir, 1.0, B1, mf, T);
    double q = ir; for (int k = 0; k <= T; k++) { mg[k] = k == 0 ? 1 : 0; if (k) for (int j = 0; j <= k; j++) mg[k] += mf[j] * mf[k - j]; q *= ir; ma[k] = (k + 1) * q; }
    double nN1[2][2], nN2[2][2], nD[2], L = 0;
    for (int i = 0; i < 2; i++) { nD[i] = tsup(&DD[i]); double t = nD[i];
        for (int j = 0; j < 2; j++) { nN1[i][j] = tsup(&N1[i][j]); nN2[i][j] = tsup(&N2[i][j]); t += nN1[i][j] * ma[0] + nN2[i][j] * mg[0]; }
        L = dmax(L, t); }
    double den = -((ah * ah * L) - 1.0); if (!(den > 0.2)) die("transfer box");
    double hT1 = upow(ah, T - 1);
    for (int col = 0; col < 4; col++) {
        tm y[T + 1][2]; double m[T + 1][2];
        for (int i = 0; i < 2; i++) { y[0][i] = tc(col == 2 * i, 0); y[1][i] = tc(col == 2 * i + 1, 0);
            m[0][i] = (1 + ah) / den; m[1][i] = 1 + ah * L * ((1 + ah) / den); }
        for (int k = 0; k + 2 <= T; k++) {
            tm sa[2], sg[2]; double za[2] = { 0, 0 }, zg[2] = { 0, 0 };
            for (int i = 0; i < 2; i++) { sa[i] = t0(); sg[i] = t0();
                for (int j = 0; j <= k; j++) {
                    if (k + 2 < T) { tm u = tscale(&y[k - j][i], al[j]); tacc(&sa[i], &u, 1); u = tscale(&y[k - j][i], g[j]); tacc(&sg[i], &u, 1); }
                    za[i] += ma[j] * m[k - j][i]; zg[i] += mg[j] * m[k - j][i];
                } }
            double dn = (double)((k + 1) * (k + 2));
            for (int i = 0; i < 2; i++) {
                m[k + 2][i] = (nD[i] * m[k][i] + nN1[i][0] * za[0] + nN1[i][1] * za[1] + nN2[i][0] * zg[0] + nN2[i][1] * zg[1]) / dn;
                if (k + 2 < T) {
                    tm s = tmul(&DD[i], &y[k][i]);
                    for (int j = 0; j < 2; j++) { tm u = tmul(&N1[i][j], &sa[j]); tacc(&s, &u, 1); u = tmul(&N2[i][j], &sg[j]); tacc(&s, &u, 1); }
                    y[k + 2][i] = tscale(&s, iinv(I(dn)));
                }
            }
        }
        for (int i = 0; i < 2; i++) {
            tm s = y[T - 1][i], d = tscd(y[T - 1][i], T - 1);
            for (int k = T - 2; k >= 0; k--) { s = tscd(s, h); tacc(&s, &y[k][i], 1); }
            for (int k = T - 2; k >= 1; k--) { d = tscd(d, h); tm u = tscd(y[k][i], k); tacc(&d, &u, 1); }
            M[2 * i][col] = tball(s, m[T][i] * hT1 * ah);
            M[2 * i + 1][col] = tball(d, T * m[T][i] * hT1);
        }
    }
}
static const int PX[6][2] = { {0,1},{0,2},{0,3},{1,2},{1,3},{2,3} };
static void wedge(tm a[4], tm b[4], tm W[6]) { for (int i = 0; i < 6; i++) { int p = PX[i][0], q = PX[i][1]; W[i] = tsub(tmul(&a[p], &b[q]), tmul(&a[q], &b[p])); } }
static void compound_apply(tm M[4][4], tm W[6]) {
    tm O[6];
    for (int i = 0; i < 6; i++) { O[i] = t0(); int p = PX[i][0], q = PX[i][1];
        for (int j = 0; j < 6; j++) { int a = PX[j][0], b = PX[j][1];
            tm mn = tsub(tmul(&M[p][a], &M[q][b]), tmul(&M[p][b], &M[q][a])); tm u = tmul(&mn, &W[j]); tacc(&O[i], &u, 1); } }
    /* exact power-of-two rescale: positive constant, does not affect zeros */
    double s = 0; for (int i = 0; i < 6; i++) s = dmax(s, tn1(&O[i]));
    double c = 1; while (s * c > 2) c *= 0.5; while (s * c < 1) c *= 2;
    for (int i = 0; i < 6; i++) { for (int k = 0; k <= P; k++) { O[i].c[k].re *= c; O[i].c[k].im *= c; } O[i].e *= c; W[i] = O[i]; }
}

/* ---------- regular subspace at r=1/2 (Frobenius in (u,v)) ---------- */
#define NB 34
static void left_start(iv Al, tm W[6]) {
    iv c1[NF], fc[NF], F[NF];
    /* c_n over A in [Alo,Ahi]: recompute with interval A */
    c1[0] = Al; for (int n = 1; n < NF; n++) { iv s = ineg(c1[n - 1]);
        for (int i = 0; i <= n - 3; i++) for (int j = 0; i + j <= n - 3; j++) s = iadd(s, imul(imul(c1[i], c1[j]), c1[n - 3 - i - j]));
        c1[n] = idivi(s, 4.0 * n * (n + 2)); }
    for (int n = 0; n < NF; n++) fc[n] = c1[n];
    for (int n = 0; n < NF; n++) { F[n] = I(0); for (int j = 0; j <= n; j++) F[n] = iadd(F[n], imul(fc[j], fc[n - j])); }
    tm one = tc(1, 0), mu = tscd(tadd(one, OM), -1), mv = tsub(OM, one), Y[2][4];
    for (int sol = 0; sol < 2; sol++) {
        tm u[NB], v[NB]; u[0] = tc(sol == 0, 0); v[0] = tc(sol == 1, 0);
        for (int n = 1; n < NB; n++) {
            tm a = tmul(&mu, &u[n - 1]), b = tmul(&mv, &v[n - 1]);
            for (int j = 0; j < NB; j++) {
                iv Fj; if (j < NF) Fj = F[j]; else Fj = I2(-1e-12, 1e-12);   /* |F_j|<=A^2 (j+1)4^-j < 1e-13 */
                tm x;
                if (n - 3 - j >= 0) { x = tscale(&u[n - 3 - j], imul(Fj, I(2))); tacc(&a, &x, 1); x = tscale(&v[n - 3 - j], imul(Fj, I(2))); tacc(&b, &x, 1); }
                if (n - 1 - j >= 0) { x = tscale(&v[n - 1 - j], Fj); tacc(&a, &x, 1); }
                if (n - 5 - j >= 0) { x = tscale(&u[n - 5 - j], Fj); tacc(&b, &x, 1); }
            }
            u[n] = tscale(&a, iinv(I(4.0 * n * n + 16.0 * n))); v[n] = tscale(&b, iinv(I(4.0 * n * n)));
        }
        /* |u_n|,|v_n|<=1 for all n; remainder at r^2=1/4: sum_{n>=NB}(2n+5)4^{-n+1} */
        double rem = 400 * upow(0.25, NB);
        tm su = t0(), sv = t0(), du = t0(), dv = t0();
        for (int n = NB - 1; n >= 0; n--) {
            su = tscd(su, 0.25); tacc(&su, &u[n], 1); sv = tscd(sv, 0.25); tacc(&sv, &v[n], 1);
            tm x = tscd(u[n], 2 * n + 4.5), z = tscd(v[n], 2 * n + 0.5);       /* r d/dr of sqrt(r) r^k */
            du = tscd(du, 0.25); tacc(&du, &x, 1); dv = tscd(dv, 0.25); tacc(&dv, &z, 1);
        }
        su = tball(tscd(su, 0.0625), rem); du = tball(tscd(du, 0.125), rem);
        sv = tball(sv, rem); dv = tball(tscd(dv, 2), rem);
        Y[sol][0] = tadd(tmulv(PI_[0][0], su), tmulv(PI_[0][1], sv)); Y[sol][1] = tadd(tmulv(PI_[0][0], du), tmulv(PI_[0][1], dv));
        Y[sol][2] = tadd(tmulv(PI_[1][0], su), tmulv(PI_[1][1], sv)); Y[sol][3] = tadd(tmulv(PI_[1][0], du), tmulv(PI_[1][1], dv));
    }
    wedge(Y[0], Y[1], W);
}

/* ---------- decaying subspace at r=RINF (Jost series + contraction) ---------- */
#define NJ 18
static double jost_err[2];
static void right_start(tm W[6]) {
    /* f^2-1 = sum_{j>=1} b_j r^{-2j} + error, j<=NA kept, remainder into q-ball */
    double R = RINF, iR = 1.0 / R; iv b[2 * NA + 1];
    for (int n = 0; n <= 2 * NA; n++) { b[n] = I(n == 0 ? -1 : 0); for (int i = 0; i <= n; i++) if (i <= NA && n - i <= NA) b[n] = iadd(b[n], imul(AN[i], AN[n - i])); }
    if (imag_(b[0]) > 1e-14) die("b0"); /* 1-1 = 0 exactly; discard outward dust */
    tm QJ[NA + 1][2][2]; double qn[NA + 1];
    for (int j = 1; j <= NA; j++) { qn[j] = 0; for (int x = 0; x < 2; x++) for (int y = 0; y < 2; y++) {
        QJ[j][x][y] = tscale(&N2[x][y], b[j]); if (j == 1) QJ[j][x][y] = tadd(QJ[j][x][y], N1[x][y]); } }
    for (int j = 1; j <= NA; j++) for (int x = 0; x < 2; x++) { double t = tsup(&QJ[j][x][0]) + tsup(&QJ[j][x][1]); qn[j] = dmax(qn[j], t); }
    double nN2 = 0; for (int x = 0; x < 2; x++) nN2 = dmax(nN2, tsup(&N2[x][0]) + tsup(&N2[x][1]));
    /* sup of |f^2-1 - truncated| * r^8 for r>=R */
    double eps8 = 2 * DEL + 0; { double w = 1; for (int n = NA + 1; n <= 2 * NA; n++) { eps8 += imag_(b[n]) * upow(iR * iR, NA + 1 - MW) * w; w *= iR * iR; } }
    double qtot = 0, w = 1; for (int j = 1; j <= NA; j++) { qtot += qn[j] * w; w *= iR * iR; } qtot += nN2 * eps8 * upow(iR, 6);
    tm Y[2][4];
    for (int sol = 0; sol < 2; sol++) {
        /* ansatz e^{lam r} sum c_n r^{-n}, lam = i k (sol 0) or -K (sol 1) */
        tm lam = t0(), c[NJ + 1][2]; int me = sol, ot = 1 - sol;
        for (int k = 0; k <= P; k++) if (sol == 0) { lam.c[k].re = -K.c[k].im; lam.c[k].im = K.c[k].re; } else { lam.c[k].re = -KA.c[k].re; lam.c[k].im = -KA.c[k].im; }
        lam.e = sol == 0 ? K.e : KA.e;
        /* lam^2 - DD[ot]: sol0: 1-Q-(1+Q)=-2Q ; sol1: 2Q */
        tm iot = tinv(tscd(Q, sol == 0 ? -2 : 2)), i2l = tinv(tscd(lam, 2));
        c[0][me] = tc(1, 0); c[0][ot] = t0();
        tm hold[2] = { t0(), t0() };
        for (int n = 1; n <= NJ + 1; n++) {
            /* eq at r^{-n} for ot: (lam^2-D)c_n -2lam(n-1)c_{n-1}+(n-2)(n-1)c_{n-2} = sum Q_j c_{n-2j} */
            tm s = t0();
            for (int j = 1; 2 * j <= n && j <= NA; j++) for (int y = 0; y < 2; y++) { tm x = tmul(&QJ[j][ot][y], &c[n - 2 * j][y]); tacc(&s, &x, 1); }
            { tm x = tscd(tmul(&lam, &c[n - 1][ot]), 2.0 * (n - 1)); tacc(&s, &x, 1); }
            if (n >= 2) { tm x = tscd(c[n - 2][ot], -(n - 2.0) * (n - 1.0)); tacc(&s, &x, 1); }
            if (n <= NJ) c[n][ot] = tmul(&s, &iot); else hold[0] = s;
            /* eq at r^{-n-1} for me: -2 lam n c_n + (n-1)n c_{n-1} = sum Q_j c_{n+1-2j} */
            s = tscd(c[n - 1][me], (n - 1.0) * n);
            for (int j = 1; 2 * j <= n + 1 && j <= NA; j++) for (int y = 0; y < 2; y++) { tm x = tmul(&QJ[j][me][y], &c[n + 1 - 2 * j][y]); tacc(&s, &x, -1); }
            if (n <= NJ) { tm x = tmul(&s, &i2l); c[n][me] = tscale(&x, iinv(I(n))); } else hold[1] = s;
        }
        /* residual, r^{8}-weighted, in each component: leading held terms then crude sums */
        double res = tsup(&hold[0]) * upow(iR, NJ + 1 - 8) + tsup(&hold[1]) * upow(iR, NJ + 2 - 8);
        double cn[NJ + 1], C0 = 0; for (int n = 0; n <= NJ; n++) { cn[n] = dmax(tsup(&c[n][0]), tsup(&c[n][1])); C0 += cn[n] * upow(iR, n); }
        double nl = tsup(&lam);
        for (int n = NJ - 1; n <= NJ; n++) res += cn[n] * n * (n + 1.0) * upow(iR, n + 2 - 8);
        res += 2 * nl * NJ * cn[NJ] * upow(iR, NJ + 1 - 8);
        for (int j = 1; j <= NA; j++) for (int n = 0; n <= NJ; n++) if (n + 2 * j > NJ) res += qn[j] * cn[n] * upow(iR, n + 2 * j - 8);
        res += nN2 * eps8 * C0;
        /* contraction in sup |e| e^{-lam r} r^6 */
        double lk = tlow(&K), rek = 0, imk = 0, reK = 0; for (int k = 1; k <= P; k++) { rek += n2(K.c[k]); reK += n2(KA.c[k]); }
        imk = K.c[0].im + rek + K.e; reK = -((-KA.c[0].re) + reK + KA.e); double lK = tlow(&KA), uK = tsup(&KA);
        double as, asd, ap, apd;
        if (sol == 0) {
            asd = iR / 7; as = asd / lk;
            double gap = -((imk + 8 * iR) + (-reK)); if (!(gap > 0.1)) die("gap");
            double sm = 1 / reK + 1 / gap; ap = sm / -((-2.0) * lK); apd = sm / 2 * (uK / lK);
        } else {
            double gap = -(imk + (-reK)); asd = 1 / gap; as = asd / lk;   /* times r^{-8}: r^-2 gained */
            asd *= 1; apd = iR / 7; ap = apd / lK;
        }
        if (sol == 0) { ap *= iR * iR; apd *= iR * iR; } else { as *= iR * iR; asd *= iR * iR; }
        double a = dmax(as, ap), th = a * qtot; if (!(th < 0.9)) die("contraction");
        double E = a * res / -(th - 1.0), G = qtot * E + res;
        double i6 = upow(iR, 6), es = as * G * i6, esd = asd * G * i6, ep = ap * G * i6, epd = apd * G * i6;
        jost_err[sol] = dmax(dmax(es, esd), dmax(ep, epd));
        for (int i = 0; i < 2; i++) {
            tm s = t0(), d = t0();
            for (int n = NJ; n >= 0; n--) {   /* sum c_n R^-n, and lam*sum - sum n c_n R^{-n-1} */
                iv q = iinv(I(R)), pw = I(1); for (int l = 0; l < n; l++) pw = imul(pw, q);
                tm x = tscale(&c[n][i], pw); tacc(&s, &x, 1);
                x = tscale(&x, imul(q, I(n))); tacc(&d, &x, -1);
            }
            tm x = tmul(&lam, &s); tacc(&d, &x, 1);
            Y[sol][2 * i] = tball(s, i ? ep : es); Y[sol][2 * i + 1] = tball(d, i ? epd : esd);
        }
    }
    wedge(Y[0], Y[1], W);
}

static void pr(const char *n, double x) { round_near(); printf("%-34s %.17g\n", n, x); round_up(); }

int main(int argc, char **argv) {
    (void)argv; int verbose = argc > 1;
    round_up(); selftest();
    /* --- profile --- */
    double lo = 0.125, hi = 0.1875; int n = 0;
    if (classify(lo, 0, 0, 0) != -1 || classify(hi, 0, 0, 0) != 1) die("initial bracket");
    for (n = 0; n < 60; n++) { double m = 0.5 * lo + 0.5 * hi; if (m <= lo || m >= hi) break; int k = classify(m, 0, 0, 0); if (k == 0) break; if (k > 0) hi = m; else lo = m; }
    static iv F1[NG], D1[NG], F2[NG], D2[NG];
    classify(lo, 1, F1, D1); classify(hi, 1, F2, D2);
    if (GR[ng] != R1) die("grid");
    double wmax = 0;
    for (int i = 0; i <= ng; i++) { GF[i] = ihull(F1[i], F2[i]); GD[i] = ihull(D1[i], D2[i]); if (!(GD[i].lo > 0)) die("f' sign"); wmax = dmax(wmax, GF[i].hi - GF[i].lo); }
    pr("A_lo (f ~ A r^2)", lo); pr("A_hi", hi); pr("max width f on [1/2,R1]", wmax); pr("width f at R1", GF[ng].hi + (-GF[ng].lo));
    tail_series();
    for (int i = 1; i <= 4; i++) { char s[40]; sprintf(s, "tail coeff a_%d (lo)", i); pr(s, AN[i].lo); }
    { iv df = isub(GF[ng], g_tail(I(R1))); double q = 1.0 / R1, s1 = q * q, ms = imag_(df);
      DEL = ms * 1.0625; for (int i = 0; i < 2 * MW; i++) DEL *= R1;
      pr("|f(R1)-g_N(R1)| <=", ms);
      DEL = dmax(DEL, 1.0625 * RESF * upow(s1, NA + 1 - MW));  /* margin is > 1, checked below */
      pr("residual constant * s1^6", RESF * upow(s1, NA + 1 - MW));
      double gl = g_tail(I(R1)).lo, d1 = DEL * upow(s1, MW);
      /* need  3g^2-1 -(4 MW^2-4)s -3 g d - d^2 > 0 and * d > RESF s^{NA+1} for all s<=s1;
         g_N decreasing in s near [0,s1] (all kept a_n<0), so g>=gl and g<=1 */
      for (int i = 1; i <= NA; i++) if (!(AN[i].hi < 0)) die("tail sign");
      double marg = -((-3.0 * gl) * gl + 1 + (4.0 * MW * MW - 4) * s1 + 3 * d1 + d1 * d1);
      pr("tail barrier margin", marg);
      if (!(marg > 0) || !(-((-marg) * DEL) > RESF * upow(s1, NA + 1 - MW))) die("tail barrier");
      /* Comparison step: the difference w of f and a barrier h solves w''+w'/r = Q w (up to the
         signed residual) with Q = 4/r^2 + (f^2+fh+h^2) - 1.  On r >= R1 the barriers are >= bl =
         g(R1)-d(R1), since g increases and d decreases in r, and f >= f(R1) >= bl, since f
         increases.  So Q > 3 bl^2 - 1; the term 4/r^2 > 0 is dropped. */
      double bl = -((-gl) + d1), qz = -((-3.0 * bl) * bl + 1.0);
      pr("tail zero-order coeff Q >=", qz);
      if (!(bl > 0) || !(qz > 0)) die("tail zero-order coefficient");
      if (!(g_tail(I(R1)).hi + d1 < 1.0)) die("upper barrier above 1 at R1");
      pr("tail constant DEL (r^-8)", DEL); }
    /* --- Evans function --- */
    double wr = 0.43897, wi = 0.00243, rho = 0.0015;
    setup_omega(wr, wi, rho);
    pr("W0 re", wr); pr("W0 im", wi); pr("RHO", rho);
    pr("k re", K.c[0].re); pr("k im", K.c[0].im); pr("K re", KA.c[0].re);
    { double q = relo(&Q), a = relo(&K), b = relo(&KA); pr("disc: Re Q >=", q); pr("disc: Re k >=", a); pr("disc: Re K >=", b);
      /* Im k^2 = Im Q = Im omega^2 / (2 Re Q) > 0 where Re omega, Im omega, Re Q > 0; with Re k > 0: Im k > 0 */
      if (!(q > 0 && a > 0 && b > 0 && -((-wr) + rho) > 0 && -((-wi) + rho) > 0)) die("branch on disc"); }
    tm L[6], R[6], M[4][4];
    left_start(I2(lo, hi), L);
    for (int i = 0; i < ng; i++) { transfer(GR[i], hstep(GR[i]), GF[i], GD[i], M); compound_apply(M, L); }
    { double e = 0; for (int i = 0; i < 6; i++) e = dmax(e, L[i].e); pr("left 2-form radius at R1", e); }
    right_start(R);
    pr("Jost remainder slow at RINF", jost_err[0]); pr("Jost remainder fast at RINF", jost_err[1]);
    { double e = 0; for (int i = 0; i < 6; i++) e = dmax(e, R[i].e); pr("right 2-form radius at RINF", e); }
    for (double r = RINF; r > R1; r -= 0.125) { iv f, d; f_tail(r, &f, &d); transfer(r, -0.125, f, d, M); compound_apply(M, R); if (verbose) { double e = 0; for (int i = 0; i < 6; i++) e = dmax(e, R[i].e); printf("%g %g\n", r, e); } }
    { double e = 0; for (int i = 0; i < 6; i++) e = dmax(e, R[i].e); pr("right 2-form radius at R1", e); }
    /* D = L ^ R */
    static const double sg[6] = { 1, -1, 1, 1, -1, 1 };
    tm D = t0(); for (int i = 0; i < 6; i++) { tm x = tmul(&L[i], &R[5 - i]); tacc(&D, &x, sg[i]); }
    round_near(); for (int k = 0; k <= P; k++) printf("D_%d = %.12e %+.12e i\n", k, D.c[k].re, D.c[k].im); round_up();
    pr("D ball radius", D.e);
    /* Rouche on |zeta|=1 */
    double hot = D.e; for (int k = 2; k <= P; k++) hot += n2(D.c[k]);
    double lin = nlo(D.c[1]), c0 = n2(D.c[0]);
    pr("|D_1| >=", lin); pr("|D_0| + higher + ball <=", c0 + hot);
    if (!(lin > c0 + hot)) die("Rouche on disc");
    if (!(-((-wi) + rho) > 0)) die("disc touches real axis");
    printf("ROUCHE: exactly one zero of D in |omega-W0|<RHO, Im omega>0\n");
    /* contour box half-width 0.001, 256 cells per side: pointwise and cell enclosures */
    double hb = 0.001 / rho, minlow = 1e300, maxrel = 0, maxcell = 0; int cells = 256;
    for (int side = 0; side < 4; side++) for (int j = 0; j < cells; j++) {
        double t = ((j + 0.5) * 2 / cells - 1) * hb, dt = hb / cells * 1.0000001;
        tm z = t0(); cd p; if (side == 0) { p.re = t; p.im = -hb; } else if (side == 1) { p.re = hb; p.im = t; } else if (side == 2) { p.re = -t; p.im = hb; } else { p.re = -hb; p.im = -t; }
        z.c[0] = p; tm v = tc(D.c[P].re, D.c[P].im);
        for (int k = P - 1; k >= 0; k--) { v = tmul(&v, &z); tm ck = tc(D.c[k].re, D.c[k].im); tacc(&v, &ck, 1); }
        double pt = v.e + D.e, der = 0; for (int k = 1; k <= P; k++) der += k * n2(D.c[k]);
        double cl = pt + der * dt, low = nlo(v.c[0]);
        if (!(low > cl)) die("cell contains 0");
        minlow = dmin(minlow, -((-low) + cl)); maxrel = dmax(maxrel, 2 * pt / low); maxcell = dmax(maxcell, 2 * cl / low);
    }
    pr("box: min |D| over contour >=", minlow); pr("box: max width/|D| pointwise", maxrel); pr("box: max width/|D| per cell", maxcell);
    /* localisation: Newton point z1, then Rouche on a small disc around it */
    cd z = { 0, 0 };
    for (int it = 0; it < 20; it++) {
        cd v = D.c[P], d = { 0, 0 };
        for (int k = P - 1; k >= 0; k--) { cd dn = { d.re * z.re - d.im * z.im + v.re, d.re * z.im + d.im * z.re + v.im };
            cd vn = { v.re * z.re - v.im * z.im + D.c[k].re, v.re * z.im + v.im * z.re + D.c[k].im }; d = dn; v = vn; }
        cd q = cinv(d); z.re -= v.re * q.re - v.im * q.im; z.im -= v.re * q.im + v.im * q.re;
    }
    { tm zz = t0(); zz.c[0] = z; tm v = tc(D.c[P].re, D.c[P].im);
      for (int k = P - 1; k >= 0; k--) { v = tmul(&v, &zz); tm ck = tc(D.c[k].re, D.c[k].im); tacc(&v, &ck, 1); }
      /* |D(zeta)-D(z1)| >= |zeta-z1| (|D_1| - sum k|D_k|) on the unit disc */
      double sl = 0; for (int k = 2; k <= P; k++) sl += k * n2(D.c[k]); sl = -((-lin) + sl);
      if (!(sl > 0)) die("slope");
      double rad = (tsup(&v) + D.e) / sl * 1.0000001;
      if (!(n2(z) + rad < 1)) die("local disc outside");
      if (!(dabs(z.re) + rad < hb && dabs(z.im) + rad < hb)) die("zero not inside contour box");
      printf("BOX WINDING: W = 1 (simple zero lies inside the box, unique in the disc)\n");
      double wre = wr + z.re * rho, wim = wi + z.im * rho;
      pr("omega* re (centre)", wre); pr("omega* im (centre)", wim); pr("omega* radius", rad * rho + 1e-15);
      if (!(wim > rad * rho + 1e-15)) die("Im"); }
    printf("CERTIFIED\n");
    return 0;
}
