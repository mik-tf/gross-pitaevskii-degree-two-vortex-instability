#!/usr/bin/env python3
"""Independent floating-point check (NOT part of the proof).

Spectral elements (Gauss-Lobatto-Legendre) in the radius with exterior complex
scaling, polar angular momenta 4 and 0, no Evans function, no Jost series.
Shares only the tail coefficients of f with the certifier, and those are
recomputed here."""
import sys
import numpy as np
from numpy.polynomial import legendre as Lg
from scipy.sparse import lil_matrix, bmat, diags
from scipy.sparse.linalg import splu, spsolve, eigs

def gll(n):
    c = np.zeros(n + 1); c[n] = 1
    x = np.concatenate([[-1], np.sort(Lg.legroots(Lg.legder(c)).real), [1]])
    p = Lg.legval(x, c); w = 2 / (n * (n + 1) * p**2)
    D = np.zeros((n + 1, n + 1))
    for i in range(n + 1):
        for j in range(n + 1):
            if i != j: D[i, j] = p[i] / p[j] / (x[i] - x[j])
    D[np.diag_indices(n + 1)] = -D.sum(axis=1)
    return x, w, D

a = [1.0]
for n in range(1, 9):
    s = a[n-1] * ((2*n-2)**2 - 4)
    for i in range(n+1):
        for j in range(n+1-i):
            k = n-i-j
            if n not in (i, j, k): s -= a[i]*a[j]*a[k]
    a.append(s/2)
tail = lambda r: sum(c * r**(-2.0*i) for i, c in enumerate(a))

def run(R0, L, theta, n, h=1.0):
    x, w, D = gll(n)
    ne0, ne1 = int(round(R0/h)), int(round((L-R0)/(2*h)))
    ed = np.concatenate([np.linspace(0, R0, ne0+1), np.linspace(R0, L, ne1+1)[1:]])
    N = (len(ed)-1)*n + 1; X = np.zeros(N)
    S = lil_matrix((N, N), dtype=complex); m = np.zeros(N, complex); q = np.zeros(N, complex)
    path = lambda t: np.where(t > R0, R0 + (t-R0)*np.exp(1j*theta), t+0j)
    for e in range(len(ed)-1):
        I = np.arange(e*n, e*n+n+1); hh = (ed[e+1]-ed[e])/2
        t = ed[e] + hh*(x+1); X[I] = t; r = path(t)
        Jc = hh*(np.exp(1j*theta) if ed[e] >= R0-1e-12 else 1)
        S[np.ix_(I, I)] += D.T @ np.diag(w*r/Jc) @ D
        m[I] += w*r*Jc
        with np.errstate(divide='ignore'): q[I] += np.where(r == 0, 0, w*Jc/np.where(r == 0, 1, r))
    S = S.tocsr(); r = path(X); n0 = ne0*n
    # profile on [0,R0], Newton; f(0)=0, f(R0)=tail
    A = S[:n0+1, :n0+1].real.tocsr(); # last node belongs to two elements: Dirichlet there
    I = np.arange(1, n0); m0 = m.real[:n0+1]; q0 = q.real[:n0+1]; R = X[:n0+1]
    f = R**2/(R**2+6.5); f[-1] = tail(R0)
    for it in range(30):
        F = A@f + 4*q0*f + m0*(f**3-f)
        Jm = (A + diags(4*q0 + m0*(3*f**2-1)))[I][:, I].tocsc()
        d = spsolve(Jm, F[I]); f[I] -= d
        if abs(d).max() < 1e-13: break
    ff = np.zeros(N, complex); ff[:n0+1] = f; ff[n0:] = tail(r[n0:]); f2 = ff**2
    u = np.arange(1, N-1); v = np.arange(0, N-1)
    Au = (S + diags(16*q + m*(2*f2-1)))[u][:, u]; Av = (S + diags(m*(2*f2-1)))[v][:, v]
    C = diags(m*f2).tocsr()
    H = bmat([[Au, C[u][:, v]], [-C[v][:, u], -Av]]).tocsc()
    M = diags(np.concatenate([m[u], m[v]])).tocsc()
    sig = 0.4392 + 0.0024j; lu = splu(H - sig*M)
    from scipy.sparse.linalg import LinearOperator
    op = LinearOperator(H.shape, matvec=lambda y: lu.solve(M@y), dtype=complex)
    ev = eigs(op, k=4, which='LM', return_eigenvectors=False)
    om = sig + 1/ev
    return om[np.argsort(abs(om-sig))], (f[1]/X[1]**2)

if __name__ == '__main__':
    for p in [(16,150,.5,12), (16,220,.7,12), (20,180,.5,14), (24,200,.6,10)]:
        om, A = run(*p); print("R0=%g L=%g theta=%g n=%d" % p, " A~%.10f" % A, " omega=%.12f%+.12fi" % (om[0].real, om[0].imag), " next=%.5f%+.5fi" % (om[1].real, om[1].imag))
