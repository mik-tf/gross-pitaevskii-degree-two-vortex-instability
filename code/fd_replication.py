"""Floating-point only (not part of the proof): second-order finite differences on a
finite disc, in the style of arXiv:1710.10810, to look at the dr^2 extrapolation.
Usage: fd_replication.py R dr [dr ...]"""
import sys, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
R=float(sys.argv[1])
for dr in map(float,sys.argv[2:]):
    n=int(round(R/dr)); r=(np.arange(n)+.5)*dr; rp=r+dr/2; rm=r-dr/2
    def lap(l,neu):
        d=-(rp+rm)/(r*dr**2)-l*l/r**2
        if neu: d=d.copy(); d[-1]+=rp[-1]/(r[-1]*dr**2)
        return sp.diags([(rm/(r*dr**2))[1:],d,(rp/(r*dr**2))[:-1]],[-1,0,1],format='csc')
    f=r**2/np.sqrt((r**2+2)**2+4); L=lap(2,True)
    for _ in range(40):
        g=L@f+(1-f*f)*f; s=sl.spsolve(L+sp.diags(1-3*f*f,format='csc'),-g); f=f+s
        if abs(s).max()<1e-12: break
    a=sp.diags(2*f*f-1); c=sp.diags(f*f)
    M=sp.bmat([[-lap(4,True)+a,c],[-c,lap(0,True)-a]],format='csc')
    w=sl.eigs(M.astype(complex),k=6,sigma=0.4394+0.0024j,return_eigenvectors=False)
    z=w[np.argmax(w.imag)]
    print(f"R={R:g} dr={dr:g} omega={z.real:.9f} {z.imag:+.9f}i  (re-0.439396592)/dr^2={(z.real-0.439396592)/dr**2:.6f}",flush=True)
