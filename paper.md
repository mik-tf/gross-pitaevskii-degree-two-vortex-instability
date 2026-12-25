---
title: "Spectral instability of the degree-two vortex of the Gross-Pitaevskii equation on the plane"
author: "Michaël Perreault"
description: "A computer-assisted proof that the degree-two Gross-Pitaevskii vortex on the whole plane has exactly one unstable eigenvalue in an explicit disc of its quadrupole channel, with a certified value."
date: "2026-12-25"
format: "article"
toc: false
mainfont: "Latin Modern Roman"
monofont: "Latin Modern Mono"
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Spectral instability of the degree-two vortex"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    \usepackage{needspace}
    \numberwithin{theorem}{section}\numberwithin{lemma}{section}
    \makeatletter\AtBeginDocument{\let\c@corollary\c@theorem\let\thecorollary\thetheorem}\makeatother
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** We prove that the vortex of degree two of the Gross-Pitaevskii equation on the whole plane is spectrally unstable. In the angular channel $m=2$ of the linearized (Bogoliubov-de Gennes) operator, the disc of radius $0.0015$ about $\omega_0=0.43897+0.00243\,i$ contains exactly one eigenvalue $\omega_*$, and
$$\left|\omega_*-(0.43939659255856+0.00242804615700\,i)\right|\le 1.0763\cdot10^{-7},\qquad \mathrm{Im}\omega_*\ge 0.00242793>0.$$
The proof is computer assisted. It encloses the vortex profile with all error terms, including its algebraic tail on the half line, constructs the decaying solutions of the linearized system at infinity by a contraction with explicit constants, and applies Rouché's theorem to an Evans function that is polynomial in the spectral parameter up to a certified error. A second program, written on separate interval software and with a different matching point, proves the same statement and places $\omega_*$ within $2.76\cdot10^{-10}$ of $0.439396592191828+0.002428045995372\,i$. The value corrects the real part $0.438969(2)$ published by Takeuchi, Kobayashi and Kasamatsu by $4.28\cdot10^{-4}$, and it confirms the growth rate $0.002429(2)$ that they found. The result concerns the linearized equation only.

**Keywords.** Gross-Pitaevskii equation, quantized vortex, spectral instability, Evans function, computer-assisted proof, interval arithmetic.

*Version 1.0.1, 2026-12-25. DOI: [10.5281/zenodo.25619370](https://doi.org/10.5281/zenodo.25619370). CC BY 4.0.*

# Introduction {#sec.intro}

The Gross-Pitaevskii equation on the plane, in units where the density at infinity is one, is
$$i\,\partial_t\psi=-\Delta\psi+(|\psi|^2-1)\psi,\qquad \psi:\mathbb R\times\mathbb R^2\to\mathbb C. \tag{1.1}$$
It has stationary vortex solutions $\psi_d=f_d(r)e^{id\theta}$ for every integer $d\ne0$. The integer $d$ is the degree, or the number of quanta of circulation. This paper is about $d=2$, and we write $f=f_2$. The profile solves
$$f''+\frac{f'}{r}-\frac{4}{r^2}f+(1-f^2)f=0,\qquad f(0)=0,\qquad f(\infty)=1. \tag{1.2}$$
It is classical that (1.2) has exactly one solution with $f>0$, and that this solution satisfies $0<f<1$ and $f'>0$ on $(0,\infty)$; see Hervé and Hervé [HH] and Chen, Elliott and Qi [CEQ].

A vortex with two quanta has more energy than two separate vortices with one quantum each, so one expects it to split. Energy alone does not decide the question for (1.1). The equation conserves its energy, and a direction in which the energy decreases need not produce exponential growth. Whether the linearized equation on the whole plane has a growing mode is a question about a complex eigenvalue of an operator that is not self-adjoint. The candidate eigenvalue is very close to the real axis, where the essential spectrum lies, and its slowly decaying component oscillates over hundreds of length units. Aranson and Steinberg [AS] computed unstable eigenvalues of multiply quantized vortices in the nonlinear Schrödinger equation in 1996 and found that such vortices are nevertheless long-lived. Takeuchi, Kobayashi and Kasamatsu [TKK] studied exactly this question numerically, by computing in discs of growing radius and extrapolating to infinite radius and to zero grid spacing. They found a growing mode with $|\mathrm{Re}\omega|=0.438969(2)$ and $\mathrm{Im}\omega=0.002429(2)$.

We turn the existence of this mode into a theorem.

```{=latex}
\begin{theorem}\label{thm.main}
Let $\omega_0=0.43897+0.00243\,i$. The linearization of (1.1) about the degree-two vortex, restricted to the angular channel $m=2$ defined by (2.2), has exactly one eigenvalue $\omega_*$ in the disc $|\omega-\omega_0|<0.0015$. It satisfies
\begin{gather*}
\left|\omega_*-\bigl(0.43939659255855656+0.0024280461570040644\,i\bigr)\right|\le 1.0763\cdot10^{-7},\\
\mathrm{Im}\omega_*\ge 0.00242793>0 .
\end{gather*}
In particular the degree-two vortex is spectrally unstable on $\mathbb R^2$.
\end{theorem}
```

<!-- statement
id: thm-main
label: PROVED
certificate: logs/certifier_output.txt
-->

"Exactly one eigenvalue" means that the Evans function of Section 6 has one zero in the disc and that this zero is simple. We make no separate statement about the algebraic multiplicity of the operator eigenvalue.

A second program gives a sharper enclosure.

```{=latex}
\begin{theorem}\label{thm.second}
The eigenvalue $\omega_*$ of Theorem \ref{thm.main} satisfies
\begin{gather*}
\left|\omega_*-\bigl(0.439396592191828+0.002428045995372\,i\bigr)\right|\le 2.76\cdot10^{-10},\\
\mathrm{Im}\omega_*\ge 0.002428045 .
\end{gather*}
\end{theorem}
```

<!-- statement
id: thm-second
label: PROVED
certificate: logs/indep_iv_certified.txt
-->

The second program also proves Theorem \ref{thm.main} by itself: it finds exactly one zero in the same disc. The two programs share the equations, the disc $|\omega-\omega_0|\le0.0015$, the construction of the profile by shooting and bisection from its series at the origin, the tail expansion and Lemma \ref{lem.jost}. They share no code, and they differ in language, interval software, start of the tail expansion, integration steps, matching point and in the way the dependence on $\omega$ is controlled. Their independence is one of code and software libraries, not of authorship.

```{=latex}
\begin{corollary}\label{cor.growth}
There is a solution of the linearized equation (2.1) that is smooth, decays exponentially in $r$ together with its derivatives, and has every fixed Sobolev norm bounded above and below by positive multiples of $e^{\sigma t}$, where $\sigma=\mathrm{Im}\omega_*\in[0.0024280457,\,0.0024280463]$.
\end{corollary}
```

<!-- statement
id: cor-growth
label: PROVED
-->

In the time unit of (1.1) the growth time $1/\sigma$ is about $411.9$, while the period $2\pi/\mathrm{Re}\omega_*$ is about $14.3$. The mode turns almost twenty-nine times while its amplitude grows by a factor $e$. This is why the growth is easy to miss in a short simulation and why the numerical question was delicate.

Three limits of the result should be stated at once. The theorem is about the linearized equation, and we prove nothing about solutions of the nonlinear equation (1.1) that start near the vortex. It is about one disc in one angular channel and is not a full description of the spectrum. The proof relies on two computer programs, whose arithmetic is described in Section 7.

Section 2 derives the linearized system. Section 3 encloses the profile, Section 4 constructs the solutions that decay at infinity, and Section 5 treats the solutions that are regular at the origin. Section 6 contains the zero count and the proof of the theorems. Section 7 describes the arithmetic, the second program and the tests that were made of both. Section 8 compares the certified value with the published one.

# The linearized system {#sec.linear}

Write a perturbation of the vortex as
$$\psi=e^{2i\theta}\left(f(r)+u(r)e^{im\theta-i\omega t}+\overline{v(r)}\,e^{-im\theta+i\bar\omega t}\right).$$
Keep the terms of first order in $(u,v)$ in (1.1) and separate the two exponentials. With $\Delta_\ell=\partial_r^2+r^{-1}\partial_r-\ell^2r^{-2}$ this gives
$$\begin{aligned}\omega u&=\left(-\Delta_{2+m}+2f^2-1\right)u+f^2v,\\ -\omega v&=\left(-\Delta_{2-m}+2f^2-1\right)v+f^2u.\end{aligned} \tag{2.1}$$
We take the quadrupole channel $m=2$, in which the two angular numbers are $4$ and $0$:
$$\begin{aligned}\omega u&=\left(-\Delta_4+2f^2-1\right)u+f^2v,\\ -\omega v&=\left(-\Delta_0+2f^2-1\right)v+f^2u.\end{aligned} \tag{2.2}$$
An eigenvalue is a number $\omega$ for which (2.2) has a nonzero solution such that $u(r)e^{4i\theta}$ and $v(r)$ lie in $H^2(\mathbb R^2)$. If $\mathrm{Im}\omega>0$ the corresponding perturbation grows like $e^{\mathrm{Im}(\omega)t}$. If $\omega$ is an eigenvalue for $m=2$ then so is $\bar\omega$, because the coefficients are real, and exchanging $u$ and $v$ shows that $-\omega$ is an eigenvalue for $m=-2$.

**Essential spectrum.** We first show that the operator in (2.2) with $f$ replaced by $1$ has real spectrum. It equals $\sigma_3H$ with $\sigma_3=\mathrm{diag}(1,-1)$ and
$$H=\begin{pmatrix}-\Delta_4&0\\0&-\Delta_0\end{pmatrix}+\begin{pmatrix}1&1\\1&1\end{pmatrix},$$
where $\Delta_n$ is the radial part of the Laplacian for angular number $n$. The operator $H$ is self-adjoint and nonnegative. Suppose that $\omega\notin\mathbb R$ and that unit vectors $x_n$ satisfy $(\sigma_3H-\omega)x_n\to0$. Pairing with $\sigma_3x_n$ gives $\langle Hx_n,x_n\rangle-\omega\langle\sigma_3x_n,x_n\rangle\to0$. The imaginary part gives $\langle\sigma_3x_n,x_n\rangle\to0$, and hence $H^{1/2}x_n\to0$. On the other hand $Hx_n-\omega\sigma_3x_n\to0$, so $\langle Hx_n,\sigma_3x_n\rangle\to\omega\ne0$. The commutator of $H$ and $\sigma_3$ is bounded, so $H\sigma_3x_n$ is bounded, and therefore $H^{1/2}\sigma_3x_n$ is bounded. Then $\langle Hx_n,\sigma_3x_n\rangle=\langle H^{1/2}x_n,H^{1/2}\sigma_3x_n\rangle\to0$, which is a contradiction. So no point off the real line is in the approximate point spectrum. The boundary of the spectrum always belongs to the approximate point spectrum, and points with large imaginary part are in the resolvent set, because $\sigma_3H$ is a bounded perturbation of a self-adjoint operator. Hence the spectrum of $\sigma_3H$ is contained in $\mathbb R$.

Returning to (2.2), the function $f^2-1$ is bounded and tends to $0$ at infinity, so the two operators differ by a relatively compact perturbation. By the analytic Fredholm theorem, every spectral point of (2.2) with $\mathrm{Im}\omega>0$ is an isolated eigenvalue of finite multiplicity.

**Decoupling at infinity.** Put $U=\sqrt r\,u$ and $V=\sqrt r\,v$. Then
$$\begin{pmatrix}U\\V\end{pmatrix}''=\left[\begin{pmatrix}1-\omega&1\\1&1+\omega\end{pmatrix}+\frac1{4r^2}\begin{pmatrix}63&0\\0&-1\end{pmatrix}+(f^2-1)\begin{pmatrix}2&1\\1&2\end{pmatrix}\right]\begin{pmatrix}U\\V\end{pmatrix}. \tag{2.3}$$
The constant matrix has eigenvalues $1\mp Q$ with $Q=\sqrt{1+\omega^2}$, and its eigenvectors are the columns of
$$P=\begin{pmatrix}1&1\\ \omega-Q&\omega+Q\end{pmatrix}.$$
Setting $(U,V)^T=PY$ we obtain
$$Y''=\left[\begin{pmatrix}-k^2&0\\0&K^2\end{pmatrix}+\frac{N_1}{r^2}+(f^2-1)N_2\right]Y,\qquad k=\sqrt{Q-1},\quad K=\sqrt{Q+1}, \tag{2.4}$$
where
$$N_1=P^{-1}\mathrm{diag}\left(\tfrac{63}4,-\tfrac14\right)P,\qquad N_2=P^{-1}\begin{pmatrix}2&1\\1&2\end{pmatrix}P.$$
All square roots are principal. Let $B$ be the closed disc $|\omega-\omega_0|\le0.0015$. On $B$ the interval computation gives
$$\mathrm{Re}Q\ge1.0914,\qquad \mathrm{Re}k\ge0.3024,\qquad \mathrm{Re}K\ge1.4462. \tag{2.5}$$
At the centre $k\approx0.30349+0.00161\,i$ and $K\approx1.44641+0.00034\,i$. Since $\mathrm{Im}\omega>0$ and $\mathrm{Re}\omega>0$ on $B$,
$$\mathrm{Im}Q=\frac{\mathrm{Im}(\omega^2)}{2\mathrm{Re}Q}>0,\qquad\text{hence}\qquad \mathrm{Im}k=\frac{\mathrm{Im}Q}{2\mathrm{Re}k}>0. \tag{2.6}$$
The four exponential rates of (2.4) at infinity are therefore $\pm ik$ and $\pm K$, and exactly two of them, $ik$ and $-K$, decay. The first decays slowly, at the rate $\mathrm{Im}k\approx0.0016$. This is the source of the numerical difficulty: a computation in a finite disc must be several hundred units wide before the slow component becomes small.

# The profile {#sec.profile}

We need $f$ with rigorous bounds on the whole half line. We use a shooting argument on $[0,14]$ and explicit barriers on $[14,\infty)$.

## The bounded interval {#sec.profile.inner}

For $A>0$ let $f_A$ be the solution of the differential equation in (1.2) with $f_A(r)\sim Ar^2$ at the origin. Let $A^*$ be the value for which $f_{A^*}=f$.

```{=latex}
\begin{lemma}\label{lem.shoot}
Let $0<A_1<A_2$, and suppose that $f_{A_1}$ and $f_{A_2}$ are positive on $(0,\rho]$. Then $f_{A_2}/f_{A_1}$ is increasing on $(0,\rho]$, and in particular $f_{A_1}<f_{A_2}$ there. Moreover:

(i) if $f_A$ reaches the value $1$ while it is positive, then $A>A^*$;

(ii) if $f_A'<0$ at a point up to which $f_A$ is positive, then $A<A^*$.
\end{lemma}
```

<!-- statement
id: lem-shoot
label: PROVED
-->

```{=latex}
\begin{proof}
Write $f_i=f_{A_i}$. The equation gives
\[
\bigl(r(f_2'f_1-f_2f_1')\bigr)'=r f_1f_2\,(f_2^2-f_1^2).
\]
Near the origin $f_2>f_1$. As long as $f_2>f_1>0$ the right side is positive, so $f_2'f_1-f_2f_1'>0$ and $f_2/f_1$ increases from $A_2/A_1>1$. The inequality $f_2>f_1$ therefore cannot be lost before $\rho$.

For (i), if $A\le A^*$ then $f_A\le f<1$ as long as $f_A$ is positive, so $f_A$ does not reach $1$. For (ii), if $A\ge A^*$ then $f_A/f$ is nondecreasing, and $f'>0$, so $f_A'>0$ as long as $f_A$ is positive.
\end{proof}
```

At the origin we write $f_A=\sum_{n\ge0}c_nr^{2n+2}$ with $c_0=A$ and
$$4n(n+2)\,c_n=-c_{n-1}+\sum_{i+j+k=n-3}c_ic_jc_k. \tag{3.1}$$
Induction on (3.1) gives $|c_n|\le A\,4^{-n}$ for the values of $A$ used here, so 26 terms at $r=1/2$ have an explicit geometric remainder. From $r=1/2$ the program integrates with a Taylor method of order 20 in steps of at most $1/8$. The remainder of each step is bounded by a scalar majorant equation, and the dependence on $A$ is carried by the variational equation in mean-value form. Positivity between grid points follows from Sturm comparison: $w=\sqrt r f_A$ solves $w''=-\left(1-\frac{15}{4r^2}-f_A^2\right)w$, the coefficient $1-\frac{15}{4r^2}-f_A^2$ is at most $1$, so two zeros of $w$ are more than $\pi$ apart and a step of length $1/8$ between two positive values contains none.

Bisection with Lemma \ref{lem.shoot} gives
$$A^*\in[0.1530991028595281,\;0.1530991028595566], \tag{3.2}$$
and enclosures of $f=f_{A^*}$ on every step in $[1/2,14]$ whose width is at most $1.59\cdot10^{-7}$. The width is largest at $r=14$, where the shooting problem is most sensitive.

## The tail {#sec.profile.tail}

The equation has a formal solution at infinity,
$$1+\sum_{n\ge1}a_nr^{-2n}=1-\frac{2}{r^2}-\frac{6}{r^4}-\frac{68}{r^6}-\frac{1514}{r^8}-\cdots, \tag{3.3}$$
whose coefficients are given by $a_0=1$ and
$$2a_n=\left((2n-2)^2-4\right)a_{n-1}-{\sum}'a_ia_ja_k,$$
where the sum is over $i+j+k=n$ with all three indices smaller than $n$. Let $g$ be the sum (3.3) stopped after $n=9$. Put
$$d(r)=\delta\,r^{-8},\qquad \delta=127.6545.$$

```{=latex}
\begin{lemma}\label{lem.tail}
For $r\ge14$ one has $|f(r)-g(r)|\le\delta\,r^{-8}$. Moreover, if $h$ denotes one of the functions $g\pm d$ and
\[
Z=\frac{4}{r^2}+f^2+fh+h^2-1 ,
\]
then $Z\ge 1.93809849$ on $[14,\infty)$.
\end{lemma}
```

<!-- statement
id: lem-tail
label: PROVED
certificate: logs/certifier_output.txt
-->

```{=latex}
\begin{proof}
Let $\mathcal N[h]=h''+h'/r-4h/r^2+(1-h^2)h$. Since $g$ is a finite sum in $r^{-2}$ whose terms cancel through the order of (3.3), $|\mathcal N[g]|\le C\,r^{-20}$ on $[14,\infty)$ with an explicit $C$ computed from the coefficients. For $h=g\pm d$,
\[
\mathcal N[g\pm d]=\mathcal N[g]\mp d\left(3g^2-1-\frac{60}{r^2}\pm3gd+d^2\right),
\]
because $d''+d'/r=64\,d/r^2$. The bracket is at least $3g^2-1-60/r^2-3gd-d^2\ge1.6319$ on $[14,\infty)$, and the program checks that $1.6319\,\delta\,r^{-8}>C\,r^{-20}$ at $r=14$, hence for all larger $r$. Therefore $\mathcal N[g+d]<0$ and $\mathcal N[g-d]>0$.

At $r=14$ the enclosure of Section 3.1 gives $|f-g|\le8.142\cdot10^{-8}<d(14)$. At infinity $f$, $g+d$ and $g-d$ all tend to $1$. All $a_n$ with $1\le n\le9$ are negative, so $g$ is increasing; $d$ is decreasing. Hence $g\pm d\ge b$ on $[14,\infty)$ with $b=g(14)-d(14)$, and the enclosure at $14$ gives $f(14)\ge b$ as well, and $f\ge b$ on $[14,\infty)$ because $f$ is increasing. Therefore $Z\ge3b^2-1\ge1.93809849$ there.

Suppose that $w=f-h$, $h=g+d$, has a positive maximum in $(14,\infty)$. At points where $w>0$ we subtract the two relations and use $f^3-h^3=(f-h)(f^2+fh+h^2)$ to get
\[
w''+\frac{w'}r=\Bigl(\frac4{r^2}+f^2+fh+h^2-1\Bigr)w-\mathcal N[h]> Zw .
\]
At the maximum the left side is at most $0$ and the right side is positive, a contradiction. Hence $f\le g+d$. For the lower bound take $w=h-f$ with $h=g-d$. Then $w''+w'/r=Zw+\mathcal N[h]>Zw$. The same argument at a positive maximum gives $f\ge g-d$.
\end{proof}
```

The number $3b^2-1$ is $1.9380984985\ldots$, so the coefficient that drives the maximum principle is close to its limit $2$. Figure 1 shows the profile and the size of the tail.

![The profile $f$ of the degree-two vortex (left) and $1-f$ on logarithmic axes (right). The tail follows $2/r^2$, which is the first term of the expansion (3.3). The bounds of Lemma 3.2 hold from $r=14$ on.](figures/profile.png){width=95%}

<!-- audio-description
Left panel: the vortex profile rises from zero at the origin, first like r squared, and levels off at one. Right panel: one minus the profile on logarithmic axes becomes a straight line of slope minus two, which is the term two over r squared.
-->

From here on, the proof uses the profile only through rigorous bounds of this kind.

# Solutions that decay at infinity {#sec.jost}

This section constructs the two decaying solutions of (2.4) with explicit error bounds. We state the result for a general system. Norms of vectors are maximum norms, and matrices carry the corresponding row-sum norm.

Consider
$$Y''=(D+V(r))Y,\qquad D=\mathrm{diag}(-k^2,K^2),\qquad r\ge R, \tag{4.1}$$
with $\mathrm{Re}k>0$, $\mathrm{Im}k>0$ and $\mathrm{Re}K>0$. The first component is called slow and the second fast. Let $\lambda=ik$ (slow solution) or $\lambda=-K$ (fast solution), and let
$$y_N(r)=e^{\lambda r}\sum_{n=0}^Nc_nr^{-n}$$
be an approximate solution. Assume that for $r\ge R$
$$\|V(r)\|\le q\,r^{-2},\qquad y_N''-(D+V)y_N=e^{\lambda r}\rho(r),\qquad |\rho(r)|\le s\,r^{-8}, \tag{4.2}$$
and that
$$\gamma=\mathrm{Re}K-\mathrm{Im}k-\frac8R>0. \tag{4.3}$$
Put $\kappa=1/\mathrm{Re}K+1/\gamma$ and define the constants of Table 1.

```{=latex}
\Needspace{16\baselineskip}
```

| Solution | Component | $C$ | $C'$ |
|:--|:--|:--|:--|
| slow | slow | $\dfrac1{7R\,\lvert k\rvert}$ | $\dfrac1{7R}$ |
| slow | fast | $\dfrac{\kappa}{2\lvert K\rvert R^2}$ | $\dfrac{\kappa}{2R^2}$ |
| fast | fast | $\dfrac1{7R\,\lvert K\rvert}$ | $\dfrac1{7R}$ |
| fast | slow | $\dfrac1{\lvert k\rvert(\mathrm{Re}K-\mathrm{Im}k)R^2}$ | $\dfrac1{(\mathrm{Re}K-\mathrm{Im}k)R^2}$ |

: The constants of Lemma \ref{lem.jost}. For each solution, $C_j$ and $C_j'$ belong to component $j$.

For each of the two solutions let $a=\max_jC_j$.

```{=latex}
\begin{lemma}\label{lem.jost}
Assume (4.2), (4.3) and $\vartheta=aq<1$, and put $G=s+\dfrac{q\,a\,s}{1-\vartheta}$. Then (4.1) has a solution $Y=y_N+e$ on $[R,\infty)$ with
\[
|e_j(r)|\le C_j\,G\,e^{\mathrm{Re}(\lambda)r}r^{-6},\qquad
|e_j'(r)|\le C_j'\,G\,e^{\mathrm{Re}(\lambda)r}r^{-6}\qquad(j=1,2).
\]
If $k$, $K$, $V$ and the $c_n$ depend analytically on $\omega$ in a domain where the hypotheses hold with the same $R$, $q$ and $s$, then $Y$ is analytic in $\omega$.
\end{lemma}
```

<!-- statement
id: lem-jost
label: PROVED
certificate: logs/certifier_output.txt
-->

```{=latex}
\begin{proof}
The correction must satisfy $e''-De=S$ with $S=Ve-e^{\lambda r}\rho$. Let
\[
|e|_*=\sup_{r\ge R}\max_j|e_j(r)|\,e^{-\mathrm{Re}(\lambda)r}r^6 .
\]
If $|e|_*<\infty$ then, by (4.2), $|S(t)|\le G_e\,e^{\mathrm{Re}(\lambda)t}t^{-8}$ with $G_e=q|e|_*+s$. We solve each scalar equation by an integral formula that keeps the decay.

\emph{Component with the rate of the solution itself.} Here $e_j''-\mu^2e_j=S_j$ with $\mu=\lambda$, $\mathrm{Re}\mu<0$. We take
\[
e_j(r)=\int_r^\infty\frac{\sinh(\mu(t-r))}{\mu}\,S_j(t)\,dt .
\]
Since $e^{\mu(t-r)}\sinh(\mu(t-r))/\mu=(e^{2\mu(t-r)}-1)/(2\mu)$ has modulus at most $1/|\mu|$, and $|e^{-\mu(t-r)}|\,e^{\mathrm{Re}(\mu)t}=e^{\mathrm{Re}(\mu)r}$, we obtain
\[
|e_j(r)|\le\frac{G_e}{|\mu|}e^{\mathrm{Re}(\mu)r}\int_r^\infty t^{-8}dt
=\frac{G_e}{7|\mu|}e^{\mathrm{Re}(\mu)r}r^{-7}\le\frac{G_e}{7R|\mu|}e^{\mathrm{Re}(\mu)r}r^{-6}.
\]
For $e_j'$ the kernel is $-\cosh(\mu(t-r))$, and the factor $1/|\mu|$ is replaced by $1$. This gives rows one and three of Table 1, with $|\mu|=|k|$ and $|\mu|=|K|$.

\emph{Fast component of the slow solution.} Here $\mathrm{Re}\lambda=-\mathrm{Im}k$, and we take
\[
e_2(r)=-\frac1{2K}\left[\int_R^re^{-K(r-t)}S_2(t)\,dt+\int_r^\infty e^{-K(t-r)}S_2(t)\,dt\right].
\]
In the first integral
\[
\bigl|e^{-K(r-t)}S_2(t)\bigr|\le G_e\,e^{-\mathrm{Im}(k)r}\,r^{-8}\,e^{-(\mathrm{Re}K-\mathrm{Im}k)(r-t)}\Bigl(\frac rt\Bigr)^8 .
\]
For $R\le t\le r$ we have $(r/t)^8\le e^{8(r-t)/t}\le e^{8(r-t)/R}$, so this integral is at most $G_e\,e^{-\mathrm{Im}(k)r}r^{-8}/\gamma$. In the second integral $t\ge r$ and $|S_2(t)|\le G_e\,e^{-\mathrm{Im}(k)r}r^{-8}$, which gives $G_e\,e^{-\mathrm{Im}(k)r}r^{-8}/\mathrm{Re}K$. With $r^{-8}\le R^{-2}r^{-6}$ this is row two. In the derivative the two boundary terms cancel and $1/(2|K|)$ becomes $1/2$.

\emph{Slow component of the fast solution.} Here $\mathrm{Re}\lambda=-\mathrm{Re}K$, and we take
\[
e_1(r)=\int_r^\infty\frac{\sin(k(t-r))}{k}\,S_1(t)\,dt .
\]
For $x\ge0$ both $|\sin(kx)|$ and $|\cos(kx)|$ are at most $e^{\mathrm{Im}(k)x}$, so
\[
|e_1(r)|\le\frac{G_e}{|k|}e^{-\mathrm{Re}(K)r}r^{-8}\int_r^\infty e^{-(\mathrm{Re}K-\mathrm{Im}k)(t-r)}dt ,
\]
which is row four; the derivative has kernel $-\cos(k(t-r))$.

These formulas define a map $e\mapsto Te$ on the Banach space of continuous functions with $|e|_*<\infty$, and $|Te|_*\le a(q|e|_*+s)$. The map is affine with Lipschitz constant at most $aq=\vartheta<1$. It has a unique fixed point, and the fixed point satisfies $|e|_*\le as/(1-\vartheta)$. Then $G_e\le G$, and the componentwise estimates above give the lemma. The iterates of $T$ from $e=0$ are analytic in $\omega$ and converge uniformly on compact sets of $\omega$, so the limit is analytic.
\end{proof}
```

**Application.** We take $R=40$ and $N=18$. The coefficients $c_n$ are obtained from (2.4) and (3.3) by matching powers of $r^{-1}$. By Lemma \ref{lem.tail} and $f+g<2$ we have $|f^2-g^2|\le2\delta r^{-8}$. This term goes into $\rho$, and so does the remainder of the expansion of $V$ after $r^{-18}$. In every case the program checks $\gamma>0.1$ and $\vartheta<0.9$ on all of $B$. The resulting errors at $r=40$, relative to the exponential prefactor, are at most $3.85\cdot10^{-9}$ for the slow solution and $7.84\cdot10^{-10}$ for the fast one. The leading coefficients $c_0$ are the two unit vectors, and the correction terms at $r=40$ are small compared with them, so the two solutions are linearly independent. This also follows from their different decay rates, $\mathrm{Im}k<\mathrm{Re}K$. They span the space of all solutions of (2.4) that decay at infinity, since the rates of (2.4) are $\pm ik$ and $\pm K$.

# Solutions that are regular at the origin {#sec.regular}

At $r=0$ the solutions of (2.2) behave like $r^{4}$ or $r^{-4}$ in $u$ and like $1$ or $\log r$ in $v$. A solution in $H^2$ contains neither $r^{-4}$ nor $\log r$. The regular solutions form a space of dimension two, spanned by the power series that begin with $(u,v)=(r^4,0)$ and $(u,v)=(0,1)$. Write $u=r^4\sum u_nr^{2n}$, $v=\sum v_nr^{2n}$, $f=r^2\sum c_nr^{2n}$ and $f^2=r^4\sum F_jr^{2j}$. Then (2.2) becomes
$$4n(n+4)\,u_n=-(1+\omega)u_{n-1}+\sum_jF_j\,(2u_{n-3-j}+v_{n-1-j}),$$
$$4n^2\,v_n=(\omega-1)v_{n-1}+\sum_jF_j\,(2v_{n-3-j}+u_{n-5-j}),$$
where coefficients with negative index are zero. Equation (1.2) gives $4n(n+2)c_n=-c_{n-1}$ plus a cubic sum of index $n-3$. If $|c_k|\le A4^{-k}$ for $k<n$, the right side divided by $4n(n+2)$ is at most $(1/3+8A^2)A4^{-n}$, and $1/3+8A^2<1$. So $|c_n|\le A4^{-n}$ for all $n$, and $|F_j|\le A^2(j+1)4^{-j}$. The sum of these bounds is $16A^2/9<0.05$. For $\omega\in B$ we have $|1\pm\omega|<1.45$, so each new coefficient is at most $(1.45+3\cdot0.05)/4<1$ when the earlier ones are at most $1$, and hence $|u_n|\le1$ and $|v_n|\le1$ for all $n$. The program sums 34 terms at $r=1/2$. It bounds the remainder by $400\cdot4^{-34}$, which exceeds $\sum_{n\ge34}(2n+5)4^{1-n}$ and therefore covers both the values and the derivatives.

Let $\zeta=(\omega-\omega_0)/0.0015$, so that $B$ is the disc $|\zeta|\le1$. Every quantity that depends on $\omega$ is stored as
$$\sum_{i=0}^{8}a_i\zeta^i+(\text{error}),\qquad |\text{error}|\le e_a\ \text{ for all }|\zeta|\le1, \tag{5.1}$$
with complex floating-point $a_i$ and one radius $e_a$. Sums and products of such objects are again of this form, with radii that include all rounding errors.

```{=latex}
\begin{lemma}\label{lem.mult}
Let $a$ and $b$ be of the form (5.1) with radii $e_a$, $e_b$, and let $n(a)=\sum_{i\le8}(|\mathrm{Re}a_i|+|\mathrm{Im}a_i|)$. Let the coefficients $p_0,\dots,p_8$ be computed in binary64 arithmetic with directed rounding from the terms $a_ib_j$ with $i+j\le8$, and let
\[
r=n(a)\,e_b+n(b)\,e_a+e_a\,e_b+H+40\,\varepsilon\,n(a)\,n(b)+10^{-280},\qquad \varepsilon=2^{-52},
\]
be evaluated with upward rounding, where $H$ is the upward-rounded sum of $n(a_i)\,n(b_j)$ over $i+j>8$. Then the product of the two functions differs from $\sum_{i\le8}p_i\zeta^i$ by at most $r$ for all $|\zeta|\le1$.
\end{lemma}
```

<!-- statement
id: lem-mult
label: PROVED
-->

```{=latex}
\begin{proof}
Write the two functions as polynomial plus error. The three products that contain an error are at most $n(a)e_b+n(b)e_a+e_ae_b$, because $n(a)$ bounds the polynomial on $|\zeta|\le1$. The terms of degree above $8$ are at most $H$. It remains to bound the rounding error of the computed coefficients.

Each operation returns the exact result times $1+\eta$ with $|\eta|\le\varepsilon$ in any directed rounding mode, up to underflow. The real or imaginary part of one $p_i$ is a sum of at most $18$ products of real numbers. Each product passes through at most $19$ operations, one multiplication and at most $18$ additions or subtractions, which is fewer than $36$. Its total relative error is thus at most $\gamma_{36}=36\varepsilon/(1-36\varepsilon)$. Adding the errors of both parts of all coefficients gives at most
\[
\gamma_{36}\sum_{i+j\le8}n(a_i)\,n(b_j)\le\gamma_{36}\,n(a)\,n(b),
\]
and the norm $|\mathrm{Re}|+|\mathrm{Im}|$ dominates the modulus. Finally $\gamma_{36}<40\,\varepsilon$ is equivalent to $1440\,\varepsilon<4$, and $1440\,\varepsilon<3.2\cdot10^{-13}$. Underflow contributes less than $3\cdot10^{-308}$ per operation in fewer than $1000$ operations, which is far below $10^{-280}$.
\end{proof}
```

Sums, and products with constants, are treated in the same way with $2\varepsilon$ in place of $40\varepsilon$.

**Transport.** Let $L$ be the exterior product of the two regular solutions and $\Lambda$ the exterior product of the two decaying solutions, both as solutions of the first-order system for $(U,V,U',V')$. Each is a vector of six $2\times2$ minors that solves a linear differential equation. We transport $L$ from $1/2$ to $14$ and $\Lambda$ from $40$ to $14$ by a Taylor method of order 20 in steps of $1/8$, with coefficients in the form (5.1). The remainder of a step of length $h$ is bounded as follows. Write the second-order system for $(U,V)$ as $y''=Wy$, and let $\ell$ bound the row sums of $|W|$ on the step for all $\omega\in B$. A solution with unit initial data satisfies $|y|\le M=(1+|h|)/(1-|h|^2\ell)$ and $|y'|\le1+|h|\ell M$ on the whole step. The program checks that the denominator exceeds $0.2$. The recurrence for the Taylor coefficients of $y$ is then run with bounds of the Taylor coefficients of $r^{-2}$ and of $f^2-1$ that hold at every point of the step; for the latter the program uses a majorant of $f$ that starts from $0<f<1$ and a bound of $f'$ on the step. This gives numbers $m_k$ that bound the Taylor coefficient of order $k$ at every point of the step. The Lagrange remainders $m_{20}|h|^{20}$ for the values and $20\,m_{20}|h|^{19}$ for the derivatives are added to the errors. Working with exterior products removes the usual loss of independence of two solutions with very different growth. Common positive factors, and the nonvanishing exponential prefactors from Section 4, are dropped, since they do not move zeros. The final radii are $3.28\cdot10^{-7}$ for $L$ at $14$, $6.21\cdot10^{-9}$ for $\Lambda$ at $40$ and $8.69\cdot10^{-6}$ for $\Lambda$ at $14$.

# The zero count {#sec.count}

The Evans function is
$$E(\omega)=L(\omega)\wedge\Lambda(\omega)\big|_{r=14}. \tag{6.1}$$
Up to a nonzero factor it is the determinant of the four solutions, so it does not depend on the matching point apart from the dropped factors. It is analytic on the interior of $B$.

```{=latex}
\begin{lemma}\label{lem.evans}
For $|\omega-\omega_0|<0.0015$, the number $\omega$ is an eigenvalue of (2.2) if and only if $E(\omega)=0$.
\end{lemma}
```

<!-- statement
id: lem-evans
label: PROVED
-->

```{=latex}
\begin{proof}
An eigenfunction solves an ordinary differential equation. At the origin it has no component along $r^{-4}$ or $\log r$, so it lies in the span of the two regular solutions. At infinity it is square integrable, so it has no component along the two growing solutions and lies in the span of the two solutions of Section 4. A nonzero solution in both spans exists exactly when $E(\omega)=0$. Conversely, a common solution is smooth in the plane, decays exponentially and is therefore in $H^2$.
\end{proof}
```

The transport gives, for $|\zeta|\le1$,
$$E=\sum_{j=0}^{8}E_j\zeta^j+(\text{error}),\qquad|\text{error}|\le7.441\cdot10^{-6}, \tag{6.2}$$
with
$$\begin{aligned}
E_0&\approx-2.860213\cdot10^{-2}-1.702096\cdot10^{-2}\,i,\\
E_1&\approx\phantom{-}9.955265\cdot10^{-2}+6.133101\cdot10^{-2}\,i,\\
E_2&\approx\phantom{-}2.646501\cdot10^{-3}-3.565865\cdot10^{-3}\,i,\\
E_3&\approx-6.160953\cdot10^{-5}-5.467118\cdot10^{-5}\,i,
\end{aligned}$$
and coefficients $E_4,\dots,E_8$ that decrease to size $10^{-15}$. The log in the archive has all digits.

```{=latex}
\begin{proof}[Proof of Theorem \ref{thm.main}]
The program certifies
\[
|E_1|\ge0.113749,\qquad |E_0|+\sum_{j=2}^8|E_j|+7.441\cdot10^{-6}\le0.042100 .
\]
On $|\zeta|=1$ the linear term $E_1\zeta$ is therefore larger than everything else together. By Rouch\'e's theorem $E$ has exactly as many zeros in $|\zeta|<1$ as $E_1\zeta$, which is one, counted with multiplicity. Lemma \ref{lem.evans} turns this into one eigenvalue $\omega_*$.

To locate it, let $p=\sum_jE_j\zeta^j$ and let $z_1$ be an approximate zero of $p$. For $|z|\le1$ and $|z_1|\le1$
\[
|p(z)-p(z_1)|\ge|z-z_1|\Bigl(|E_1|-\sum_{j\ge2}j|E_j|\Bigr).
\]
At the true zero $z_*$ of $E$ we have $|p(z_*)|\le7.441\cdot10^{-6}$, so $|z_*-z_1|$ is at most $(7.441\cdot10^{-6}+|p(z_1)|)$ divided by the bracket. Multiplication by $0.0015$, with every step rounded outward, gives the radius $1.0763\cdot10^{-7}$ about the point in the theorem. The lower end of the imaginary part is then at least $0.00242793$, and $\omega_*$ is an eigenvalue with positive imaginary part.
\end{proof}
```

![Left: the disc of Theorem 1.1, the square on which the winding number was also computed, and the certified eigenvalue $\omega_*$. The point marked [TKK] is the published numerical value. Right: the image of the circle under the Evans function winds once around zero. The dashed curve is the image of the square.](figures/rouche.png){width=95%}

<!-- audio-description
Left panel: a circle and a smaller dashed square around the centre omega zero in the complex plane. The certified eigenvalue lies inside both, to the right of the centre, and the published value lies almost at the centre. Right panel: the image of the circle and, inside it, the dashed image of the square are closed curves. Each goes once around the origin and stays away from it.
-->

**The argument principle.** The count was repeated on the boundary of the square of half-width $0.001$ about $\omega_0$, cut into $1024$ cells. On every cell the enclosure of $E$ excludes zero, with $|E|\ge0.04134$, and no enclosure is wider than $1.79$ percent of the modulus. The winding number is $1$. This is a consequence of the Rouché count together with the location of $\omega_*$ inside the square, and the second program computes it directly by adding certified increments of the argument.

```{=latex}
\begin{proof}[Proof of Theorem \ref{thm.second}]
The second program, described in Section 7.2, matches at $r=60$. Let $\widetilde E(\omega)$ be the function obtained when the two regular solutions, carried exactly to $r=60$, are paired with the truncated series $y_N$ of Section 4 in place of the exact decaying solutions. It is analytic on the larger disc $|\omega-\omega_0|\le0.1$. The program encloses $\widetilde E$ at $16$ points of the circle $|\omega-\omega_0|=0.0015$ and bounds it by $1.163\cdot10^{57}$, in its own normalization, on the larger disc. Cauchy's estimates bound the higher coefficients and the aliasing error of the discrete Fourier transform, so the $16$ values determine $\widetilde E$ on $B$ as a polynomial with a certified error. The same argument, applied to the minors of the regular pair at the same $16$ points, bounds their suprema on $B$. The difference $|E-\widetilde E|$ on $B$ is at most a sum of these suprema multiplied by the errors of Lemma \ref{lem.jost}, which are computed for all $\omega\in B$ together. This bound is added to the error of the polynomial. The Rouch\'e quotient, which is the sum of the moduli of the constant term, of all higher terms and of all errors, divided by the modulus of the linear term, is at most $0.34416581$. There is exactly one zero, and the localization step above encloses it in the ball of radius $2.754\cdot10^{-10}$ about
\[
0.439396592191827761+0.00242804599537156023\,i .
\]
The lower end of its imaginary part is at least $0.0024280458$. The zero is the one of Theorem \ref{thm.main}, since both programs treat the same disc and each finds one zero there.
\end{proof}
```

```{=latex}
\begin{proof}[Proof of Corollary \ref{cor.growth}]
Take an eigenfunction $(u,v)$ for $\omega_*$ and set $\varphi=u\,e^{4i\theta-i\omega_*t}+\bar v\,e^{i\bar\omega_*t}$. This is the perturbation of Section 2 for $m=2$, including the factor $e^{2i\theta}$, so it solves the linearized equation. By Section 4 the eigenfunction and its derivatives decay exponentially, and by Section 5 it is smooth at the origin. The two terms have different angular numbers, so they are orthogonal in every Sobolev space $H^s$, and $\|\varphi(t)\|_{H^s}=e^{\sigma t}\|\varphi(0)\|_{H^s}$. The interval for $\sigma$ follows from Theorem \ref{thm.second}.
\end{proof}
```

The two certified balls are consistent: the centre of the second lies within $4.01\cdot10^{-10}$ of the centre of the first, and the whole second ball within $6.77\cdot10^{-10}$, far inside the radius $1.0763\cdot10^{-7}$. Figure 3 shows them.

![The two certified enclosures of $\omega_*$ at two scales. The ball of the second program, with centre $c_2$ from Theorem 1.2, lies deep inside the ball of the first program, with centre $c_1$ from Theorem 1.1.](figures/zoom.png){width=95%}

<!-- audio-description
Left panel: the ball of the first program, with radius about one ten-millionth, and the second centre almost at its middle. Right panel: a magnified view in which the ball of the second program, about three hundred and ninety times smaller, is visible beside the first centre.
-->

The radius of the second ball is smaller than that of the first by a factor of about $390$.

# The computation {#sec.computation}

## Arithmetic of the first program {#sec.computation.first}

The first program is written in C99. It uses binary64 numbers and SSE2 instructions with directed rounding. The rounding direction is set by writing the control register of the processor directly, and the program tests at the start that each direction has the expected effect. It uses no function of the mathematical library, no fused multiply-add, no hardware square root and no extended-precision registers. A square root is computed approximately by Newton iteration and then corrected rigorously: if $x$ is the approximation and $F=x^2(1+t)$ with $|t|\le\eta<1$, then $|\sqrt F-x|\le|x|\,\eta$. The compiler could in principle reorder operations, so the flags forbid contraction and value-changing optimization, and the program was compiled at three optimization levels. The three outputs are identical byte by byte.

The outcome does not depend on the choice of the start point $R_1$ of the tail and of the point $R$ in Section 4. Table 2 lists five runs. All enclosures contain $\omega_*$.

| $R_1$ | $R$ | Radius | Pointwise width (percent) | Cell width (percent) |
|---:|---:|:--|---:|---:|
| 14 | 40 | $1.08\cdot10^{-7}$ | 0.036 | 1.79 |
| 12 | 40 | $1.76\cdot10^{-7}$ | 0.058 | 1.81 |
| 16 | 40 | $3.23\cdot10^{-6}$ | 1.07 | 2.82 |
| 14 | 36 | $8.61\cdot10^{-8}$ | 0.028 | 1.67 |
| 14 | 48 | $2.16\cdot10^{-7}$ | 0.069 | 1.83 |

: Radius of the enclosure of $\omega_*$ and relative widths on the square for five choices of $R_1$ and $R$. The tail expansion of the profile starts at $R_1$, and the regular and the decaying solutions are matched there. The decaying solutions are started at $R$. The pointwise width is the width of the enclosure of $E$ at the midpoint of a cell of the boundary, and the cell width is that of the enclosure over the whole cell. Each is the largest value over the $1024$ cells, in percent of $|E|$.

The first row $(R_1,R)=(14,40)$ gives the enclosure in Theorem \ref{thm.main}, and the remaining four rows confirm that the outcome is insensitive to these choices.

## The second program {#sec.computation.second}

The second program is written in Python on the interval type of the library mpmath with $30$ decimal digits. It finds its own enclosure
$$A^*\in[0.153099102859539321418848903,\;0.153099102859539321418850904],$$
which lies inside (3.2). It uses $50$ terms at the start and Taylor order $44$. The tail begins at $r=20$, where $f(20)\approx0.994961372034032$, with $13$ terms computed in exact rational arithmetic, and Lemma \ref{lem.tail} becomes $|f-g|\le2.65\cdot10^{-12}$. Lemma \ref{lem.jost} is applied at $R=60$ with $N=26$. The errors there are at most $1.47\cdot10^{-13}$ and $2.41\cdot10^{-14}$, and the contraction factors are $0.122$ and $0.026$. Only the exterior product of the two regular solutions is transported, from the origin to $r=60$, and the matching is done there.

The remainders of its long Taylor steps are controlled by the following lemma in place of a majorant equation.

```{=latex}
\begin{lemma}\label{lem.series}
Let $f(r_0+h)=\sum_nf_nh^n$ solve (1.2) near $r_0>0$, and let $b>0$, $C>0$ and $T\ge3$ be such that $|f_n|\le Cb^n/(n+1)^2$ for $n\le T$. Put $y=1/(br_0)$. If, for $n=T-1$,
\[
2y\,\frac{n+3}{n+2}+y^2\,\frac{n+3}{n+1}
+\frac{1+13.16^2C^2}{b^2}\,(1+y)^2\,\frac{(n+3)^2}{(n+2)(n+1)(n-1)^2}<1 ,
\]
then $|f_n|\le Cb^n/(n+1)^2$ for all $n$.
\end{lemma}
```

<!-- statement
id: lem-series
label: PROVED
-->

```{=latex}
\begin{proof}
Multiply (1.2) by $r^2$ and compare coefficients of $h^n$. The result expresses $f_{n+2}$ through $f_{n+1}$, $f_n$ and the coefficients of $f$ and $f^3$ of index $n$, $n-1$ and $n-2$. The coefficients of $f^3$ are bounded by using twice
\[
\sum_{i+j=n}\frac1{(i+1)^2(j+1)^2}\le\frac{8}{(n+1)^2}\cdot\frac{\pi^2}{6}<\frac{13.16}{(n+1)^2},
\]
where $\pi^2/6=\sum_{k\ge1}k^{-2}$; the bound holds because one of $i+1$, $j+1$ is at least $(n+2)/2$. Assume the bound up to index $n+1$ and insert it. After division by $Cb^{n+2}/(n+3)^2$ the right side is at most the left side of the condition in the lemma. Every term of that expression is nonincreasing in $n$, so if the condition holds for $n=T-1$ it holds for all larger $n$, and induction completes the proof.
\end{proof}
```

A similar condition controls the linear system for $(U,V)$, with $f^2$ as a known series. Let $z=1/(br_0)$ and $n=43$, and let $F$ bound $\sum_k|F_k|b^{-k}$, where $F_k$ are the Taylor coefficients at $r_0$ of $f^2$, or of the polynomial $g^2$ in the tail. If
$$2z+z^2+\frac{(3F+1+|\omega|)(1+z)^2}{b^2\,n(n+1)}<1,$$
then all Taylor coefficients of a solution satisfy $|x_m|\le Bb^m$ with $B=\max_{m\le44}|x_m|b^{-m}$. The proof is the same induction, without the cubic term, and the remainder of the step is a geometric series. For $r\ge20$ the program replaces $f^2$ by $g^2$. Let $\eta$ bound $|f^2-g^2|$ on the step; it follows from the bound of $|f-g|$ above and $f+g<2$. The error of a solution $x$ on a step satisfies a comparison inequality $e''\le ae+c$ with
$$a=\frac{63}{4r_0^2}+4+|\omega|,\qquad c=3\eta\sup|x|,$$
so the error at the end of the step is at most $(c/a)(\cosh(\sqrt a\,h)-1)$, and the error of the derivative at most $(c/\sqrt a)\sinh(\sqrt a\,h)$. The winding numbers on the circle, cut into $256$ arcs, and on the square, cut into $256$ cells, are both $1$.

## Tests of the programs {#sec.computation.tests}

A program that always reports success proves nothing, so both programs were also run with deliberate errors. Eleven altered copies of the C program were made. In the equations, one copy removes the coupling between $u$ and $v$, one changes the centrifugal coefficient, one changes the constant term and one changes a sign in the exterior product. In the error analysis, two copies round in a wrong direction, one uses a tail constant that is too small and one starts from a wrong bracket for the slope of the profile. Three copies use other discs: one has a wrong centre, one lies higher in the upper half plane, and one is the disc of radius $0.0004$ about the published value. All eleven copies refuse to certify. Two altered copies of the second program, one with $59$ in place of $63$ in (2.3) and one with the centre moved to $0.44500$, also refuse: their Rouché quotients exceed $1$.

A floating-point computation of a different kind agrees with the theorems. It uses spectral elements and exterior complex scaling, in which the radial variable is rotated into the complex plane at large $r$ and the slowly decaying mode becomes well localized. Four configurations give $0.43939659219(1)+0.002428046(1)\,i$. This computation is a check and is not part of the proof.

# Comparison with the published value {#sec.comparison}

Takeuchi, Kobayashi and Kasamatsu [TKK] report $|\mathrm{Re}\omega|=0.438969(2)$ and $\mathrm{Im}\omega=0.002429(2)$. The imaginary parts agree: the difference is $9.5\cdot10^{-7}$, within the quoted error. The real parts differ by $4.28\cdot10^{-4}$, about two hundred times the quoted error. We examined whether the two numbers refer to the same quantity.

**The units agree.** In [TKK] lengths are measured in $\xi=\hbar/\sqrt{m_a\mu}$, where $m_a$ is the atomic mass and $\mu$ the chemical potential, and the frequency is $\hbar\omega/\mu$. With their radial variable $\rho$ the diagonal part of the linearized operator is
$$-\frac12\frac{d^2}{d\rho^2}-\frac1{2\rho}\frac{d}{d\rho}+\frac{(2\pm m)^2}{2\rho^2}-1+2f^2 .$$
The substitution $\rho=r/\sqrt2$ turns this into the operator in (2.1), with the same $\omega$. No factor is lost, and the two values can be compared directly.

**The certified disc contains both values.** The published point $0.438969+0.002429\,i$ lies about $1.4\cdot10^{-6}$ from the centre $\omega_0$ of the disc in Theorem \ref{thm.main}. In that disc there is exactly one eigenvalue, and it is $\omega_*$. The published point therefore cannot be close to a second eigenvalue that our count missed. We read it as an approximation of $\omega_*$ whose real part has a larger error than was quoted.

**The grid is a plausible source.** The supplement of [TKK] extrapolates the real part to zero grid spacing with a quadratic law, $|\omega_R|=a_R(\Delta r)^2+|\Omega_\infty|$, with $a_R=-0.031606(7)$, for radii of the system between $1630$ and $1638$. At the spacing $0.2$ this correction is $1.26\cdot10^{-3}$, about three times the discrepancy. The final value therefore depends strongly on the extrapolation. We ran our own second-order finite-difference scheme on a disc of radius $1634$. Table 3 and Figure 4 show the result.

| Spacing $\Delta r$ | $\mathrm{Re}\omega$ | $\mathrm{Im}\omega$ | $\mathrm{Re}\omega-\mathrm{Re}\omega_*$ |
|---:|:--|:--|:--|
| 0.4 | 0.442819 | 0.002441 | $3.42\cdot10^{-3}$ |
| 0.2 | 0.440267 | 0.002438 | $8.70\cdot10^{-4}$ |
| 0.1 | 0.439615 | 0.002403 | $2.19\cdot10^{-4}$ |
| 0.05 | 0.439447 | 0.002402 | $5.01\cdot10^{-5}$ |

: Finite-difference values on a disc of radius $1634$, in floating-point arithmetic. Only the real part is used here. The imaginary parts of these finite-disc values differ from $\mathrm{Im}\omega_*$ by up to $2.7\cdot10^{-5}$, so the table is evidence about the real part only.

Figure 4 plots the real parts from Table 3 against $(\Delta r)^2$ together with the certified value and the extrapolated value from [TKK].

![The real part from our finite-difference scheme against the square of the grid spacing (points), a straight line through them (dashed), the certified value (solid line) and the published extrapolated value (cross). The computed values approach the certified one.](figures/spacing.png){width=80%}

<!-- audio-description
Four computed points lie close to a straight line when plotted against the square of the grid spacing. As the spacing goes to zero they approach the horizontal line at the certified value 0.439397. A cross at zero spacing marks the published value 0.438969, which lies clearly below that line.
-->

The values converge to $\mathrm{Re}\omega_*$ and not to $0.438969$. The error of our scheme has the opposite sign to the fitted $a_R$, so our discretization is not that of [TKK]. We did not rerun their scheme, and we do not claim to know which step of it causes the shift. What is proved is the location of the eigenvalue. The main physical conclusion of [TKK], that the vortex is dynamically unstable in the uniform system with a growth rate close to $0.0024$, is confirmed.

# Related work and prior art {#sec.related}

The existence and uniqueness of the vortex profiles are due to Hervé and Hervé [HH] and Chen, Elliott and Qi [CEQ]. For trapped condensates, Kollár and Pego [KP] computed the spectrum about vortices with an Evans function and with the Krein signature. In a trap the spectrum is discrete, and the slowly decaying component that dominates the present problem is absent. For the uniform system, the unstable eigenvalues of multiply quantized vortices were computed numerically by Aranson and Steinberg [AS]. For degree two, [TKK] studied growing discs, and Giacomelli and Carusotto [GC] repeated that study, then simulated the linearized equation in time with an absorbing layer that imitates outgoing conditions, and found the growth rate $0.00242$, in agreement with [TKK].

For degree one the linearized equation has been studied in depth. Gravejat, Pacherie and Smets [GPS] proved orbital stability. Collot, Germain and Pacherie [CGP], Palacios and Pusateri [PP], and Lührmann, Schlag and Shahshahani [LSS] studied linearized estimates about the degree-one vortex; [CGP] shows in particular that there are no unstable eigenvalues in that case.

For higher degrees, the introduction of [GPS] recalls that vortices with $d\ge2$ are known to be unstable in several senses, which depend on what is meant by stability. The introduction of [CGP] says that higher-degree vortices are expected to be unstable. In the Ginzburg-Landau theory of superconductivity, Guo [Guo] proved that symmetric vortices with large charge and large coupling constant are unstable. For the static problem, Del Pino, Liu, Musso, Wei and Yang [DLMWY] determine the Morse index for degrees two and three, and Rens [Rens] treats degrees four through eight with computer assistance and under a stated condition. Wang, Wei and Ye [WWY] treat the magnetic vortex of degree two, and Chen, Gui, Liu, Yang and Yang [CGLYY] a related complex sine-Gordon equation. Del Pino, Juneman, Musso and Wei [DJMW], who study vortex filaments, note that a description of the splitting mechanism of multiple vortices is not yet available. A static index concerns directions in which the energy decreases. When the number of such directions is even, it does not by itself force a complex eigenvalue of the linearized Gross-Pitaevskii equation, which is the subject here.

A search of arXiv, OpenAlex, Crossref, Zenodo and GitHub on 24 December 2026 for the terms degree two vortex, doubly quantized vortex, Gross-Pitaevskii, linearized and spectral instability found no proof of an unstable eigenvalue for the degree-two vortex on the whole plane and no certified value. We read the passages of the cited preprints that bear on this question and the abstracts of [AS] and [Guo], and we did not search subscription databases.

# Concluding remarks {#sec.conclusion}

The degree-two vortex of the Gross-Pitaevskii equation on the plane has a quadrupole mode that grows exponentially in the linearized equation, and its complex frequency is now known with rigorous error bounds. At large distance the mode is the sum of a part that decays fast and an oscillating wave that decays slowly, at a rate of about $0.0016$ per unit length. The wave is present in both components, of angular numbers four and zero. It carries energy away slowly, and this weak coupling to the outside is reflected in the small growth rate.

The proof works on the whole plane and needs no truncation to a disc. The algebraic tail of the vortex, which decays only like $2/r^2$, and the slow exponential decay of the mode are both treated by explicit estimates on a half line. What remains for the computer is an integration over a short interval and one application of Rouché's theorem with a large margin.

The result says that the vortex is spectrally unstable. It does not say how a solution of the nonlinear equation (1.1) leaves the vortex, and it does not exclude other unstable eigenvalues outside the disc or in other angular channels.

# Code and data {#sec.code .unnumbered}

The code and data are archived in the repository

<https://github.com/mik-tf/gross-pitaevskii-degree-two-vortex-instability>

The code and data are archived at https://github.com/mik-tf/gross-pitaevskii-degree-two-vortex-instability (DOI: 10.5281/zenodo.25619370). File names below are relative to the folder of the paper.

- `code/gp_deg2_evans_cert.c` is the first program and proves Theorem \ref{thm.main}, Lemma \ref{lem.tail} and the numerical hypotheses of Lemma \ref{lem.jost}. It runs in less than a second on one core. Its output is `logs/certifier_output.txt`.
- `code/gp_deg2_indep_iv.py` is the second program and proves Theorem \ref{thm.second}. In our run it took about six minutes of elapsed time on a shared machine. Its output is `logs/indep_iv_output.txt`.
- `code/red_tests.sh` builds the eleven altered copies and checks that each one refuses to certify. The outcomes are in `logs/red_tests.txt` and, for the second program, in `logs/indep_iv_red_tests.txt`.
- `code/run_checks.sh` runs either program. With the word `first` it builds the first program at three optimization levels, checks that the three outputs are identical, that they equal the logged output and that the compiled code contains no fused multiply-add instruction, and repeats the eleven rejections. The build record is `code/build_record.txt`. With the word `second` it runs the second program and compares the result with `logs/indep_iv_certified.txt`, which is the logged output without the running times.
- `code/crosscheck_ecs.py` and `code/fd_replication.py` are the floating-point computations of Sections 7.3 and 8.
- `figures/make_figures.py` draws the figures.

The first program is compiled with gcc 13.3.0 and the flags below, at any of the levels `-O0`, `-O2` and `-O3`.

```
gcc -std=c99 -msse2 -mfpmath=sse -mno-avx -mno-fma
    -ffp-contract=off -frounding-math -fno-fast-math
    -fno-builtin -Wall -O2
    -o cert code/gp_deg2_evans_cert.c
```

The linked program depends on the C library only. The second program was run with Python 3.12 and mpmath 1.2.1. The file `SHA256SUMS` lists the checksums of the code, the logs and the figures.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Hiromitsu Takeuchi, Michikazu Kobayashi and Kenichi Kasamatsu, whose numerical study of the doubly quantized vortex in *Is a doubly quantized vortex dynamically unstable in uniform superfluids?*, Journal of the Physical Society of Japan 87 [TKK], is the starting point of the theorem proved here.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic), Gemini (Google) and Grok (xAI) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, literature search, packaging and drafting.

# References {#sec.references .unnumbered}

[AS] I. Aranson, V. Steinberg, *Stability of multicharged vortices in a model of superflow*, Phys. Rev. B 53 (1996), 75-78, <https://doi.org/10.1103/PhysRevB.53.75>.

[CEQ] X. Chen, C. M. Elliott, T. Qi, *Shooting method for vortex solutions of a complex-valued Ginzburg-Landau equation*, Proc. Roy. Soc. Edinburgh Sect. A 124 (1994), 1075-1088, <https://doi.org/10.1017/S0308210500030122>.

[CGLYY] S. Chen, C. Gui, Y. Liu, J. Yang, W. Yang, *Symmetry breaking for the complex sine-Gordon equation*, preprint, 2026, [arXiv:2606.14104](https://arxiv.org/abs/2606.14104).

[CGP] C. Collot, P. Germain, E. Pacherie, *Estimates for the Gross-Pitaevskii equation linearized around a vortex*, preprint, 2025, [arXiv:2503.02953](https://arxiv.org/abs/2503.02953).

[DJMW] M. del Pino, R. Juneman, M. Musso, J. Wei, *On the vortex filament conjecture for the Gross-Pitaevskii equation*, preprint, 2026, [arXiv:2609.13078](https://arxiv.org/abs/2609.13078).

[DLMWY] M. del Pino, Y. Liu, M. Musso, J. Wei, W. Yang, *Nondegeneracy and Morse Index of Ginzburg-Landau Vortices*, preprint, 2026, [arXiv:2608.04976](https://arxiv.org/abs/2608.04976).

[GC] L. Giacomelli, I. Carusotto, *Ergoregion instabilities in rotating two-dimensional Bose-Einstein condensates: new perspectives on the stability of quantized vortices*, Phys. Rev. Research 2 (2020), 033139, [arXiv:1905.02447](https://arxiv.org/abs/1905.02447).

[GPS] P. Gravejat, E. Pacherie, D. Smets, *On the stability of the Ginzburg-Landau vortex*, preprint, 2021, [arXiv:2106.02511](https://arxiv.org/abs/2106.02511).

[Guo] Y. Guo, *Instability of symmetric vortices with large charge and coupling constant*, Comm. Pure Appl. Math. 49 (1996), 1051-1080.

[HH] Rose-Marie Hervé, Michel Hervé, *Étude qualitative des solutions réelles d'une équation différentielle liée à l'équation de Ginzburg-Landau*, Ann. Inst. H. Poincaré Anal. Non Linéaire 11 (1994), 427-440, <https://doi.org/10.1016/S0294-1449(16)30182-2>.

[KP] R. Kollár, R. L. Pego, *Spectral stability of vortices in two-dimensional Bose-Einstein condensates via the Evans function and Krein signature*, Appl. Math. Res. Express 2012 (2012), 1-46, [arXiv:1103.0157](https://arxiv.org/abs/1103.0157).

[LSS] J. Lührmann, W. Schlag, S. Shahshahani, *On the Gross-Pitaevskii evolution linearized around the degree-one vortex*, preprint, 2025, [arXiv:2503.07345](https://arxiv.org/abs/2503.07345).

[PP] J. M. Palacios, F. Pusateri, *Linearized dynamic stability for vortices of Ginzburg-Landau evolutions*, preprint, 2024, [arXiv:2409.04393](https://arxiv.org/abs/2409.04393).

[Rens] D. Rens, *Computer-assisted Morse indices of nonmagnetic Ginzburg-Landau vortices of degrees four through eight*, preprint, 2026, [arXiv:2612.04434](https://arxiv.org/abs/2612.04434).

[TKK] H. Takeuchi, M. Kobayashi, K. Kasamatsu, *Is a doubly quantized vortex dynamically unstable in uniform superfluids?*, J. Phys. Soc. Jpn. 87 (2018), 023601, [arXiv:1710.10810](https://arxiv.org/abs/1710.10810).

[WWY] S. Wang, J. Wei, Z. Ye, *Nondegeneracy of the degree-two magnetic Ginzburg-Landau vortex*, preprint, 2026, [arXiv:2612.07059](https://arxiv.org/abs/2612.07059).
