---
title: 'Will a double whirlpool stay whole? An introduction to a computer-assisted proof'
description: "An introduction, almost without equations, to a computer-assisted proof that the double vortex of the Gross-Pitaevskii equation is unstable."
author: "Michaël Perreault"
date: "2026-12-25"
format: "article"
toc: false
mainfont: "Latin Modern Roman"
monofont: "Latin Modern Mono"
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Will a double whirlpool stay whole?"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    ```
---

**Abstract.** In a superfluid, rotation comes in whirlpools whose strength is a whole number. A whirlpool of double strength is expected to split into two single ones, but on an unbounded plane the tendency is so weak that it is hard to tell from no tendency at all. This introduction explains, almost without equations, how a computer-assisted proof shows that the double vortex is unstable to small disturbances in the standard model of a superfluid, and how it corrects a published number in the fourth decimal place. It accompanies the research paper *Spectral instability of the degree-two vortex of the Gross-Pitaevskii equation on the plane*.

**Keywords.** superfluid; quantized vortex; instability; computer-assisted proof; interval arithmetic; introductory text.

*Version 1.0.1, 2026-12-25. DOI: [10.5281/zenodo.25619370](https://doi.org/10.5281/zenodo.25619370). CC BY 4.0.*

# Whirlpools that come in whole numbers {#sec.whirlpools .unnumbered}

Stir a cup of coffee and it turns as fast or as slowly as you like. A superfluid is different. This is a fluid without friction, such as liquid helium near absolute zero or a cloud of very cold atoms. It is described by a single wave, and a wave must fit together with itself after one trip around a circle. It can therefore turn once, twice or three times along the way, but never one and a half times.

A whirlpool in a superfluid thus carries a whole number, called its **degree**. At its centre the fluid is absent, and around the centre the wave turns as many times as the degree says. Such a whirlpool is called a **quantized vortex**. This text is about the vortex of degree two.

# Why it should split {#sec.split .unnumbered}

A double vortex costs more energy than two single vortices far apart. That suggests that it should come apart, and in experiments with cold atoms in a trap double vortices do split [SSV].

![The expected fate of a double vortex. Light areas contain little fluid. The pictures are drawn as an illustration and are not a simulation.](figures/split.png){width=95%}

<!-- audio-description
Three square pictures side by side show a dark blue fluid seen from above. In the first there is one round bright hole. In the second the hole is stretched from left to right. In the third there are two separate smaller holes.
-->

The energy argument is incomplete, however. In a fluid without friction energy is conserved, so the vortex cannot simply slide down to a state of lower energy. A spinning top is in a similar position. It could lower its energy by falling over, and yet it stays upright while it spins fast. To know whether the double vortex splits, one has to ask how a small disturbance develops in time.

# A pitch and a growth rate {#sec.frequency .unnumbered}

The standard model of a superfluid is the **Gross-Pitaevskii equation**. A small disturbance of a vortex behaves in it like the sound of a bell: it is a mixture of tones. Each tone is described by a complex number
$$\omega=\text{(real part)}+\text{(imaginary part)}\,i .$$
The real part is the pitch, which says how fast the tone oscillates. The imaginary part says how its strength changes. If it is zero, the tone keeps its strength forever. If it is positive, the tone grows exponentially, and the vortex is unstable.

For the double vortex the dangerous tone is the one that stretches the core into an oval. In 2018 Hiromitsu Takeuchi, Michikazu Kobayashi and Kenichi Kasamatsu computed it with great care [TKK]. They found
$$\text{real part }0.438969,\qquad\text{imaginary part }0.002429 .$$
The growth rate is positive but tiny. The tone goes through almost 29 full oscillations before its strength has grown by the factor $e\approx2.7$.

So small a number calls for caution. A computer cannot store an infinite plane, so one computes in a large disc and on a grid of points, and then estimates what would happen on an infinite plane and with an infinitely fine grid. The growing tone fades extremely slowly away from the vortex, over hundreds of times the width of the core, and it feels the edge of the disc. An estimate of this kind is strong evidence, but it does not exclude that the true growth rate is zero.

# What the paper proves {#sec.result .unnumbered}

The research paper replaces the estimate by a theorem about the infinite plane.

**The theorem.** The double vortex has a growing tone. Its real part is $0.4393966$ and its imaginary part is $0.0024280$, and both numbers are certain to all the digits shown. Among disturbances of this oval shape, a small disc of the complex plane that contains this value holds no other tone.

![The disc in which the theorem counts the tones of oval shape. It contains exactly one. The cross is the value published in 2018, and the dot is the value proved in the paper.](figures/disc.png){width=60%}

<!-- audio-description
A circle is drawn in a plane whose horizontal axis is the real part of the frequency and whose vertical axis is the imaginary part. A cross marked published lies at its centre. A dot marked proved lies at the same height, a little to the right, well inside the circle.
-->

The proof agrees with the growth rate found in 2018 within the error that was quoted: 0.002428 against 0.002429, with a quoted error of 0.000002. The pitch is different: the published value is too low by about $0.00043$. That is small, but it is about two hundred times the error that was quoted.

Are these perhaps two different tones? The theorem says no. The published value lies almost at the centre of the disc, and the disc contains only one tone of oval shape. The units also agree. A plausible source of the difference is the step from a finite grid to an infinitely fine one. The correction made in that step was about three times as large as the difference. A separate computation of our own on finite grids, which are not the same as those of the published study, is reported in the paper. Its pitch moves towards the proved value as the grid is refined.

# How a computer can prove something {#sec.method .unnumbered}

A computer rounds almost every number it handles. The proof takes this into account by never trusting a rounded number on its own. It uses **intervals**: every quantity is held between a lower and an upper bound, and each rounding is made outwards. The true value is then always inside, as long as the program and the processor do what they should.

The infinite plane is dealt with by hand. Far from the vortex, the paper describes the fluid and the tone by formulas with explicit error bounds. The computer works only on the finite part in the middle.

It remains to count tones. The paper builds a function of $\omega$, called an **Evans function**, that is zero exactly at the tones. To count its zeros in a disc one does not have to find them. One walks once around the edge of the disc and watches the value of the function. The number of times this value winds around zero is the number of zeros inside. On this walk the value winds around zero once, so there is exactly one tone in the disc. A sharper estimate then says where it is.

Two programs carry out this plan. They are written in different languages, use different interval software and join the pieces at different places. Both find one tone, and the second one locates it about 390 times more precisely. The programs were also run with deliberate mistakes built in, and every one of these altered copies failed to give a proof, as it should.

# What the result covers {#sec.scope .unnumbered}

The theorem is about small disturbances, for which the equation can be simplified to a linear one. It says that a small oval deformation grows. It does not follow the vortex further, and it does not prove that the double vortex ends as two single ones.

The setting is also an ideal one. The fluid fills the whole plane, there is no trap that holds it, and there is no friction. In a real experiment the size of the cloud and the shape of the trap influence the growth rate.

Finally, the count concerns one small disc and one kind of deformation. That is enough to prove instability, since a single growing tone is sufficient.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Hiromitsu Takeuchi, Michikazu Kobayashi and Kenichi Kasamatsu, whose numerical study of the doubly quantized vortex in *Is a doubly quantized vortex dynamically unstable in uniform superfluids?*, Journal of the Physical Society of Japan 87 [TKK], led us to the question on which the paper is built.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic), Gemini (Google) and Grok (xAI) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.paper .unnumbered}

The full paper, with the proofs, is *Spectral instability of the degree-two vortex of the Gross-Pitaevskii equation on the plane*, by Michaël Perreault.

The repository for the paper, its code and its data is https://github.com/mik-tf/gross-pitaevskii-degree-two-vortex-instability, and the archived DOI is added in version 1.0.1. The first program takes less than a second to run, and the second one takes a few minutes.

# References {#sec.references .unnumbered}

[SSV] Y. Shin, M. Saba, M. Vengalattore, T. A. Pasquini, C. Sanner, A. E. Leanhardt, M. Prentiss, D. E. Pritchard, W. Ketterle, *Dynamical instability of a doubly quantized vortex in a Bose-Einstein condensate*, Phys. Rev. Lett. 93 (2004), 160406, [arXiv:cond-mat/0407045](https://arxiv.org/abs/cond-mat/0407045).

[TKK] H. Takeuchi, M. Kobayashi, K. Kasamatsu, *Is a doubly quantized vortex dynamically unstable in uniform superfluids?*, J. Phys. Soc. Jpn. 87 (2018), 023601, [arXiv:1710.10810](https://arxiv.org/abs/1710.10810).
