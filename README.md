# Spectral instability of the degree-two vortex of the Gross-Pitaevskii equation on the plane

Michaël Perreault (ORCID 0009-0003-0017-7658), Independent researcher.

Version 1.0.1, 2026-12-25.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25619370.svg)](https://doi.org/10.5281/zenodo.25619370)

## Main results

The vortex of degree two of the Gross-Pitaevskii equation on the whole plane is spectrally unstable. In the angular channel m = 2 of the linearized operator, the disc of radius 0.0015 about 0.43897 + 0.00243 i contains exactly one eigenvalue. It lies within 1.0763e-7 of 0.43939659255855656 + 0.0024280461570040644 i, and its imaginary part is at least 0.00242793. A second program on separate interval software gives the radius 2.76e-10 around 0.439396592191828 + 0.002428045995372 i.

The proof is computer assisted. The result is about the linearized equation only: nonlinear instability is not proved, and nothing is claimed about eigenvalues outside the disc or in other channels. No independent mathematician has checked the proof.

## Contents

- `paper.md`, `gross-pitaevskii-degree-two-vortex-instability.pdf`: the paper.
- `intro/`: an introduction for general readers.
- `code/`, `logs/`: the programs and their recorded output.
- `figures/`: the figures and the script that draws them.
- `PROVENANCE.md`: the timeline and the authorship.

## Verification

With gcc and Python 3 with mpmath, from this folder:

```
sha256sum -c SHA256SUMS
bash code/run_checks.sh first out
bash code/run_checks.sh second out
```

The second check takes about six minutes on one core. Each ends with the line "the output agrees with the log".

## Licenses

The paper, introduction and figures are under CC BY 4.0 (`LICENSE-paper.md`). The code is under the MIT license (`LICENSE`).
