# OBM (Orthogonal Breathing Model)

`OBM` is a semiempirical multireference electronic-structure framework and library (`libgxtb` / `libobm` / `obm`) covering the periodic table ($`1 \le Z \le 103`$) for ground- and low-lying singlet excited-state potential energy surfaces, minimum-energy conical intersection (`MECI`) searches, nonadiabatic coupling calculations, and analytic nuclear Hessians.

## Overview

Built upon the charge-breathing contracted valence basis (`Breathing`) and finite-electronic-temperature reference free-energy functional of `FOMO-g-xTB`, `OBM` applies a two-stage intra- and inter-atomic symmetric Löwdin orthogonalization (`Orthogonal`) to construct an orthogonal atomic-orbital frame and a zero-double-counting normal-ordered range-separated many-body Hamiltonian. Its first concrete parameterization-free model, **`OBM1`**, takes all underlying atomic and range-separation parameters directly from `g-xTB` without introducing additional empirical fitting parameters:

- **`OBM1/CASCI`**: spin-pure ($`\hat{S}^2 = 0`$) dense singlet complete active space configuration interaction with automated degenerate-shell completion and optional `MOKIT`-inspired pair-density active-orbital selection;
- **`OBM1/MRCI`**: spin-pure ($`\hat{S}^2 = 0`$) first-order multireference configuration interaction (`FOCI / MRCIS`) spanning the `CAS`, `1h`, `1p`, and `1h1p` excitation sectors relative to a closed-shell core vacuum;
- **Analytic derivatives, couplings, and Hessians**: closed-form nuclear gradients of both roots, difference-gradient vectors $`\mathbf{g}_{01}`$, branching-plane coupling vectors $`\mathbf{h}_{01}`$, nonadiabatic coupling vectors $`\mathbf{d}_{01}`$, and pure analytic two-state nuclear Hessians $`\nabla_{\mathbf{R}}^2 E_{0,1}`$ (`obm.hessian`) evaluated via upper-layer density-factor adjoints, two-stage spectral orthogonalization pullbacks, and lower-layer coupled-perturbed `CP-g-xTB` linear response.

For the theory, build instructions and API examples, see [docs/method.md](docs/method.md), [docs/install.md](docs/install.md) and [docs/usage.md](docs/usage.md).

## TODO

- Couple large-active-space multireference calculations (such as `MRCI`) with `DMRG` to improve solver capability and computational speed for large molecular systems.
