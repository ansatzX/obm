# The `OBM` Framework: Bridging `g-xTB` and Multireference Photochemistry

This document presents the motivation, historical context, physical contrast between `g-xTB` and `OM2`, and complete mathematical formulation of the `OBM` (`Orthogonal Breathing Model`, implemented in `libgxtb` / `libobm` / `obm`) semiempirical multireference framework and its first concrete model, **`OBM1`** (defaulting to a range-separated two-body kernel matched directly to `g-xTB`, while retaining the historical full-range two-body kernel as a `TOML` configuration option).

---

## 1. Background and Conceptual Progression

### 1.1 From `g-xTB` Excited-State Screening to the Single-Reference Bottleneck at Conical Intersections

Recently, `g-xTB` was extended to excited-state calculations and high-throughput screening of organic light-emitting molecules (`ChemRxiv`, [`doi:10.26434/chemrxiv.15013339/v1`](https://doi.org/10.26434/chemrxiv.15013339/v1)). The initial motivation was straightforward: given its computational speed and access to excited-state observables, `g-xTB` could be handed directly to automated workflows to pre-screen minimum-energy conical intersection (`MECI`) geometries and supply initial guesses for higher-level `DFT` or multireference refinements.

Practical exploration revealed two contrasting facts:

1. Across diverse conjugated organic chromophores, `g-xTB` reproduces vertical excitation trends reasonably well, indicating that Grimme's periodic-table tight-binding parameterization and dynamically charge-breathing contracted valence basis (`q-vSZP`) already provide a physically sound one-electron potential and atomic interaction scale for excited-state electronic structure;
2. Near $`S_0 / S_1`$ conical intersection seams (`MECI`), however, closed-shell single-reference approximations fail severely: strong static correlation between the ground and first excited singlet states induces reference instability and wrong seam dimensionality, preventing a physically valid description of the two-dimensional branching plane and intersection geometry.

### 1.2 The Legacy of Prof. Walter Thiel and `OM2/MRCI`, and the Subsequent Gap in Semiempirical Multireference Methods

In the history of computational photochemistry and electronic-structure theory, **Prof. Walter Thiel** (1949–2019) established a monumental theoretical and software edifice for semiempirical quantum chemistry and nonadiabatic dynamics. From his foundational contributions to the `MNDO` formalism and its $`d`$ orbital extension `MNDO/d`, Prof. Thiel identified a root deficiency of traditional zero-differential-overlap (`ZDO`) approximations: neglecting the orthogonalization of the overlap matrix $`\mathbf{S}`$ systematically corrupts Pauli repulsion, torsional barriers, and excited-state ordering. To resolve this from first principles within a semiempirical setting, he systematically developed the orthogonalization-corrected `OM1`, `OM2`, and `OM3` Hamiltonians. Crucially, he united the `OM2` effective Hamiltonian with spin-adapted graphical unitary group multireference configuration interaction (`GUGA-MRCI`), analytic energy gradients, nonadiabatic coupling vectors, and trajectory surface-hopping dynamics inside the `MNDO` program suite, creating **`OM2/MRCI`**. For more than two decades, `OM2/MRCI` stood as virtually the only practical method capable of describing multi-state excited potential energy surfaces, biradical bond rearrangements, true two-dimensional conical intersection (`MECI`) topologies, and long-timescale nonadiabatic dynamics self-consistently in full nuclear dimensionality at semiempirical cost.

The author began systematically studying the `MNDO` formalism and program architecture following Prof. Thiel's passing. Yet in the years after Prof. Thiel passed away in 2019, foundational development of semiempirical multireference methods—particularly toward broader periodic-table coverage and modern contracted basis frameworks—experienced a prolonged hiatus. Over the same period, research across computational chemistry shifted heavily toward data-driven machine-learning interatomic potentials (MLIPs) and neural-network potentials. The author likewise worked extensively on excited-state mechanisms of aggregation-induced emission (`AIE`) systems and nonadiabatic MLIPs, repeatedly confronting the intrinsic challenges of preserving conical-intersection seam topology, ensuring out-of-distribution reliability in strongly distorted geometries, and scaling reference quantum-chemical data generation.

### 1.3 Chronology of the `OBM` Formulation and the Role of `MOKIT`

Revisiting the semiempirical multireference paradigm and extending it across the periodic table crystallized through a sequence of research efforts and academic exchanges:

- In **2024**, **[Prof. Zhigang Shuai](https://myweb.cuhk.edu.cn/shuaizhigang)** and **[Prof. Weitang Li](https://myweb.cuhk.edu.cn/liweitang)** introduced the author to central scientific problems in excited-state dynamics, inspiring the author's sustained attention to this field;
- In **2025**, discussions on semiempirical electronic-structure methods and tight-binding parameterization took place with **[Prof. Zikuan Wang](https://faculty.sdu.edu.cn/wangzikuan1/en/index.htm)**;
- In **2026**, while continuing work on `AIE` excited states and nonadiabatic machine-learning potential energy surfaces, discussions on nonadiabatic dynamics and semiempirical multireference approaches took place with **[Prof. Linjun Wang](https://person.zju.edu.cn/en/linjunwang)** and **[Prof. Deping Hu](https://fas.bnu.edu.cn/jyjg/xsgk/hxx1/xsszhx/hxfx2/51d1b4e5a4ce45869792942c5387f708.htm)**;
- In **September 2026**, the author benefited greatly from discussions with **[Prof. Yubing Si](https://orcid.org/0000-0003-3593-5941)**, and obtained presentation materials from Prof. Zikuan Wang's earlier conference lecture on fine-tuning `xTB` parameters with small electronic-structure datasets.

In turning this direction into an operational, general-purpose engine, **[`MOKIT` (Molecular Orbital KIT)](https://gitlab.com/jxzou/mokit)**—developed by **[Dr. Jingxiang Zou](https://aacct.hqu.edu.cn/info/1064/2977.htm)**—and its open-source codebase played a pivotal role. Historically, a major barrier preventing multireference methods from achieving the black-box, cross-molecule automation of single-reference `DFT` has been the manual selection, localization, bonding–antibonding pairing, and step-to-step tracking of active orbitals. `MOKIT` provides a mature algorithmic framework and clean open-source implementations for automated active-orbital identification, projection-based orbital pairing, localization transforms, and multi-solver multireference workflows. Combining `g-xTB`'s periodic-table ($1 \le Z \le 103$) charge-breathing reference field, `libcint` and `PySCF` integral and quantum-chemistry infrastructure, and source-integrated **`MOKIT` automated orbital-pairing and active-space construction routines** made it possible to build an automated, full-periodic-table semiempirical multireference nonadiabatic dynamics engine without manual orbital intervention.

Carrying forward the core physical principle of `OM2/MRCI`—an explicitly orthogonalized effective valence Hamiltonian coupled to multireference configuration interaction—`OBM` takes `g-xTB`'s **dynamically charge-breathing contracted valence basis (`Breathing`) and finite-temperature fractional-occupation reference field** as its one-electron generator, maps the orbitals onto an orthogonal valence frame via **two-stage symmetric Löwdin orthogonalization (`Orthogonal`)**, constructs a zero-double-counting normal-ordered many-body Hamiltonian without introducing new empirical fitting parameters, and attaches spin-pure `CASCI` and `MRCI` solvers together with closed-form `Z-vector` coupled-perturbed analytic derivatives. The general methodological framework is named **`Orthogonal Breathing Model` (`OBM`)**, and its first concrete model using unmodified `g-xTB` atomic parameters is designated **`OBM1`**. All downfolding identities, normal-ordered contractions, and analytic adjoint derivative equations were verified symbolically with `SymPy` prior to C11 implementation and evaluated against `DFT`-level conical intersection geometries on the `MECI-242` benchmark.

---

## 2. Why `g-xTB` Cannot Be Treated Like `OM2`: Fundamental Physical Differences and Architectural Consequences

At first glance, one might imagine building a periodic-table successor to `OM2/MRCI` simply by taking converged molecular orbitals from `g-xTB` and feeding them into an `OM2`-style `MRCI` program. **In practice, such a direct transplant fails fundamentally.** The reason is that `g-xTB` and `OM2` are built upon two essentially different electronic-structure foundations. Nearly every mathematical and algorithmic mechanism in `OBM` exists specifically to reconcile a structural incompatibility between `g-xTB`'s underlying Kohn–Sham tight-binding functional and explicit multireference wavefunction correlation.

### 2.1 What `g-xTB` Actually Is (Froitzheim, Müller, Hansen & Grimme, 2025)

Whereas `MNDO` and `OM2` (Weber & Thiel, *Theor. Chem. Acc.* **2000**, *103*, 495–506) are parameterized approximations to **restricted Hartree–Fock (`RHF`)** wavefunction theory, `g-xTB` (Froitzheim, Müller, Hansen & Grimme, [`ChemRxiv` 2025, `doi:10.26434/chemrxiv-2025-bjxvt`](https://doi.org/10.26434/chemrxiv-2025-bjxvt)) is formulated explicitly as a **fourth-order tight-binding (`DFTB4`-type) expansion of range-separated hybrid meta-GGA Kohn–Sham density functional theory (`KS-DFT`)**, parameterized across $`Z = 1\text{--}103`$ to emulate **`ωB97M-V / def2-TZVPPD`**.

Starting from the `ωB97M-V` Kohn–Sham energy decomposition

$$
E^{\mathrm{DFT}}[\rho] = E_{NN} + T_s + V_{Ne}[\rho] + E_{\mathrm{H}}[\rho] + E_{\mathrm{XC}}^{\mathrm{sr}}[\rho, \nabla\rho, \tau] + E_{\mathrm{X}}^{\mathrm{lr,HF}} + E_{\mathrm{C}}^{\mathrm{NL}}[\rho],
$$

`g-xTB` absorbs frozen atomic cores into per-element energy increments $`E^{\mathrm{incr}}`$, expands the valence density around a superposition of neutral spherical reference atoms $`\rho_0 = \sum_A \sum_{l_A} \rho_{0,l_A}`$ as $`\rho = \rho_0 + \delta\rho`$, partitions the density fluctuation $`\delta\rho`$ into Mulliken shell partial charges $`\{q_{l_A}\}`$ and atomic partial charges $`\{q_A = \sum_{l_A} q_{l_A}\}`$, expands the short-range semi-local exchange–correlation energy $`E_{\mathrm{XC}}^{\mathrm{sr}}[\rho_0 + \delta\rho]`$ through **fourth order** in $`\delta\rho`$, and retains **unshifted range-separated Fock exchange** acting directly on the full valence single-particle density matrix $`\mathbf{P}_0`$. Its total ground-state energy combines ten coupled physical terms (Eq. 6 of Froitzheim et al., 2025):

$$
E^{\mathrm{g\text{-}xTB}}[\mathbf{P}_0; \mathbf{R}] = E^{\mathrm{incr}} + E^{\mathrm{rep}}(\mathbf{q}^{\mathrm{EEQBC}}, \mathbf{R}) + \mathrm{Tr}\!\left[\bigl(\mathbf{H}^{\mathrm{EHT}} + \mathbf{H}^{\mathrm{ACP}}\bigr)\mathbf{P}_0\right] + E^{(1)} + E^{(2)} + E^{\mathrm{AES}} + E^{(3)} + E^{(4)} + E^{\mathrm{lr,MFX}}[\mathbf{P}_0] + E^{\mathrm{OFX}}[\mathbf{P}_0] + E^{\mathrm{revD4}}(\mathbf{q}, \mathbf{R}).
$$

Five concrete physical features separate `g-xTB` from traditional `MNDO`/`OMx` and earlier `GFNn-xTB` models:

**1. Geometry- and charge-breathing non-orthogonal `q-vSZP` Gaussian basis.** Each valence atomic orbital $`\varphi_{\kappa,A}`$ is a deeply contracted Gaussian ($`N_{\mathrm{pr}} \le 9`$) whose contraction coefficients breathe linearly with an effective environment charge $`q^{\mathrm{eff}}_A`$:

$$
\varphi_{\kappa,A}(\mathbf{r}; q^{\mathrm{eff}}_A) = \sum_{\lambda\in\kappa} \bigl(c_{0,\lambda,A} + c_{1,\lambda,A}\,q^{\mathrm{eff}}_A\bigr)\,\chi_{\lambda,A}(\zeta_{\lambda,A}), \qquad q^{\mathrm{eff}}_A = k_{0,A}\bigl(q^{\mathrm{EEQBC}}_A + k_{1,A}(q^{\mathrm{EEQBC}}_A)^2\bigr) + k_{2,A}\sqrt{\mathrm{CN}_A} + k_{3,A}\,\mathrm{CN}_A\,q^{\mathrm{EEQBC}}_A,
$$

where $`\mathbf{q}^{\mathrm{EEQBC}}(\mathbf{R})`$ is solved prior to `SCF` via a classical **bond-capacity electronegativity equilibration (`EEQBC`)** linear system and $`\mathrm{CN}_A(\mathbf{R})`$ is a coordination number. Consequently, the AO overlap matrix $`\mathbf{S}(\mathbf{R}, \mathbf{q}^{\mathrm{EEQBC}}(\mathbf{R})) \neq \mathbf{I}`$ is both **explicitly non-orthogonal** and **implicitly coupled to global nuclear coordinates** through $`\partial\mathbf{q}^{\mathrm{EEQBC}} / \partial\mathbf{R}`$.

**2. Diatomic-frame scaled `EHT` and high angular-momentum ($`l`$) Atomic Correction Potentials (`ACP`s).** Rather than evaluating an ab-initio kinetic plus nuclear-attraction core integral matrix, $`\mathbf{H}^{\mathrm{EHT}}`$ scales atom-pair overlap blocks $`\widetilde{\mathbf{S}}^{\mathrm{sc}}`$ separately in local diatomic $`(\sigma, \pi, \delta)`$ frames with coordination-number ($`\mathrm{CN}`$) dependent shell levels $`H_{l_A}(\mathrm{CN}_A)`$ and distance polynomials $`\Pi_{l_A l_B}(R_{AB})`$, while $`\mathbf{H}^{\mathrm{ACP}} = (\mathbf{S}^{\mathrm{ACP}})^\top\mathbf{S}^{\mathrm{ACP}}`$ projects onto Gaussian spherical harmonics ($`s, p, d, f`$) to compensate for omitted polarization shells and short-range basis incompleteness.

**3. Nonlinear $`E^{(1)}\text{--}E^{(4)}`$ short-range `XC` fluctuations and damped fourth-order multipole `AES`.** `g-xTB` embeds short-range dynamic exchange–correlation and dielectric screening directly inside its `SCF` potential through an explicit first-order chemical-potential shift $`E^{(1)}`$ (with error-function ($`\mathrm{erf}`$) smoothed derivative-discontinuity switching $`f^{(1)}(q_A)`$), exponentially screened second-order shell Hubbard interactions $`\gamma^{(2)}_{l_A l_B}(R_{AB})`$, damped anisotropic multipoles $`E^{\mathrm{AES}}`$ up to quadrupole–quadrupole ($`R_{AB}^{-9}`$), third-order offsite and onsite Hubbard-derivative couplings $`E^{(3)}`$, fourth-order charge confinement $`E^{(4)} = \frac{1}{24}\sum_A \Gamma^{(4)} q_A^4`$, and charge-dependent `revD4` dispersion.

**4. Full-valence range-separated Fock exchange (`MFX` + `OFX`).** To emulate `ωB97M-V` without defining an arbitrary reference density matrix, `g-xTB` evaluates Mulliken-approximated nonlocal exchange over the **full valence density matrix** $`\mathbf{P}_0`$ using a Yukawa/error-function range-separated kernel (Eqs. 41–43 of Froitzheim et al., 2025):

$$
\gamma^{\mathrm{MFX}}_{l_A l_B}(R_{AB}) = \frac{\alpha + \beta\,\mathrm{erf}(\omega R_{AB})}{R_{AB} + \tilde{\eta}_{AB}^{-1}\exp\!\bigl[-(k_{\mathrm{MFX},1} + k_{\mathrm{MFX},2} R^0_{AB})R_{AB}\bigr]}, \qquad (\alpha = 0.15,\quad \beta = 1 - \alpha = 0.85,\quad \omega = 0.20\ a_0^{-1}),
$$

paired with Rüdenberg rotational-invariance-corrected onsite exchange integrals $`E^{\mathrm{OFX}}`$ scaled by the short-range exact-exchange fraction $`\alpha = 0.15`$.

**5. Zero-temperature single-determinant parameterization domain.** Standalone `g-xTB` strictly enforces $`T = 0\ \mathrm{K}`$ integer Aufbau occupations (excluding narrow-gap $`< 2\ \mathrm{eV}`$ molecules during parameter fitting) and relies on numerical differentiation in its original reference implementation.

### 2.2 Six Fundamental Divergences Between `OM2` and `g-xTB`, and How `OBM` Resolves Each One

| Physical Dimension | `OM2/MRCI` (Weber & Thiel, 2000) | `g-xTB` Reference (Froitzheim et al., 2025) | Failure Mode Under Naive `OM2`-Style Porting | `OBM` Architectural Resolution |
|---|---|---|---|---|
| **1. Reference theory & correlation content** | Restricted Hartree–Fock (`RHF`); explicit bare 1e core $`\mathbf{h}_{\mathrm{OM2}}`$; identical two-body kernel $`V`$ in `SCF` and `CI`; zero `DFT` correlation in Fock operator | `DFTB4` surrogate of `ωB97M-V` range-separated hybrid `KS-DFT`; no bare $`\mathbf{h}`$; SR dynamic `XC` embedded in $`E^{\mathrm{EHT}}, E^{(1)\text{--}(4)}`$; LR exchange weighted by $`\alpha + \beta\,\mathrm{erf}(\omega R)`$ | Full-range `CI` double-counts SR correlation; one-body subtraction $`\boldsymbol{\Sigma}_{\mathrm{corr}}`$ breaks core-partition invariance (`CASCI` vs `MRCI`) or collapses stretched polar bonds | **Range-separated two-body kernel matching (`OBM1` default, `two_body = "srobm"`)**: `MC-srDFT` long-range kernel $`W^{\mathrm{LR}}(r_{\mathrm{eff}}) = [\alpha + \beta\,\mathrm{erf}(\omega r_{\mathrm{eff}})]V_{\mathrm{scr}}`$ reading `[exchange]` dynamically with $`\boldsymbol{\Sigma}_{\mathrm{corr}} \equiv \mathbf{0}`$ (retaining the historical full-kernel $`a_x = 0.55`$ stage as optional `two_body = "full"`) |
| **2. Atomic basis & overlap metric** | Fixed, geometry-independent minimal Slater orbitals; `NDDO` orthogonal model ($`\mathbf{S} = \mathbf{I}`$ in 2e integrals) with parametric 3-center core corrections | Deeply contracted non-orthogonal `q-vSZP` GTOs ($`\mathbf{S} \neq \mathbf{I}`$) whose radial contractions breathe with global geometry via `EEQBC` charges $`\mathbf{q}^{\mathrm{EEQBC}}(\mathbf{R})`$ and $`\mathrm{CN}_A(\mathbf{R})`$ | Ignoring $`\mathbf{S}`$ violates orthonormality; single-shot $`\mathbf{S}^{-1/2}`$ mixes intra-atomic $`s/p/d/f`$ shells and breaks local $`SO(3)`$ invariance of 1-center 4-index integrals $`\mathbf{U}^{(A)}`$; missing $`\partial\mathbf{q}^{\mathrm{EEQBC}}/\partial\mathbf{R}`$ corrupts forces | **Two-stage symmetric Löwdin orthogonalization** ($`\mathbf{D} = \mathrm{diag}_A(\mathbf{S}_{AA}^{1/2})`$, $`\mathbf{M} = \mathbf{D}^{-1}\mathbf{S}\mathbf{D}^{-1}`$, $`\mathbf{X} = \mathbf{M}^{1/2}\mathbf{D}\mathbf{C}`$) + Daleckii–Krein spectral pullback + transposed `EEQBC` breathing-basis response |
| **3. Near-degeneracy `SCF` at `MECI` seams** | Fractional-occupation (`FOMO`) or half-electron `RHF` directly on a linear two-electron Fock operator | $`T = 0\ \mathrm{K}`$ integer Aufbau `RKS` trained on closed-shell gaps $`> 2\ \mathrm{eV}`$ with strong nonlocal `MFX` exchange | At twisted double bonds and biradical `MECI`s, HOMO–LUMO crossing causes discontinuous occupation flips, `DIIS` oscillation, and cusped potential surfaces | **Variational finite-temperature `FOMO-g-xTB` Mermin free energy** $`\Omega_{\mathrm{ref}} = E^{\mathrm{g\text{-}xTB}} - T_{\mathrm{el}} S_{\mathrm{el}}`$ ($`T_{\mathrm{el}} = 4000\ \mathrm{K}`$, $`8000\ \mathrm{K}`$ homotopy warm-start) with exact coupled orbital–temperature response |
| **4. Frontier orbital ordering & point-group degeneracies** | Minimal valence spectrum where frontier $`\pi/\pi^*`$ orbitals stay isolated near the gap in small organic chromophores | `RSH` nonlocal exchange + $`\mathrm{CN}`$ shifts + `ACP`s push $`\sigma`$, lone-pair, and $`\pi`$ levels across one another along nuclear displacements; exact $`e`$ symmetry degeneracies in $`D_{6h}, D_{3h}`$ rings | Energy-ordered `3+3` active windows hop discontinuously along trajectories and stencils ("window-hopping noise") and split degenerate $`e`$ shells, violating rotational and gauge invariance | **History-free `MOKIT`-inspired regularized pair-density selector** (`active_selector = "mokit"`, scored consistently with the active 2e kernel) + **adaptive degenerate-shell completion** $`\mathrm{CAS}(2k_o, k_o + k_v)`$ up to 8 active orbitals |
| **5. Singlet eigenproblem & dynamic-correlation scaling** | Small selected `GUGA-MRCI` reference spaces with explicit four-index MO integral transformation | Periodic-table valence AO dimensions up to hundreds of orbitals; multi-sector dark and bright singlets in symmetric chromophores | Diagonal-seeded iterative `Davidson` skips dark $`S_1`$ roots in orthogonal irreps by $`> 3\ \mathrm{eV}`$ despite $`< 10^{-11}`$ residual; $`O(n^4)`$ MO ERI tables become prohibitive | **Default spin-pure ($`\hat{S}^2 = 0`$) BLAS/LAPACK dense singlet `CASCI`** (`175 / 490 / 1764` CSFs, zero root-skipping) + **three-index pair-factorized matrix-free `FOCI / MRCI`** ($`O(n^{2.94})`$ empirical single-core scaling) |
| **6. Gradients, nonadiabatic couplings & Hessians** | Constant-basis `CP-HF` with analytical ZDO integral derivatives | Highly nonlinear Fock couplings ($`E^{(1)\text{--}(4)}`$ with $`\mathrm{erf}`$ switching, `AES` $`R^{-9}`$ multipoles, `MFX/OFX`, `revD4`, diatomic-frame $`\widetilde{\mathbf{S}}^{\mathrm{sc}}`$, `ACP`s, breathing `q-vSZP`); no analytic gradients in original `g-xTB` | Finite-difference gradients and Hessians are prohibitively slow and fail across active-window switches or near conical intersections | **Single 4-RHS `CP-g-xTB` `Z-vector` adjoint panel** yielding exact $`\nabla E_{0,1}, \mathbf{g}_{01}, \mathbf{h}_{01}, \mathbf{d}_{01}^{\mathrm{exact}}, \mathbf{d}_{01}^{\mathrm{ETF}}`$ at $`\sim 1.5\times`$ energy cost + **pure analytic Wigner $`(2n+1)`$ / `CP-CI` / nilpotent `Jet` two-state nuclear Hessians** (`obm.hessian`) |

---

## 3. Two-Layer Computational Architecture (`libgxtb` and `libobm`)

`OBM` separates lower-layer tight-binding reference and coupled response evaluation (`libgxtb`) from upper-layer orthogonal downfolding, active-space rotation, spin-pure configuration interaction, and density-adjoint pullbacks (`libobm` / `obm`). Along the forward pass and reverse or second-order derivative passes, data flows across nine deterministic stages without intermediate disk I/O or $`O(n^4)`$ integral storage:

$$
(Z_A, \mathbf{R}_A) \longrightarrow \bigl(\mathbf{q}^{\mathrm{EEQBC}}, \mathbf{S}\bigr) \longrightarrow \bigl(\mathbf{C}, \boldsymbol{\epsilon}, \mathbf{n}, \Omega_{\mathrm{ref}}\bigr) \longrightarrow \mathbf{X} \longrightarrow \mathbf{Y} = \mathbf{X}\mathbf{U} \longrightarrow \bigl(E_{\mathrm{core}}^{\mathrm{NO}}, \mathbf{F}_0, \mathbf{B}, \mathbf{R}\bigr) \longrightarrow \bigl(E_{0,1}, \mathbf{c}_{0,1}\bigr)
$$

| Stage | Layer | Physical & Mathematical Operation | Inputs $`\longrightarrow`$ Outputs |
|---:|---|---|---|
| **1** | Lower (`libgxtb`) | **`EEQBC` charge equilibration & breathing `q-vSZP` basis**: solve pre-SCF geometric charges $`\mathbf{q}^{\mathrm{EEQBC}}(\mathbf{R})`$, contract charge-breathing valence GTOs, evaluate overlap $`\mathbf{S}`$, scaled diatomic `EHT`, and `ACP` projectors | $`(Z_A, \mathbf{R}_A) \longrightarrow \mathbf{q}^{\mathrm{EEQBC}}(\mathbf{R}),\ \{\varphi_\mu\},\ \mathbf{S},\ \mathbf{H}^{\mathrm{EHT}},\ \mathbf{H}^{\mathrm{ACP}}`$ |
| **2** | Lower (`libgxtb`) | **Variational `FOMO-g-xTB` reference (`4000 K`)**: converge generalized Roothaan–Hall SCF ($`\mathbf{F}\mathbf{C} = \mathbf{S}\mathbf{C}\,\mathrm{diag}(\boldsymbol{\epsilon})`$) with Fermi–Dirac occupations $`\mathbf{n}`$ ($`8000\ \mathrm{K} \to 4000\ \mathrm{K}`$ homotopy fallback) | $`(\mathbf{S}, \mathbf{q}^{\mathrm{EEQBC}}) \longrightarrow \mathbf{C},\ \boldsymbol{\epsilon},\ \mathbf{n},\ \mathbf{P}_0,\ \Omega_{\mathrm{ref}}`$ |
| **3** | Upper (`libobm`) | **Two-stage symmetric Löwdin orthogonalization**: intra-atomic $`\mathbf{D} = \mathrm{diag}_A(\mathbf{S}_{AA}^{1/2})`$ followed by unit-diagonal inter-atomic metric $`\mathbf{M} = \mathbf{D}^{-1}\mathbf{S}\mathbf{D}^{-1}`$ preserving local $`SO(3)`$ multiplet covariance | $`(\mathbf{S}, \mathbf{C}) \longrightarrow \mathbf{X} = \mathbf{M}^{1/2}\mathbf{D}\mathbf{C}\quad (\mathbf{X}^\top\mathbf{X} = \mathbf{I}_n)`$ |
| **4** | Upper (`obm`) | **Active-space construction & shell completion**: retain canonical frontier order (`canonical`) or rotate occupied/virtual blocks via regularized pair-density Gram eigenbases (`mokit`), then complete adjacent degenerate shells $`\mathrm{CAS}(2k_o, k_o + k_v)`$ | $`(\mathbf{X}, \boldsymbol{\epsilon}, \mathbf{n}) \longrightarrow \mathbf{U} \in O(o)\times O(v),\ \mathbf{Y} = \mathbf{X}\mathbf{U},\ (k_o, k_v)`$ |
| **5** | Upper (`libobm` / `obm`) | **Normal-ordered downfolding & 3-index factorization**: construct the `OBM1` range-separated normal-ordered Hamiltonian (`two_body = "srobm"`, $`W^{\mathrm{LR}}(r_{\mathrm{eff}})`$ with $`\boldsymbol{\Sigma}_{\mathrm{corr}} \equiv \mathbf{0}`$; or historical `two_body = "full"` with $`a_x = 0.55`$) and rank $`T_{\mathrm{pair}}`$ pair factors | $`(\mathbf{Y}, \boldsymbol{\epsilon}, \mathbf{n}, \Omega_{\mathrm{ref}}) \longrightarrow E_{\mathrm{core}}^{\mathrm{NO}},\ \mathbf{F}_0,\ \mathbf{B},\ \mathbf{R}\in\mathbb{R}^{n^2\times T_{\mathrm{pair}}}`$ |
| **6** | Upper (`libobm` / `obm`) | **Spin-pure ($`\hat{S}^2 = 0`$) singlet diagonalization**: default BLAS/LAPACK dense singlet `CASCI` (`175 / 490 / 1764` CSFs, eliminating root-skipping) or matrix-free three-index `Thick-Restart Davidson` `FOCI / MRCI` (`0h0p + 1h + 1p + 1h1p`) | $`(E_{\mathrm{core}}^{\mathrm{NO}}, \mathbf{F}_0, \mathbf{B}, \mathbf{R}) \longrightarrow (E_0, E_1),\ (\mathbf{c}_0, \mathbf{c}_1)`$ |
| **7** | Upper (`libobm` / `obm`) | **Reverse-mode density, rotation & spectral pullbacks**: extract state and transition 1-RDMs $`\boldsymbol{\gamma}^{(IJ)}`$ and 3-index pair adjoints $`(\overline{\mathbf{B}}, \overline{\mathbf{R}})`$, pull back through `mokit` rotation $`\mathbf{U}`$ and Daleckii–Krein square roots $`(\mathbf{M}^{1/2}, \mathbf{D})`$ | $`(\mathbf{c}_0, \mathbf{c}_1) \longrightarrow \mathbf{g}_{\mathrm{direct}}^{(IJ)},\ \overline{\mathbf{S}},\ \overline{\mathbf{C}},\ \overline{\boldsymbol{\epsilon}},\ \overline{\mathbf{n}}`$ |
| **8** | Lower (`libgxtb`) | **Single 4-RHS `CP-g-xTB` `Z-vector` & `EEQBC` closure**: solve shared coupled orbital–charge–temperature linear system for $`(E_0, E_1, \mathbf{h}_{01}, \mathbf{d}_{01}^{\mathrm{MO}})`$ + transposed `EEQBC` breathing forces in one pass | $`(\overline{\mathbf{S}}, \overline{\mathbf{C}}, \overline{\boldsymbol{\epsilon}}, \overline{\mathbf{n}}) \longrightarrow \nabla E_{0,1},\ \mathbf{g}_{01},\ \mathbf{h}_{01},\ \mathbf{d}_{01}^{\mathrm{exact}},\ \mathbf{d}_{01}^{\mathrm{ETF}}`$ |
| **9** | Both (`obm.hessian`) | **Pure analytic two-state nuclear Hessians**: solve $`3N_{\mathrm{at}}`$ first-order `CP-g-xTB` & projected `CP-CI` tangents, propagate fixed-density second derivatives (`gx_mixed`) through nilpotent hyper-dual $`\mathrm{Jet}(v, a, b, h)`$ algebra | $`(Z_A, \mathbf{R}_A) \longrightarrow \nabla_{\mathbf{R}}^2 E_0,\ \nabla_{\mathbf{R}}^2 E_1`$ |

---

## 4. Lower Reference Field: `EEQBC` Breathing Basis and Finite-Temperature `FOMO-g-xTB`

### 4.1 `EEQBC` Charge-Breathing Contracted Valence Basis

Given $`N_{\mathrm{at}}`$ nuclei with atomic numbers $`\{Z_A\}`$ ($`1 \le Z_A \le 103`$) and Cartesian coordinates $`\mathbf{R} = \{\mathbf{R}_A\}`$ in bohr, `libgxtb` first evaluates coordination numbers $`\mathrm{CN}_A(\mathbf{R})`$ and solves the boundary-constrained electronegativity equilibration (`EEQBC`) linear system for pre-SCF geometric charges $`\mathbf{q}^{\mathrm{EEQBC}}(\mathbf{R})`$. Through Eqs. 10–11 of Froitzheim et al. (2025), these charges and coordination numbers determine each atom's radial contraction coefficients in the `q-vSZP` Gaussian valence basis $`\{\varphi_\mu(\mathbf{R}, \mathbf{q}^{\mathrm{EEQBC}}(\mathbf{R}))\}_{\mu=1}^n`$, yielding the non-orthogonal AO overlap matrix

$$
S_{\mu\nu}\bigl(\mathbf{R}, \mathbf{q}^{\mathrm{EEQBC}}(\mathbf{R})\bigr) = \langle \varphi_\mu \mid \varphi_\nu \rangle.
$$

Because every primitive contraction weight carries an explicit $`\partial c_{\lambda,A} / \partial q^{\mathrm{eff}}_A = c_{1,\lambda,A}`$ sensitivity, any nuclear displacement $`\mathrm{d}\mathbf{R}`$ perturbs $`\mathbf{S}`$, $`\mathbf{H}^{\mathrm{EHT}}`$, $`\mathbf{H}^{\mathrm{ACP}}`$, and one-center exchange integrals both **directly** (fixed-contraction nuclear motion) and **indirectly** via $`\mathrm{d}\mathbf{q}^{\mathrm{EEQBC}} = (\partial\mathbf{q}^{\mathrm{EEQBC}} / \partial\mathbf{R})\,\mathrm{d}\mathbf{R}`$.

### 4.2 Finite-Electronic-Temperature Mermin Reference (`FOMO-g-xTB`)

To eliminate discrete Kohn–Sham occupation flips and `DIIS` limit cycles when the HOMO–LUMO gap closes near conical intersections or biradical transition states, `OBM` replaces `g-xTB`'s $`T = 0\ \mathrm{K}`$ step-function occupation with a variational **Mermin electronic free-energy functional** at fixed electronic temperature $`T_{\mathrm{el}} = 4000\ \mathrm{K}`$ ($`\beta_{\mathrm{el}} = 1 / (k_B T_{\mathrm{el}})`$, `etemp = 4000.0`). If a strongly distorted geometry fails to converge directly at $`4000\ \mathrm{K}`$ from the atomic guess, `libgxtb` automatically converges an elevated-temperature auxiliary pass at $`T_{\mathrm{retry}} = 8000\ \mathrm{K}`$ (`etemp_retry = 8000.0`) and uses its converged density matrix to warm-start a second solve back at $`T_{\mathrm{el}} = 4000\ \mathrm{K}`$, ensuring that every single-point evaluation lands on the **exact same $`4000\ \mathrm{K}`$ stationary free-energy surface**.

For a closed-shell system with $`N_{\mathrm{el}} = 2o`$ valence electrons, the self-consistent generalized Roothaan–Hall eigenproblem and Fermi–Dirac fractional occupations $`\mathbf{n} = (n_1,\dots,n_n)`$ satisfy

$$
\mathbf{F}[\mathbf{P}_0]\,\mathbf{C} = \mathbf{S}\mathbf{C}\,\mathrm{diag}(\boldsymbol{\epsilon}), \qquad \mathbf{C}^\top\mathbf{S}\mathbf{C} = \mathbf{I}_n, \qquad \mathbf{P}_0 = \mathbf{C}\,\mathrm{diag}(\mathbf{n})\,\mathbf{C}^\top,
$$

$$
n_r = \frac{2}{1 + \exp\bigl[\beta_{\mathrm{el}}(\epsilon_r - \mu)\bigr]}, \qquad \sum_{r=1}^{n} n_r = N_{\mathrm{el}} = 2o,
$$

where the chemical potential $`\mu`$ enforces exact electron-number conservation, and the converged reference free energy $`\Omega_{\mathrm{ref}}`$ is

$$
\Omega_{\mathrm{ref}} = E^{\mathrm{g\text{-}xTB}}[\mathbf{P}_0; \mathbf{R}] - T_{\mathrm{el}} S_{\mathrm{el}}(\mathbf{n}), \qquad S_{\mathrm{el}}(\mathbf{n}) = -2k_B \sum_{r=1}^{n}\left[\frac{n_r}{2}\ln\frac{n_r}{2} + \left(1 - \frac{n_r}{2}\right)\ln\left(1 - \frac{n_r}{2}\right)\right].
$$

At self-consistency, $`\Omega_{\mathrm{ref}}`$ is variationally stationary with respect to all $`\mathbf{S}`$ orthonormal orbital rotations and all number-conserving occupation fluctuations ($`\partial\Omega_{\mathrm{ref}} / \partial n_r = \mu`$ for $`\sum_r \mathrm{d}n_r = 0`$), providing an infinitely differentiable reference manifold across frontier orbital degeneracies.

---

## 5. Two-Stage Symmetric Löwdin Orthogonalization (`Orthogonal Breathing` Frame)

To construct a second-quantized many-body Hamiltonian on top of `g-xTB`'s non-orthogonal breathing basis without introducing three- and four-center two-electron integrals, `OBM` maps the molecular orbitals $`\mathbf{C}`$ onto an explicitly orthogonalized atomic-orbital (`OAO`) frame.

Crucially, **a single-shot global Löwdin transformation $`\mathbf{S}^{-1/2}`$ is mathematically unsuitable**. When an atom carries multiple shells of the same or different angular momenta (or radial polarization shells in heavier elements), taking a global square root of $`\mathbf{S}`$ in one step mixes intra-atomic shells simultaneously with anisotropic inter-atomic neighbor overlaps. That mixing breaks the local $`SO(3)`$ spherical-tensor rotational covariance of the intra-atomic four-index Coulomb–exchange tensor $`\mathbf{U}^{(A)}`$, causing total energies to vary artificially under rigid molecular rotations unless $`\mathbf{U}^{(A)}`$ is re-transformed at $`O(n^4)`$ cost.

`OBM` prevents this by factoring the metric square root into **two rigorously covariant stages**:

**Stage 1 (Intra-atomic block symmetric orthogonalization).** On each atom $`A`$ (with $`z_A`$ valence AOs), form the symmetric principal square root of its purely on-atom overlap block $`\mathbf{S}_{AA}`$:

$$
\mathbf{D} = \mathrm{diag}_{A=1,\dots,N_{\mathrm{at}}}\bigl(\mathbf{S}_{AA}^{1/2}\bigr), \qquad \mathbf{D}^{-1} = \mathrm{diag}_{A=1,\dots,N_{\mathrm{at}}}\bigl(\mathbf{S}_{AA}^{-1/2}\bigr).
$$

Because $`\mathbf{S}_{AA}`$ depends only on the spherically symmetric intra-atomic shell basis on atom $`A`$, $`\mathbf{S}_{AA}^{1/2}`$ commutes with $`SO(3)`$ spatial rotations on each angular-momentum subspace.

**Stage 2 (Unit-diagonal inter-atomic metric orthogonalization).** Define the reduced inter-atomic overlap metric $`\mathbf{M}`$, whose on-atom diagonal blocks are exact identity matrices, and evaluate its symmetric principal square root via spectral decomposition $`\mathbf{M} = \mathbf{V}\,\mathrm{diag}(\mathbf{w}^2)\,\mathbf{V}^\top`$ ($`w_i > 0`$):

$$
\mathbf{M} = \mathbf{D}^{-1}\mathbf{S}\mathbf{D}^{-1} \quad \bigl(\mathbf{M}_{AA} = \mathbf{I}_{z_A}\bigr), \qquad \mathbf{M}^{1/2} = \mathbf{V}\,\mathrm{diag}(\mathbf{w})\,\mathbf{V}^\top.
$$

**Stage 3 (Orthogonal-frame molecular-orbital coefficients).** Map $`\mathbf{C}`$ into the `OAO` representation via

$$
\mathbf{X} = \mathbf{M}^{1/2}\mathbf{D}\mathbf{C} \in \mathbb{R}^{n\times n}.
$$

Exact MO orthonormality in the Euclidean `OAO` inner product follows identically:

$$
\mathbf{X}^\top\mathbf{X} = \mathbf{C}^\top\mathbf{D}\mathbf{M}^{1/2}\mathbf{M}^{1/2}\mathbf{D}\mathbf{C} = \mathbf{C}^\top\mathbf{D}\bigl(\mathbf{D}^{-1}\mathbf{S}\mathbf{D}^{-1}\bigr)\mathbf{D}\mathbf{C} = \mathbf{C}^\top\mathbf{S}\mathbf{C} = \mathbf{I}_n.
$$

Physically, $`\mathbf{X}`$ encodes both the **charge-breathing radial adaptation** of `g-xTB`'s `q-vSZP` shells (`Breathing`) and **exact inter-atomic Pauli overlap orthogonalization** (`Orthogonal`), while preserving strict three-dimensional rotational and atomic-permutation invariance.

---

## 6. Two-Body Kernels, Three-Index Factorization, and Reference Double-Counting Resolution in `OBM1`

### 6.1 Base Screened Two-Body Kernel (`V_scr`) and Three-Index Factorization

In the `OAO` basis, `OBM` constructs its base two-electron interaction $`V_{\mathrm{scr}}`$ directly from `g-xTB`'s elemental hardness scales without adding new empirical element parameters:

**1. Hardness-calibrated one-center four-index tensor.** On each atom $`A`$, the analytical spherical four-index Coulomb–exchange tensor over its valence shells is scaled by $`s_{\mathrm{1c}}^{(Z_A)} = \eta_{\mathrm{g\text{-}xTB}}^{(A)} / U_{ss,\mathrm{raw}}^{(A)}`$ (with optional global or elemental scale `s1c_scale`), yielding $`U^{(A)}_{\alpha\beta,\gamma\delta}`$ ($`\alpha,\beta,\gamma,\delta \in A`$).

**2. Two-center `MNOK` damped monopole interaction.** Between distinct atoms $`A \neq B`$, electron–electron repulsion is governed by the Mataga–Nishimoto–Ohno–Klopman (`MNOK`) kernel

$$
\Gamma_{AB}(\mathbf{R}) = \begin{cases}
\dfrac{1}{r_{\mathrm{eff},AB}}, & A \neq B, \\
0, & A = B,
\end{cases} \qquad r_{\mathrm{eff},AB} = \sqrt{R_{AB}^2 + \frac{4}{(\gamma_A + \gamma_B)^2}}, \qquad R_{AB} = \lVert \mathbf{R}_A - \mathbf{R}_B \rVert_2,
$$

where $`\gamma_A`$ is the `g-xTB` elemental hardness parameter (`gam`, optionally scaled by `gamma_scale`).

For any symmetric `OAO` density matrix $`\mathbf{Q} \in \mathbb{R}^{n\times n}`$ and orbital basis $`\mathbf{Y} = \mathbf{X}\mathbf{U}`$ ($`\mathbf{U} \in O(n)`$ being the identity in canonical mode or the block-diagonal active-space rotation in `mokit` mode), define the Coulomb and exchange superoperators $`J[\mathbf{Q}]`$, $`K[\mathbf{Q}]`$, and $`\mathcal{G}_{(u,v)}[\mathbf{Q}] = u\,J[\mathbf{Q}] + v\,K[\mathbf{Q}]`$:

$$
J_{\alpha\beta}[\mathbf{Q}] = \sum_{\gamma,\delta\in A} \widetilde{U}^{(A)}_{\alpha\beta,\gamma\delta}\,Q_{\gamma\delta} + \delta_{\alpha\beta}\sum_{B\neq A} \widetilde{\Gamma}_{AB}\,\mathrm{Tr}_B(\mathbf{Q}), \qquad K_{\alpha\gamma}[\mathbf{Q}] = \begin{cases}
\displaystyle\sum_{\beta,\delta\in A} \widetilde{U}^{(A)}_{\alpha\beta,\gamma\delta}\,Q_{\beta\delta}, & A = B, \\
\widetilde{\Gamma}_{AB}\,Q_{\alpha\gamma}, & A \neq B,
\end{cases}
$$

where $`(\widetilde{\mathbf{U}}^{(A)}, \widetilde{\Gamma}_{AB}) = (\mathbf{U}^{(A),\mathrm{LR}}, \Gamma^{\mathrm{LR}}_{AB})`$ in the default range-separated `OBM1` Hamiltonian (`two_body = "srobm"`, Section 6.3), and $`(\mathbf{U}^{(A)}, \Gamma_{AB})`$ when selecting the historical unattenuated full kernel (`two_body = "full"`, Section 6.2).

Let $`T_{\mathrm{pair}} = \sum_{A=1}^{N_{\mathrm{at}}} z_A^2`$ denote the total count of intra-atomic AO pairs $`u \equiv (A, \alpha\beta)`$. Defining the three-index raw pair-density factor $`\mathbf{B} \in \mathbb{R}^{n^2 \times T_{\mathrm{pair}}}`$ and kernel-weighted factor $`\mathbf{R} \in \mathbb{R}^{n^2 \times T_{\mathrm{pair}}}`$,

$$
B_{pq,(A,\alpha\beta)} = Y_{\alpha p} Y_{\beta q}, \qquad R_{pq,(A,\alpha\beta)} = \sum_{\gamma,\delta\in A} \widetilde{U}^{(A)}_{\alpha\beta,\gamma\delta}\,B_{pq,(A,\gamma\delta)} + \delta_{\alpha\beta}\sum_{B\neq A} \widetilde{\Gamma}_{AB}\sum_{\gamma\in B} Y_{\gamma p} Y_{\gamma q},
$$

every two-electron MO integral across the entire $`n`$ orbital space factorizes identically as an inner product of length $`T_{\mathrm{pair}}`$ ($`T_{\mathrm{pair}} \ll n^2`$):

$$
(pq \mid rs) = \sum_{u=1}^{T_{\mathrm{pair}}} B_{pq,u}\,R_{rs,u}.
$$

`OBM` therefore **never allocates or transforms an $`O(n^4)`$ four-index MO integral table**.

### 6.2 Historical Development: Why `OM2` Downfolding Breaks Over `g-xTB`, and the Limits of Full-Kernel One-Body Subtraction (`two_body = "full"`)

Partition the $`n`$ orthonormal molecular orbitals $`\mathbf{Y} = \mathbf{X}\mathbf{U}`$ into $`N_c = o - k_o`$ doubly occupied core orbitals $`\mathcal{C}`$, $`k_o + k_v`$ active orbitals $`\mathcal{A}`$ (default $`k_o = k_v = 3`$), and $`N_v = n - N_c - (k_o + k_v)`$ external virtual orbitals $`\mathcal{E}`$:

$$
\mathcal{H}_{\mathrm{MO}} = \mathcal{C} \oplus \mathcal{A} \oplus \mathcal{E}, \qquad \lvert\Phi_{\mathcal{C}}\rangle = \prod_{c=1}^{N_c} a_{c\alpha}^\dagger a_{c\beta}^\dagger \lvert 0\rangle.
$$

On a `3+3` window, both `CASCI` and `MRCI` (`FOCI`) normal-order with respect to the **same** $`N_c = o - 3`$ vacuum $`\lvert\Phi_{\mathcal{C}}\rangle`$: `CASCI` freezes $`\mathcal{C}`$, whereas `FOCI` variationally admits single holes (`1h`, `1h1p`) out of $`\mathcal{C}`$ without shifting the normal-ordering vacuum to $`N_c = 0`$. Let $`\mathbf{D}_{\mathrm{res}}`$ denote the `OAO` residual valence density outside the solver core $`\mathcal{C}`$:

$$
\mathbf{D}_{\mathrm{res}} = \mathbf{X}\,\mathrm{diag}(\mathbf{n})\,\mathbf{X}^\top - 2\mathbf{Y}_{\mathcal{C}}\mathbf{Y}_{\mathcal{C}}^\top = \mathbf{P}_{\mathrm{OAO}} - \mathbf{C}_{\mathrm{solver}}.
$$

**1. Exact core-partition invariance in `OM2/MRCI` (`RHF` reference).** In `OM2`, the `SCF` Fock operator is pure Hartree–Fock with a bare core $`\mathbf{h}_{\mathrm{OM2}}`$ and the exact same two-body interaction $`\mathcal{G}_{(1, -1/2)} = J - \tfrac{1}{2}K`$ used in `CI`:

$$
\mathbf{F}_{\mathrm{OM2}} = \mathbf{h}_{\mathrm{OM2}} + \left(J - \frac{1}{2}K\right)[\mathbf{P}_{\mathrm{OAO}}].
$$

Subtracting the Hartree–Fock potential of the correlated electrons $`\mathbf{D}_{\mathrm{res}} = \mathbf{P}_{\mathrm{OAO}} - \mathbf{C}_{\mathrm{solver}}`$ cancels $`\mathbf{P}_{\mathrm{OAO}}`$ identically:

$$
\mathbf{F}_{\mathrm{OM2}} - \left(J - \frac{1}{2}K\right)[\mathbf{D}_{\mathrm{res}}] \equiv \mathbf{h}_{\mathrm{OM2}} + \left(J - \frac{1}{2}K\right)[\mathbf{C}_{\mathrm{solver}}].
$$

The resulting full-space many-body Hamiltonian $`\hat{H}_{\mathrm{full}}^{\mathrm{OM2}}`$ is completely independent of the core–active boundary $`N_c`$.

**2. Historical full-kernel stage and one-body un-dressing (`two_body = "full"`, $`a_x = 0.55`$).** In `g-xTB`, $`\boldsymbol{\epsilon}`$ and $`\Omega_{\mathrm{ref}}`$ are *not* bare Hartree–Fock quantities: they already contain short-range dynamic exchange–correlation screening from $`E^{\mathrm{EHT}}`$ and $`E^{(1)\text{--}(4)}`$ alongside range-separated Fock exchange $`E^{\mathrm{lr,MFX}} + E^{\mathrm{OFX}}`$ ($`\alpha = 0.15`$ at short range, $`\alpha + \beta = 1.0`$ at long range). Using pure `OM2` subtraction ($`a_x = 1`$) with the unattenuated full `MNOK` kernel $`V_{\mathrm{scr}}`$ double-counts short-range correlation and severely distorts potential surfaces (for example, turning planar formaldehyde into a spurious imaginary-frequency saddle).

During the initial development of `OBM1` (retained as the optional setting `two_body = "full"` for historical comparison and ablation), this double counting was attenuated at the one-body level via an effective exchange weight $`a_x = 0.55`$, subtracting $`\mathcal{G}_{(a,b)}[\mathbf{D}_{\mathrm{res}}]`$ from the one-body operator and adding $`\mathrm{Tr}(\mathbf{D}_{\mathrm{res}}\mathcal{G}_{(d,e)}[\mathbf{D}_{\mathrm{res}}])`$ to the scalar shift:

$$
a = -\frac{1 + a_x}{2},\quad b = \frac{a_x}{2}, \qquad d = \frac{a_x}{2},\quad e = \frac{1}{4} - \frac{a_x}{2},
$$

$$
\hat{H}_{\mathrm{OBM}} = E_{\mathrm{core}}^{\mathrm{NO}} + \sum_{p,q=1}^{n} F_{0,pq}\,{:}\hat{E}_{pq}{:}_{\mathcal{C}} + \frac{1}{2}\sum_{p,q,r,s=1}^{n} (pq \mid rs)\,{:}\hat{e}_{pqrs}{:}_{\mathcal{C}},
$$

$$
E_{\mathrm{core}}^{\mathrm{NO}} = \Omega_{\mathrm{ref}} - \mathbf{n}^\top\boldsymbol{\epsilon} + 2\sum_{c=1}^{N_c} \bigl(\mathbf{U}^\top\,\mathrm{diag}(\boldsymbol{\epsilon})\,\mathbf{U}\bigr)_{cc} + \mathrm{Tr}\!\left(\mathbf{D}_{\mathrm{res}}\,\mathcal{G}_{(d,e)}[\mathbf{D}_{\mathrm{res}}]\right),
$$

$$
\mathbf{F}_0 = \mathbf{U}^\top\,\mathrm{diag}(\boldsymbol{\epsilon})\,\mathbf{U} + \mathbf{Y}^\top \mathcal{G}_{(a,b)}[\mathbf{D}_{\mathrm{res}}]\,\mathbf{Y}.
$$

Algebraically splitting $`\mathcal{G}_{(a,b)}[\mathbf{D}_{\mathrm{res}}]`$ exposes its two distinct roles:

$$
-\frac{1 + a_x}{2}J^{\mathrm{scr}}[\mathbf{D}_{\mathrm{res}}] + \frac{a_x}{2}K^{\mathrm{scr}}[\mathbf{D}_{\mathrm{res}}] \equiv -\left(J^{\mathrm{scr}} - \frac{1}{2}K^{\mathrm{scr}}\right)[\mathbf{D}_{\mathrm{res}}] + \frac{1 - a_x}{2}\bigl(J^{\mathrm{scr}} - K^{\mathrm{scr}}\bigr)[\mathbf{D}_{\mathrm{res}}].
$$

Here the first term is exact Hartree–Fock vacuum normal ordering, and the second term $`\boldsymbol{\Sigma}_{\mathrm{corr}}[\mathbf{D}_{\mathrm{res}}] = \frac{1 - a_x}{2}(J^{\mathrm{scr}} - K^{\mathrm{scr}})[\mathbf{D}_{\mathrm{res}}]`$ is a one-body quasiparticle un-dressing counterterm. Because $`d + a + \tfrac{1}{2} \equiv 0`$ and $`e + b - \tfrac{1}{4} \equiv 0`$ for all $`a_x`$, contracting $`\hat{H}_{\mathrm{OBM}}`$ with the reference density recovers $`\Omega_{\mathrm{ref}}`$ identically. Nevertheless, theoretical and numerical analysis established two structural limitations of **any** one-body counterterm $`\boldsymbol{\Sigma}_{\mathrm{corr}}`$ paired with a full-range two-body `CI` kernel $`V_{\mathrm{scr}}`$:

- **Core–active boundary sensitivity in `FOCI / MRCI`**: Because $`\boldsymbol{\Sigma}_{\mathrm{corr}}[\mathbf{D}_{\mathrm{res}}] = +0.225(J^{\mathrm{scr}} - K^{\mathrm{scr}})[\mathbf{D}_{\mathrm{res}}]`$ acts only on the active orbitals inside $`\mathbf{D}_{\mathrm{res}}`$ and not on the solver core $`\mathcal{C}`$, it shifts the effective diagonal levels of active occupied orbitals above the top core orbitals, causing frequent core/active hole-order inversions when `1h` and `1h1p` excitations open in `MRCI`;
- **Impossibility of a purely one-body range-separated fix**: Replacing $`\mathbf{D}_{\mathrm{res}}`$ by global valence densities introduces spectator-fragment monopole and electric-field errors ($`O(R^{-1})`$ to $`O(R^{-2})`$ size-intensivity violations), while multiplying only the two-center part of a one-body counterterm by $`\mathrm{erfc}(\omega R_{AB})`$ leaves behind un-neutralized intra-atomic one-center $`+0.425\,J_{1c}`$ shifts ($`\sim +34\ \mathrm{eV}`$ on electron-rich oxygen vs $`\sim +16\ \mathrm{eV}`$ on carbon), causing spurious oxygen-to-carbon charge-transfer ground-state collapses when polar bonds such as $`\mathrm{C}=\mathrm{O}`$ stretch beyond $`2\ \text{Å}`$.

### 6.3 Default `OBM1` Formulation: Range-Separated Two-Body Kernel Matching (`two_body = "srobm"`)

The clean resolution comes directly from Eq. 42 of Froitzheim et al. (2025), viewed through the multi-configurational short-range DFT (`MC-srDFT`) Coulomb decomposition of Savin, Toulouse, and Fromager:

$$
\frac{1}{r_{12}} = \frac{\alpha + \beta\,\mathrm{erf}(\omega r_{12})}{r_{12}} + \frac{1 - \bigl[\alpha + \beta\,\mathrm{erf}(\omega r_{12})\bigr]}{r_{12}}.
$$

In `g-xTB`, the short-range complement $`w^{\mathrm{SR}}(r)/r = (1 - [\alpha + \beta\,\mathrm{erf}(\omega r)])/r`$ (vanishing as $`r \to \infty`$ since $`\alpha + \beta = 0.15 + 0.85 = 1`$) is *already* absorbed inside `g-xTB`'s parameterized tight-binding $`E^{\mathrm{EHT}} + E^{(1)\text{--}(4)}`$ expansion, whereas `g-xTB`'s explicit nonlocal Fock exchange $`E^{\mathrm{lr,MFX}} + E^{\mathrm{OFX}}`$ carries **precisely** the range-separation weight $`w(r) = \alpha + \beta\,\mathrm{erf}(\omega r)`$ ($`\alpha = 0.15,\ \beta = 0.85,\ \omega = 0.20\ a_0^{-1}`$). Double counting occurred only because full-kernel `CI` re-injected the short-range two-body interaction $`w^{\mathrm{SR}}(r_{\mathrm{eff}})\,V_{\mathrm{scr}}`$ on top of a short-range DFT reference, and then attempted to cancel a **two-body** short-range excess using a **one-body** potential $`\boldsymbol{\Sigma}_{\mathrm{corr}}`$.

In its default configuration (`two_body = "srobm"` under `[obm]` in `params/obm1.toml`), **`OBM1`** eliminates this mismatch at its physical source with **zero new empirical parameters**:

**1. Shared range-separated two-body kernel (`gx_sr_kernel`).** Reading `frscale` ($`\alpha`$), `lrscale` ($`\beta`$), and `omega` ($`\omega`$) dynamically from `[exchange]`, `OBM1` evaluates the range-separation weight $`w(r)`$ and radial derivative chain factor $`c(r) = w(r) - r\,w'(r)`$:

$$
w(r) = \alpha + \beta\,\mathrm{erf}(\omega r), \qquad c(r) = w(r) - \frac{2\beta}{\sqrt{\pi}}(\omega r)\exp\!\bigl[-(\omega r)^2\bigr].
$$

Applying $`w(r)`$ to the damped inter-atomic `MNOK` distance $`r_{\mathrm{eff},AB} = \sqrt{R_{AB}^2 + 4/(\gamma_A + \gamma_B)^2}`$ ($`A \neq B`$) and to the intra-atomic hardness radius $`r_{\mathrm{eff},AA} = \gamma_A^{-1}`$ yields the range-separated two-body interactions and exact nuclear gradient:

$$
\Gamma^{\mathrm{LR}}_{AB}(\mathbf{R}) = \frac{w(r_{\mathrm{eff},AB})}{r_{\mathrm{eff},AB}} = w(r_{\mathrm{eff},AB})\,\Gamma_{AB}(\mathbf{R}) \quad (A \neq B), \qquad \mathbf{U}^{(A),\mathrm{LR}} = w\bigl(\gamma_A^{-1}\bigr)\,\mathbf{U}^{(A)},
$$

$$
\nabla_{\mathbf{R}_A}\Gamma^{\mathrm{LR}}_{AB}(\mathbf{R}) = -\frac{\mathbf{R}_A - \mathbf{R}_B}{r_{\mathrm{eff},AB}^3}\,c(r_{\mathrm{eff},AB}).
$$

For first- and second-row elements (for example, carbon with $`\gamma_{\mathrm{C}} \approx 0.425\ a_0^{-1}`$, $`r_{\mathrm{eff},AA} \approx 2.35\ a_0`$), the one-center scale naturally evaluates to $`w(\gamma_{\mathrm{C}}^{-1}) \approx 0.573`$ (recovering `OM2`-scale one-center correlation attenuation without empirical tuning), while as $`R_{AB} \to \infty`$, $`w(r_{\mathrm{eff},AB}) \to \alpha + \beta = 1`$, preserving the exact $`-1/R_{AB}`$ asymptotic Coulomb attraction of separated electron–hole charge-transfer states.

**2. Exact elimination of the one-body counterterm ($`\boldsymbol{\Sigma}_{\mathrm{corr}} \equiv \mathbf{0}`$).** Because short-range two-body correlation is no longer double-counted in the `CI` interaction, default `OBM1` sets $`\boldsymbol{\Sigma}_{\mathrm{corr}} \equiv \mathbf{0}`$ (`(a, b) = (-1, 1/2)` and `(d, e) = (1/2, -1/4)` acting exclusively with $`W^{\mathrm{LR}}`$, corresponding algebraically to $`a_x \to 1`$ on the long-range kernel):

$$
E_{\mathrm{core}}^{\mathrm{NO,sr}} = \Omega_{\mathrm{ref}} - \mathbf{n}^\top\boldsymbol{\epsilon} + 2\sum_{c=1}^{N_c} \bigl(\mathbf{U}^\top\,\mathrm{diag}(\boldsymbol{\epsilon})\,\mathbf{U}\bigr)_{cc} + \frac{1}{2}\,\mathrm{Tr}\!\left(\mathbf{D}_{\mathrm{res}}\Bigl(J^{\mathrm{LR}} - \frac{1}{2}K^{\mathrm{LR}}\Bigr)[\mathbf{D}_{\mathrm{res}}]\right),
$$

$$
\mathbf{F}_0^{\mathrm{sr}} = \mathbf{U}^\top\,\mathrm{diag}(\boldsymbol{\epsilon})\,\mathbf{U} - \mathbf{Y}^\top\!\left(J^{\mathrm{LR}} - \frac{1}{2}K^{\mathrm{LR}}\right)[\mathbf{D}_{\mathrm{res}}]\,\mathbf{Y}.
$$

This simultaneously restores all four fundamental physical invariants:
- **Exact mean-field reference recovery**: Contracting $`\hat{H}_{\mathrm{OBM1}}^{\mathrm{LR}}`$ with the reference density reproduces $`\Omega_{\mathrm{ref}}`$ identically;
- **Exact `OM2`-like core-partition invariance**: Moving orbitals between the frozen core $`\mathcal{C}`$ and active or external spaces (`CASCI` vs `FOCI / MRCI`) leaves the underlying full-space many-body operator invariant, eliminating artificial core-hole inversions ($`0 / 198`$ core inversions across aromatic crossing benchmarks and consistent vertical excitation gaps between `CASCI` and `FOCI`);
- **Strict size intensivity and smooth polar-bond dissociation**: With $`\boldsymbol{\Sigma}_{\mathrm{corr}} \equiv \mathbf{0}`$, neutral distant spectators induce zero spurious $`1/R`$ or $`1/R^2`$ shift, and stretched polar bonds (such as $`\mathrm{H}_2\mathrm{CO}`$ out to $`20\ \text{Å}`$) remain monotonically well-behaved with zero charge-transfer collapse;
- **Correct biradical covalent and zwitterionic ordering**: At twisted $`90^\circ`$ ethylene, the covalent diradical $`S_0`$ and $`S_1`$ states lie cleanly below the zwitterionic $`Z`$ state, while long-range intermolecular charge-transfer states retain the exact $`-1/R`$ slope.

---

## 7. Active-Space Construction, Complete Degenerate Shells, and Spin-Pure Singlet Solvers

### 7.1 History-Free Algebraic Pair-Density Selection (`active_selector = "mokit"`)

In `g-xTB`, full-valence range-separated Fock exchange widens the HOMO–LUMO gap and places localized $`\sigma`$ or lone-pair levels in close energetic competition with delocalized $`\pi`$ levels. Under canonical energy ordering (`active_selector = "canonical"`), small nuclear displacements—even $`10^{-4}\ a_0`$ finite-difference steps or routine `BFGS` steps—can cause the third and fourth occupied (or virtual) levels to cross, abruptly swapping an orbital into or out of the active window ("window-hopping noise").

Setting `active_selector = "mokit"` under `[obm]` activates a **history-free, geometry-deterministic algebraic pair-density selector** inspired by `MOKIT`'s automated bonding–antibonding active-orbital pairing. At each geometry, using the unrotated `OAO` reference orbitals $`\mathbf{X}`$ ($`o`$ occupied indices $`i,j,k \in \{0,\dots,o-1\}`$ and $`v = n - o`$ virtual indices $`a,b,c \in \{o,\dots,n-1\}`$) and the **currently active two-body kernel** ($`W^{\mathrm{LR}}`$ in default `two_body = "srobm"`, or $`V_{\mathrm{scr}}`$ when `two_body = "full"` is selected), `OBM` forms regularized first-order pair amplitudes and spin-summed combinations (in atomic units):

$$
t_{ij}^{ab} = \frac{(ia \mid jb)}{\sqrt{(\epsilon_a + \epsilon_b - \epsilon_i - \epsilon_j)^2 + \Delta_{\mathrm{reg}}^2}}, \qquad s_{ij}^{ab} = 2t_{ij}^{ab} - t_{ij}^{ba} \qquad (\Delta_{\mathrm{reg}} = 0.15\ E_{\mathrm{h}}).
$$

> [!IMPORTANT]
> **Kernel Consistency Between Selection and `CI`**: Under the default range-separated kernel (`two_body = "srobm"`), $`(ia \mid jb)`$ inside $`t_{ij}^{ab}`$ **must** use the same long-range kernel $`W^{\mathrm{LR}}`$ as the `CI` Hamiltonian (`Q-W` pairing). Using unattenuated short-range integrals $`V_{\mathrm{scr}}`$ for selection (`P-W` mismatch) artificially favors compact $`\sigma`$ pairs over delocalized $`\pi/\pi^*`$ frontier pairs and degrades conical-intersection seam gaps. `OBM` therefore feeds the exact same kernel-weighted pair factor $`\mathbf{R}`$ to both selection and `CI`.

Contracting $`s_{ij}^{ab}`$ with $`t_{ij}^{ab}`$ and adding a smooth frontier-proximity tie-breaker $`w_p`$ centered at the Fermi chemical potential $`\mu`$ ($`\beta_w = 2.5\times 10^{-4}\ E_{\mathrm{h}}^3,\ \gamma_w = 0.08\ E_{\mathrm{h}}`$) defines positive-definite occupied and virtual pair-importance Gram matrices:

$$
G_{ik}^{\mathrm{occ}} = \sum_{j,a,b} s_{ij}^{ab}\,t_{kj}^{ab} + \delta_{ik}\,w_i, \qquad G_{ac}^{\mathrm{virt}} = \sum_{i,j,b} s_{ij}^{ab}\,t_{ij}^{cb} + \delta_{ac}\,w_a, \qquad w_p = n_p(2 - n_p) + \frac{\beta_w}{(\epsilon_p - \mu)^2 + \gamma_w^2}.
$$

Diagonalizing $`\mathbf{G}^{\mathrm{occ}} = \mathbf{U}_{\mathrm{occ}}\,\mathrm{diag}(\boldsymbol{\sigma}^{\mathrm{occ}})\,\mathbf{U}_{\mathrm{occ}}^\top`$ (sorted ascending so the largest pair scores sit adjacent to the HOMO–LUMO boundary) and $`\mathbf{G}^{\mathrm{virt}} = \mathbf{U}_{\mathrm{virt}}\,\mathrm{diag}(\boldsymbol{\sigma}^{\mathrm{virt}})\,\mathbf{U}_{\mathrm{virt}}^\top`$ (sorted descending so the largest virtual pair scores also sit adjacent to the boundary) produces the block-orthogonal orbital rotation

$$
\mathbf{U} = \begin{pmatrix} \mathbf{U}_{\mathrm{occ}} & \mathbf{0} \\ \mathbf{0} & \mathbf{U}_{\mathrm{virt}} \end{pmatrix} \in O(o) \times O(v), \qquad \mathbf{Y} = \mathbf{X}\mathbf{U}.
$$

Because $`\mathbf{G}^{\mathrm{occ}}`$ and $`\mathbf{G}^{\mathrm{virt}}`$ are invariant under any orthogonal rotation within degenerate `SCF` eigenspaces and depend solely on instantaneous coordinates $`(Z_A, \mathbf{R}_A)`$, `mokit` selection is strictly **history-free** (cold `.xyz` single-point reloads reproduce trajectory endpoints to exact IEEE-754 floating-point identity) and remains smooth across canonical $`\sigma/\pi`$ eigenvalue crossings where energy ordering jumps.

### 7.2 Adaptive Degenerate-Shell Completion (`CAS(2k_o, k_o + k_v)`)

In symmetric molecules such as $`D_{6h}`$ benzene ($`e_{1g}`$ HOMO doublet, $`e_{2u}`$ LUMO doublet), $`D_{3h}`$ 1,3,5-triazine ($`e'`$ and $`e''`$ doublets), or accidental near-ties (such as planar $`C_{2v}`$ formaldehyde near $`R_{\mathrm{CO}} = 1.3016\ \text{Å}`$), a rigid `3+3` active boundary cuts directly through a two-fold degenerate shell. Splitting a degenerate eigenspace makes the active subspace depend arbitrarily on the internal basis gauge of the degenerate eigenvectors, destroying rotational invariance and making nuclear derivatives undefined.

`OBM` resolves this automatically via **frontier-outward shell completion**: starting from the baseline frontier quota $`k = 3`$ on the sorted occupied frontier spectrum ($`v_0 \ge v_1 \ge v_2 \ge \dots`$) and virtual frontier spectrum, `OBM` increments $`k_o`$ and $`k_v`$ across all adjacent ties within tolerance $`\tau_{\mathrm{shell}}`$:

$$
\lvert v_k - v_{k-1} \rvert \le \tau_{\mathrm{shell}} \implies k \leftarrow k + 1, \qquad \tau_{\mathrm{shell}} = \begin{cases}
10^{-4}\ E_{\mathrm{h}}, & \text{canonical orbital energies }\boldsymbol{\epsilon}, \\
5\times 10^{-6}, & \text{dimensionless }\mathrm{mokit}\text{ pair scores }\boldsymbol{\sigma}.
\end{cases}
$$

For `CASCI`, this yields a symmetry-complete active space $`\mathrm{CAS}(2k_o, k_o + k_v)`$ with $`N_c = o - k_o`$ doubly occupied core orbitals (up to $`k_o + k_v \le 8`$ active orbitals; for example, both $`D_{6h}`$ benzene and `mokit`-selected $`D_{3h}`$ 1,3,5-triazine automatically expand to $`(k_o, k_v) = (4, 3)`$, i.e., $`\mathrm{CAS}(8, 7)`$). Under any orthogonal basis rotation within degenerate reference blocks, the active projector $`\mathbf{C}_{\mathrm{act}}\mathbf{C}_{\mathrm{act}}^\top`$ and resulting adiabatic energies, gradients, and couplings remain invariant to machine precision ($`\sim 10^{-15}`$). Because the compiled C11 `FOCI` (`MRCI`) engine uses a fixed six-orbital active GUGA table, `MRCI` explicitly requires $`(k_o, k_v) = (3, 3)`$ and raises a clear diagnostic exception if a degenerate boundary requires expansion.

### 7.3 Spin-Pure ($`\hat{S}^2 = 0`$) Dense Singlet `CASCI` vs Matrix-Free `FOCI / MRCI`

Collinear spin-flip methods (`SF-TDDFT`) frequently suffer severe triplet spin contamination ($`\langle\hat{S}^2\rangle > 0`$) near twisted biradical seams. `OBM` instead solves strictly inside the **exact spin-pure singlet ($`\hat{S}^2 = 0,\ M_S = 0`$)** Hilbert space.

**1. Default Dense Singlet `CASCI` (`ci_solver = "auto" | "dense"`, eliminating Davidson root-skipping).** In molecules possessing spatial symmetry (such as planar $`C_{2v}`$ formaldehyde or $`D_{2h}`$ ethylene), $`S_0`$ ($`1\,{}^1A_1`$) and the lowest dark $`n\to\pi^*`$ excited state $`S_1`$ ($`1\,{}^1A_2`$) belong to orthogonal irreducible representations. When an iterative `Davidson` solver is initialized from the lowest diagonal determinants, numerical roundoff can leave zero projection onto the $`A_2`$ sector, causing the iteration to converge to $`< 10^{-11}`$ residual on a *higher* $`A_1`$ or $`B_1`$ root and miss the true $`S_1`$ state by more than $`3\ \mathrm{eV}`$.

Because active-space singlet dimensions in $`\mathrm{CAS}(2k_o, n_{\mathrm{act}})`$ ($`n_{\mathrm{act}} = k_o + k_v \le 8`$) are small—given by the Weyl/Catalan difference formula

$$
N_{\mathrm{singlet}}(n_{\mathrm{act}}, k_o) = \binom{n_{\mathrm{act}}}{k_o}^2 - \binom{n_{\mathrm{act}}}{k_o - 1}\binom{n_{\mathrm{act}}}{k_o + 1} = \begin{cases}
175, & 3+3\ \bigl(400\text{ determinants with }M_S=0\bigr), \\
490, & 4+3\text{ or }3+4\ \bigl(1225\text{ determinants}\bigr), \\
1764, & 4+4\ \bigl(4900\text{ determinants}\bigr),
\end{cases}
$$

`OBM` **defaults to direct BLAS/LAPACK dense diagonalization** (`ci_solver = "auto"` or `"dense"`):
- On `3+3`, `OBM` calls the native C11 `175`-CSF `LAPACK` `DSYEV` eigensolver;
- On expanded shells (`4+3`, `3+4`, `4+4`), `OBM` partitions $`M_S = 0`$ bit-string determinants by spatial occupation pattern, constructs the exact orthonormal null space $`\mathbf{S}_0`$ of the spin-raising operator $`\hat{S}_+`$ within each spatial block ($`\hat{S}_+\mathbf{S}_0 = \mathbf{0},\ \mathbf{S}_0^\top\mathbf{S}_0 = \mathbf{I}`$), forms the projected singlet matrix $`\mathbf{M}_{\mathrm{singlet}} = \mathbf{S}_0^\top\mathbf{H}_{\mathrm{det}}\mathbf{S}_0`$, and extracts the lowest two exact eigenpairs via `LAPACK` `DSYEVR`.

Dense singlet diagonalization takes less than a few milliseconds, **mathematically guarantees global root completeness across all symmetry sectors**, and agrees with multi-sector-seeded optional `Davidson` (`ci_solver = "davidson"`, seeded with deterministic all-sector $`10^{-3}`$ perturbations) to $`< 10^{-13}\ E_{\mathrm{h}}`$ in energy and $`< 5\times 10^{-13}`$ across all state and transition 1- and 2-RDMs.

**2. Untruncated Spin-Pure First-Order `MRCI` (`FOCI / MRCIS`).** Minimal `CAS(6,6)` lacks dynamic out-of-window $`\sigma/\pi`$ polarization around zwitterionic or charge-transfer states. Relative to a `3+3` active space ($`N_c = o - 3`$, $`N_v = n - o - 3`$), `OBM/MRCI` retains all four orthogonal $`\hat{S}^2 = 0`$ singlet sectors with at most one core hole ($`n_{\mathrm{hole}} \le 1`$) and at most one external virtual particle ($`n_{\mathrm{part}} \le 1`$):

$$
\mathcal{H}_{\mathrm{FOCI}} = \mathcal{H}_{0\mathrm{h}0\mathrm{p}} \oplus \mathcal{H}_{1\mathrm{h}} \oplus \mathcal{H}_{1\mathrm{p}} \oplus \mathcal{H}_{1\mathrm{h}1\mathrm{p}}, \qquad N_{\mathrm{CSF}} = 175 + 210\,(N_c + N_v) + 364\,N_c N_v,
$$

where `1h1p` couples a core–virtual $`(i, a)`$ pair in both singlet ($`175`$) and triplet ($`189`$, $`175 + 189 = 364`$) active-spin channels. In matrix-free `Thick-Restart Davidson`, the four-external `1h1p <-> 1h1p` block contracts exchange $`(ia \mid jb)`$ directly through the three-index pair factors $`(\mathbf{B}_{\mathcal{C}\mathcal{E}}, \mathbf{R}_{\mathcal{C}\mathcal{E}})`$ and Coulomb $`(ij \mid ab)`$ by transforming core–virtual amplitude blocks into the $`n\times n`$ `OAO` frame via $`\mathbf{Y}_{\mathcal{C}}(\cdot)\mathbf{Y}_{\mathcal{E}}^\top`$, applying $`\widetilde{\Gamma}_{AB}`$ and $`\widetilde{\mathbf{U}}^{(A)}`$, and projecting back—reducing per-iteration complexity from $`O(N_c^2 N_v^2)`$ to $`O(n^2 + N_c N_v T_{\mathrm{pair}})`$ and achieving an empirical wall-time scaling of $`O(n^{2.94})`$ across million-CSF chromophores.

---

## 8. Closed-Form Analytic First and Second Nuclear Derivatives

### 8.1 Gradients, Branching-Plane Vectors ($`\mathbf{g}_{01}, \mathbf{h}_{01}`$), and Exact / ETF Nonadiabatic Couplings

Conical-intersection search and nonadiabatic dynamics require, in a single pass, the adiabatic energies $`(E_0, E_1)`$, nuclear gradients $`\nabla_{\mathbf{R}} E_I`$ ($`I \in \{0, 1\}`$), difference gradient $`\mathbf{g}_{01} = \nabla_{\mathbf{R}}(E_1 - E_0)`$, interstate `CI` coupling gradient $`\mathbf{h}_{01}`$, and total first-order nonadiabatic coupling vector $`\mathbf{d}_{01}`$:

$$
\mathbf{g}_{01} = \nabla_{\mathbf{R}}(E_1 - E_0), \qquad \mathbf{h}_{01} = \mathbf{c}_0^\top\bigl(\nabla_{\mathbf{R}}\mathbf{H}\bigr)\mathbf{c}_1, \qquad \mathbf{d}_{01} = \langle\Psi_0 \mid \nabla_{\mathbf{R}}\Psi_1\rangle = \frac{\mathbf{h}_{01}}{E_1 - E_0} + \mathbf{d}_{01}^{\mathrm{MO}}.
$$

By Rayleigh–Ritz stationarity ($`\mathbf{H}\mathbf{c}_I = E_I\mathbf{c}_I,\ \mathbf{c}_I^\top\mathbf{c}_J = \delta_{IJ}`$), first derivatives require **zero `CI`-vector response**.

**1. Normal-ordered state and transition densities.** For each pair $`(I, J) \in \{(0,0), (1,1), (0,1)\}`$, extract the normal-ordered 1-RDM $`\gamma^{(IJ)}_{pq} = \langle\Psi_I \mid {:}\hat{E}_{pq}{:}_{\mathcal{C}} \mid \Psi_J\rangle`$ and contracted three-index pair-factor adjoints $`(\overline{\mathbf{B}}^{(IJ)}, \overline{\mathbf{R}}^{(IJ)})`$ (for expanded shells, evaluated directly from spin-string excitation tensors $`\hat{E}_{pq}\hat{E}_{rs} - \delta_{qr}\hat{E}_{ps}`$). Because $`\langle\Psi_0 \mid \Psi_1\rangle = 0`$ annihilates the core vacuum shift $`2\delta_{pq}\mathbf{1}_{p\in\mathcal{C}}`$, $`\gamma^{(01)}_{pq} \equiv \langle\Psi_0 \mid \sum_\sigma a_{p\sigma}^\dagger a_{q\sigma} \mid \Psi_1\rangle`$ equals the exact full-electron one-particle transition density across all orbitals.

**2. Pullback through downfolding, range-separated kernel, and `mokit` rotation.** Pull $`(\boldsymbol{\gamma}^{(IJ)}, \overline{\mathbf{B}}^{(IJ)}, \overline{\mathbf{R}}^{(IJ)})`$ back through $`\mathbf{F}_0`$, $`E_{\mathrm{core}}^{\mathrm{NO}}`$, and $`\widetilde{\Gamma}_{AB}(\mathbf{R})`$ (using radial derivative $`\Gamma_{AB}^3\,c(r_{\mathrm{eff},AB})`$ in default `two_body = "srobm"` or $`\Gamma_{AB}^3`$ in optional `two_body = "full"`) to accumulate direct nuclear forces together with orbital and spectrum adjoints $`(\overline{\mathbf{X}}, \overline{\boldsymbol{\epsilon}}, \overline{\mathbf{n}})`$. When `active_selector = "mokit"` is active, off-diagonal rotation variations pull back through $`\mathbf{G}^{\mathrm{occ}}`$ and $`\mathbf{G}^{\mathrm{virt}}`$ via

$$
\bigl(\mathbf{U}_{\mathrm{blk}}^\top\,\mathrm{d}\mathbf{U}_{\mathrm{blk}}\bigr)_{pq} = \frac{\bigl(\mathbf{U}_{\mathrm{blk}}^\top\,\mathrm{d}\mathbf{G}_{\mathrm{blk}}\,\mathbf{U}_{\mathrm{blk}}\bigr)_{pq}}{\sigma_q - \sigma_p} \qquad \bigl(\lvert\sigma_q - \sigma_p\rvert \ge 10^{-10}\bigr),
$$

including the exact adjoints of the regularized energy denominator $`(\Delta\epsilon^2 + \Delta_{\mathrm{reg}}^2)^{-1/2}`$, thermal frontier weights $`w_p`$, and chemical-potential drift $`\mathrm{d}\mu`$. For $`\mathbf{d}_{01}`$, the total orbital-connection term combines $`\mathbf{U}^\top\mathbf{C}^\top\mathbf{S}\,\mathrm{d}\mathbf{C}\,\mathbf{U} + \mathbf{U}^\top\mathrm{d}\mathbf{U}`$ with half-overlap AO derivative integrals, **identically canceling** the internal active-orbital frame dependence contained in $`\mathbf{h}_{01} / (E_1 - E_0)`$ so that both $`\mathbf{d}_{01}^{\mathrm{exact}}`$ (exact laboratory-frame NAC) and $`\mathbf{d}_{01}^{\mathrm{ETF}}`$ (electron-translation-factor corrected, translationally invariant NAC) are strictly gauge-invariant physical observables.

**3. Daleckii–Krein spectral pullback through two-stage orthogonalization.** Propagate $`\overline{\mathbf{X}}`$ backward through $`\mathbf{M}^{1/2} = \mathbf{V}\,\mathrm{diag}(\mathbf{w})\,\mathbf{V}^\top`$ and each intra-atomic $`\mathbf{S}_{AA}^{1/2}`$ via the exact matrix-square-root divided-difference operator

$$
\Bigl(\mathbf{V}^\top\,\mathrm{d}\bigl(\mathbf{M}^{1/2}\bigr)\,\mathbf{V}\Bigr)_{ij} = \frac{\bigl(\mathbf{V}^\top\,\mathrm{d}\mathbf{M}\,\mathbf{V}\bigr)_{ij}}{w_i + w_j},
$$

assembling non-orthogonal overlap and MO-coefficient multipliers $`(\overline{\mathbf{S}}, \overline{\mathbf{C}})`$ (plus explicit intra-degenerate-block spectral multipliers whenever `SCF` eigenvalues carry degeneracies).

**4. Single 4-RHS `CP-g-xTB` `Z-vector` panel and `EEQBC` breathing closure.** Stack the three energy/coupling adjoint columns $`(E_0, E_1, \mathbf{h}_{01})`$ and the MO-connection column $`\mathbf{d}_{01}^{\mathrm{MO}}`$ into a four-column right-hand-side panel, solve the shared finite-temperature coupled orbital–charge–occupation `CP-g-xTB` linear system once via `Block-CG` (with `GMRES` fallback), solve the transposed `EEQBC` linear system for the implicit `q-vSZP` basis-breathing charge forces, and contract all `EHT`, `ACP`, $`E^{(1)\text{--}(4)}`$, `AES`, `MFX/OFX`, `revD4`, and repulsion nuclear integral derivatives in a single pass. Across benchmark chromophores, full analytic gradients and couplings add only $`45\%\text{--}75\%`$ overhead over an energy-only calculation.

### 8.2 Pure Analytic Two-State Nuclear Hessians (`obm.hessian`)

For canonical `3+3` calculations (`active_selector = "canonical"`, under both the default range-separated kernel `two_body = "srobm"` and the optional full kernel `two_body = "full"`), `obm.hessian` evaluates **pure analytic nuclear Hessian matrices** $`\nabla_{\mathbf{R}}^2 E_I \in \mathbb{R}^{3N_{\mathrm{at}}\times 3N_{\mathrm{at}}}`$ for isolated roots $`I \in \{0, 1\}`$ of both `CASCI` and `MRCI` with **zero finite differences**:

$$
\frac{\partial^2 E_I}{\partial R_a\,\partial R_b} = \mathbf{c}_I^\top\!\left(\frac{\partial^2 \mathbf{H}}{\partial R_a\,\partial R_b}\right)\mathbf{c}_I + \left(\frac{\partial \mathbf{c}_I}{\partial R_a}\right)^\top\!\mathbf{r}_I^{(b)} + \left(\frac{\partial \mathbf{c}_I}{\partial R_b}\right)^\top\!\mathbf{r}_I^{(a)}, \qquad \mathbf{r}_I^{(a)} = \left(\frac{\partial \mathbf{H}}{\partial R_a} - \frac{\partial E_I}{\partial R_a}\mathbf{I}\right)\mathbf{c}_I.
$$

**1. Elimination of $`\partial^2\mathbf{c}_I / (\partial R_a\partial R_b)`$ and $`3N_{\mathrm{at}}`$ `CP-CI` equations.** By Wigner's $`(2n + 1)`$ rule on the normalized Rayleigh–Ritz functional ($`\mathbf{c}_I^\top\mathbf{c}_I = 1`$), all second-order `CI`-vector derivatives vanish identically. Only $`3N_{\mathrm{at}}`$ first-order projected coupled-perturbed `CI` (`CP-CI`) systems

$$
\bigl(\mathbf{H} - E_I\mathbf{I}\bigr)\,\mathbf{Q}_{\perp,I}\frac{\partial\mathbf{c}_I}{\partial R_a} = -\mathbf{Q}_{\perp,I}\,\mathbf{r}_I^{(a)}
$$

are solved (via spectral inversion over the remaining $`174`$ singlet eigenstates in `CASCI`, or projected C11 `obm_mr_cp` Krylov iterations in the orthogonal complement of the lowest two roots with explicit cross-root restoration in `MRCI`).

**2. Exact nilpotent hyper-dual `Jet` second variations.** First-order `CP-g-xTB` and `EEQBC` tangents $`\{(\mathrm{d}_a\mathbf{S}, \mathrm{d}_a\mathbf{C}, \mathrm{d}_a\boldsymbol{\epsilon}, \mathrm{d}_a\mathbf{n})\}_{a=1}^{3N_{\mathrm{at}}}`$ are computed once, after which fixed-density `g-xTB` mixed second derivatives (`gx_mixed`) and second-order `SCF` responses are propagated forward through the two-stage Löwdin square roots ($`\mathbf{D}, \mathbf{M}^{1/2}`$), two-body kernel $`\widetilde{\Gamma}_{AB}`$ (with exact range-separated radial curvature $`[3\,c(r_{\mathrm{eff}}) - 2(\omega r_{\mathrm{eff}})^2(w(r_{\mathrm{eff}}) - c(r_{\mathrm{eff}}))]\,r_{\mathrm{eff}}^{-5}`$ in default `two_body = "srobm"` and $`3\,r_{\mathrm{eff}}^{-5}`$ in `two_body = "full"`), normal-ordering shift, and three-index pair factors $`(\mathbf{B}, \mathbf{R})`$ using exact four-component nilpotent hyper-dual algebra $`\mathrm{Jet}(v, a, b, h)`$ representing $`v + a\,\varepsilon_1 + b\,\varepsilon_2 + h\,\varepsilon_1\varepsilon_2`$ ($`\varepsilon_1^2 = \varepsilon_2^2 = 0`$) and contracted against the state 1-RDM and symmetrized 2-RDM (`obm_mr_density`).

---

## 9. Summary of Modes, Scope Boundaries, and Future Roadmap

### 9.1 Configuration Summary (`[obm]` in `TOML` / `param` Dictionary)

| Parameter Key | Allowed Values (Default First) | Physical & Algorithmic Role |
|---|---|---|
| `two_body` | `"srobm"`, `"full"` | `"srobm"` (default) activates `OBM1`'s shared range-separated two-body kernel $`W^{\mathrm{LR}}(r_{\mathrm{eff}}) = [\alpha + \beta\,\mathrm{erf}(\omega r_{\mathrm{eff}})]V_{\mathrm{scr}}`$ reading `[exchange]` dynamically with $`\boldsymbol{\Sigma}_{\mathrm{corr}} \equiv \mathbf{0}`$; `"full"` selects the historical unattenuated `MNOK` + 1-center kernel $`V_{\mathrm{scr}}`$ with $`a_x = 0.55`$ one-body subtraction |
| `active_selector` | `"canonical"`, `"mokit"` | `"canonical"` selects frontier energy-ordered orbitals; `"mokit"` constructs history-free regularized bonding–antibonding pair-density subspaces using the active `two_body` kernel |
| `ci_solver` | `"auto"`, `"dense"`, `"davidson"` | `"auto"` (and `"dense"` for `CASCI`) diagonalizes the exact spin-pure singlet `CASCI` matrix densely via `LAPACK` `DSYEV` / `DSYEVR` (eliminating cross-symmetry root-skipping) while running matrix-free `Davidson` for `MRCI`; `"davidson"` forces iterative singlet `Davidson` |
| `ax` | `0.55` (float) | Effective exchange weight in the historical `two_body = "full"` one-body subtraction (unused under default `two_body = "srobm"`, where $`\boldsymbol{\Sigma}_{\mathrm{corr}} \equiv \mathbf{0}`$) |
| `etemp`, `etemp_retry` | `4000.0`, `8000.0` ($`\mathrm{K}`$) | Variational `FOMO-g-xTB` electronic temperature and automatic narrow-gap homotopy retry temperature |

### 9.2 Current Scope Boundaries and `DMRG` Roadmap

While `OBM1`'s default range-separated two-body kernel (`two_body = "srobm"`), `mokit` pair-density selection, dense singlet `CASCI`, and degenerate-shell completion resolve reference double-counting mismatch, core-hole inversions, polar-bond dissociation collapse, iterative root-skipping, and high-symmetry `CASCI` boundary degeneracies, three clear structural boundaries define the next stage of development:

1. **Finite active-space capacity in large $`\pi`$ conjugated systems**: Extended polycyclic aromatic hydrocarbons and multi-rotor luminogens often possess $`10\text{--}16`$ delocalized $`\pi/\pi^*`$ orbitals. Even with `mokit` pair-density ranking, truncating to a `3+3` (or shell-completed $`\le 8`$ orbital) active space can encounter active-membership transitions across distant reaction coordinates, while `FOCI` ($`n_{\mathrm{hole}} \le 1`$) omits external double-hole (`2h`) excitations out of orbitals outside the active window;
2. **Derivative and solver extensions**: `MRCI` (`FOCI`) currently operates on fixed `3+3` windows, and analytic nuclear Hessians (`obm.hessian`) currently target canonical `3+3` evaluations under both `two_body = "srobm"` and `two_body = "full"` (`active_selector = "mokit"` and expanded-shell second derivatives raise explicit `NotImplementedError` guards and can be evaluated via five-point finite differences of analytic gradients in the interim);
3. **Large-active-space `DMRG` coupling (`TODO`)**: Because `OBM1`'s default range-separated three-index factorized Hamiltonian $`(pq \mid rs)^{\mathrm{LR}} = \sum_{u=1}^{T_{\mathrm{pair}}} B_{pq,u} R^{\mathrm{LR}}_{rs,u}`$ is strictly core-partition invariant ($`\boldsymbol{\Sigma}_{\mathrm{corr}} \equiv \mathbf{0}`$) and free of $`O(n^4)`$ integral storage, it provides an ideal normal-ordered Hamiltonian for **coupling large paired active spaces (`CAS(12,12)` to `CAS(24,24)`) directly to spin-adapted and state-averaged `DMRG` solvers** with tangent-space linear response, overcoming the `3+3` window ceiling and million-CSF `1h1p` memory-bandwidth bottleneck simultaneously.
