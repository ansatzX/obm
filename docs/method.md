# The `OBM` Framework and `OBM1` Model Formulation

This document presents the motivation, historical context, conceptual progression from `g-xTB` to `OBM1`, and complete mathematical formulation of the `OBM` (`Orthogonal Breathing Model`, implemented in `libobm` / `obm`) semiempirical multireference framework and its first concrete model, `OBM1`.

---

## 1. Background and Conceptual Progression

### 1.1 From `g-xTB` Excited-State Screening to the Single-Reference Bottleneck at Conical Intersections

Recently, `g-xTB` was extended to excited-state calculations and high-throughput screening of organic light-emitting molecules (`ChemRxiv`, [`doi:10.26434/chemrxiv.15013339/v1`](https://doi.org/10.26434/chemrxiv.15013339/v1)). The initial motivation was straightforward: given its computational speed and access to excited-state observables, `g-xTB` could be handed directly to automated workflows to pre-screen minimum-energy conical intersection (`MECI`) geometries and supply initial guesses for higher-level `DFT` or multireference refinements.

Practical exploration revealed two contrasting facts:

1. Across diverse conjugated organic chromophores, `g-xTB` reproduces vertical excitation trends reasonably well, indicating that Grimme's periodic-table tight-binding parameterization and dynamically charge-breathing contracted valence basis (`q-vSZP`) already provide a physically sound one-electron potential and atomic interaction scale for excited-state electronic structure;
2. Near $S_0 / S_1$ conical intersection seams (`MECI`), however, closed-shell single-reference approximations fail severely: strong static correlation between the ground and first excited singlet states induces reference instability and wrong seam dimensionality, preventing a physically valid description of the two-dimensional branching plane and intersection geometry.

### 1.2 The Legacy of Prof. Walter Thiel and `OM2/MRCI`, and the Subsequent Gap in Semiempirical Multireference Methods

In the history of computational photochemistry and electronic-structure theory, **Prof. Walter Thiel** (1949–2019) established a monumental theoretical and software edifice for semiempirical quantum chemistry and nonadiabatic dynamics. From his foundational contributions to the `MNDO` formalism and its $d$-orbital extension `MNDO/d`, Prof. Thiel identified a root deficiency of traditional zero-differential-overlap (`ZDO`) approximations: neglecting the orthogonalization of the overlap matrix $\mathbf{S}$ systematically corrupts Pauli repulsion, torsional barriers, and excited-state ordering. To resolve this from first principles within a semiempirical setting, he systematically developed the orthogonalization-corrected `OM1`, `OM2`, and `OM3` Hamiltonians. Crucially, he united the `OM2` effective Hamiltonian with spin-adapted graphical unitary group multireference configuration interaction (`GUGA-MRCI`), analytic energy gradients, nonadiabatic coupling vectors, and trajectory surface-hopping dynamics inside the `MNDO` program suite, creating **`OM2/MRCI`**. For more than two decades, `OM2/MRCI` stood as virtually the only practical method capable of describing multi-state excited potential energy surfaces, biradical bond rearrangements, true two-dimensional conical intersection (`MECI`) topologies, and long-timescale nonadiabatic dynamics self-consistently in full nuclear dimensionality at semiempirical cost.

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

## 2. Architectural Pipeline from `g-xTB` to `OBM1`

`OBM` partitions an excited-state multireference energy and derivative evaluation into two tightly coupled layers: the lower layer (`libgxtb`) generates the periodic-table charge-breathing one-electron reference frame and solves coupled orbital–charge linear response, while the upper layer (`libobm`) solves the spin-pure many-body eigenvalue problem in the orthogonal molecular-orbital basis and pulls back reduced-density adjoints.

```mermaid
flowchart TD
    A["Nuclear coordinates R and atomic numbers Z"] --> B["EEQ-BC geometric charges q(R)<br/>Charge-breathing contracted valence basis and overlap S"]
    B --> C["Finite-temperature FOMO-g-xTB reference field (T_el = 4000 K)<br/>Orthonormal MOs C, spectrum eps, fractional occ n, free energy Omega_ref"]
    C --> D["Two-stage symmetric Lowdin orthogonalization<br/>Intra-atomic D = diag(S_AA^(1/2)) and inter-atomic metric M = D^(-1) S D^(-1)<br/>Orthogonal-AO MO coefficients X = M^(1/2) D C"]
    D --> E["Zero-double-counting normal-ordered Hamiltonian H_OBM1<br/>Residual-density subtraction + hardness-scaled U^(A) + two-center MNOK Gamma_AB"]
    E --> F["Spin-pure (S^2 = 0) multireference diagonalization<br/>OBM1/CASCI (0h0p) or OBM1/MRCI (0h0p + 1h + 1p + 1h1p)"]
    F --> G["Upper-layer analytic density adjoints and spectral pullback<br/>Assemble S_bar, C_bar, eps_bar, n_bar and direct two-center nuclear forces"]
    G --> H["Lower-layer CP-g-xTB Z-vector and EEQ-BC response closure<br/>Output E_0, E_1, grad E_0, grad E_1, g_01, h_01, d_01"]
```

---

## 3. Lower Reference Field: Breathing Contracted Basis and Finite-Temperature `FOMO-g-xTB`

### 3.1 Charge-Breathing Contracted Valence Basis

Consider a molecule of $N_{\text{at}}$ atoms at nuclear coordinates $\mathbf{R} = \{\mathbf{R}_A\}$. `g-xTB` first determines geometry-dependent atomic partial charges $\mathbf{q}(\mathbf{R})$ via boundary-constrained electronegativity equilibration (`EEQ-BC`), and dynamically scales the radial exponents and contraction shapes of each atom's valence Gaussian shells accordingly. This yields a non-orthogonal breathing valence basis $\{\chi_\mu(\mathbf{R}, \mathbf{q}(\mathbf{R}))\}_{\mu=1}^n$ of dimension $n$, with atomic-orbital overlap matrix

$$
S_{\mu\nu}(\mathbf{R}) = \langle \chi_\mu \mid \chi_\nu \rangle.
$$

Because the basis functions depend explicitly on $\mathbf{q}(\mathbf{R})$, every nuclear derivative must combine fixed-charge geometric partial derivatives with the breathing response propagated through $\partial\mathbf{q}/\partial\mathbf{R}$ by the chain rule.

### 3.2 Finite-Electronic-Temperature Fractional-Occupation Reference (`FOMO`)

Near conical intersection seams and biradical torsional barriers, frontier orbitals (`HOMO` and `LUMO`) approach degeneracy, causing zero-temperature integer-occupation self-consistent field (`SCF`) iterations to suffer discrete occupation flips or convergence failure. `OBM1` therefore employs a finite-temperature fractional-occupation reference field (`FOMO-g-xTB`) at fixed electronic temperature $T_{\text{el}} = 4000\ \text{K}$ with $\beta_{\text{el}} = 1 / (k_B T_{\text{el}})$ (for rare narrow-gap geometries that fail to converge directly from `EEQ`, an $8000\ \text{K}$ density warm-starts a second solve returning to the same $4000\ \text{K}$ functional stationary point).

Let $\mathbf{F}$ denote the converged effective one-electron Fock matrix. The molecular-orbital coefficient matrix $\mathbf{C} \in \mathbb{R}^{n\times n}$ and eigenvalue spectrum $\boldsymbol{\epsilon} = (\epsilon_1,\dots,\epsilon_n)$ satisfy

$$
\mathbf{F}\mathbf{C} = \mathbf{S}\mathbf{C}\operatorname{diag}(\boldsymbol{\epsilon}), \qquad \mathbf{C}^\top\mathbf{S}\mathbf{C} = \mathbf{I}_n.
$$

For a closed-shell total valence electron count $N_{\text{el}} = 2o$, fractional orbital occupations $n_r \in (0, 2)$ are determined by the Fermi–Dirac distribution under electron-number conservation:

$$
n_r = \frac{2}{1 + \exp\bigl[\beta_{\text{el}}(\epsilon_r - \mu)\bigr]}, \qquad \sum_{r=1}^{n} n_r = N_{\text{el}} = 2o.
$$

The electronic entropy $S_{\text{el}}(\mathbf{n})$ and self-consistent reference free energy $\Omega_{\text{ref}}$ are

$$
S_{\text{el}}(\mathbf{n}) = -2k_B \sum_{r=1}^{n}\left[\frac{n_r}{2}\ln\frac{n_r}{2} + \left(1 - \frac{n_r}{2}\right)\ln\left(1 - \frac{n_r}{2}\right)\right], \qquad \Omega_{\text{ref}} = E_{\text{g-xTB}}[\mathbf{P}_0] - T_{\text{el}} S_{\text{el}}(\mathbf{n}),
$$

where $\mathbf{P}_0 = \mathbf{C}\operatorname{diag}(\mathbf{n})\mathbf{C}^\top$ is the reference single-particle density matrix. Because $\Omega_{\text{ref}}$ is variationally stationary at self-consistency with respect to both orbital rotations and number-conserving fractional-occupation variations ($\partial\Omega_{\text{ref}}/\partial n_r = \mu$ for $\sum_r \mathrm{d}n_r = 0$), the reference free energy varies smoothly across orbital near-degeneracies.

---

## 4. Two-Stage Symmetric Löwdin Orthogonalization (`Orthogonal Breathing` Frame)

Whereas `ZDO / MNDO` models omit inter-atomic overlap orthogonalization ($\mathbf{S} \neq \mathbf{I}$) and `OM2` introduces perturbative/parametric orthogonalization corrections, `OBM1` performs an **exact two-stage symmetric orthogonalization** of the full breathing overlap matrix $\mathbf{S}$ to map molecular orbitals onto an orthogonal atomic-orbital (`OAO`) frame.

A single-shot global $\mathbf{S}^{-1/2}$ transformation is deliberately avoided because mixing intra-atomic shells of different angular momenta or radial character together with inter-atomic orthogonalization in one step would distort the local rotational covariance of the one-center four-index Coulomb–exchange tensor $\mathbf{U}^{(A)}$. Instead, `OBM1` proceeds in two stages:

1. **Stage 1 (Intra-atomic block symmetric orthogonalization)**: For each atom $A$, take the symmetric principal square root of its diagonal overlap block $\mathbf{S}_{AA}$ to form the block-diagonal matrix

   $$
   \mathbf{D} = \operatorname{diag}_{A=1,\dots,N_{\text{at}}}\bigl(\mathbf{S}_{AA}^{1/2}\bigr), \qquad \mathbf{D}^{-1} = \operatorname{diag}_{A=1,\dots,N_{\text{at}}}\bigl(\mathbf{S}_{AA}^{-1/2}\bigr).
   $$

2. **Stage 2 (Unit-diagonal inter-atomic metric orthogonalization)**: Form the reduced inter-atomic overlap metric $\mathbf{M}$ whose on-atom diagonal blocks are exact identity matrices, and take its global symmetric principal square root via eigendecomposition $\mathbf{M} = \mathbf{V}\operatorname{diag}(\mathbf{w}^2)\mathbf{V}^\top$ ($w_i > 0$):

   $$
   \mathbf{M} = \mathbf{D}^{-1}\mathbf{S}\mathbf{D}^{-1} \quad (\mathbf{M}_{AA} = \mathbf{I}_{z_A}), \qquad \mathbf{M}^{1/2} = \mathbf{V}\operatorname{diag}(\mathbf{w})\mathbf{V}^\top.
   $$

3. **Molecular orbitals in the orthogonal atomic frame**: Define the mapped molecular-orbital coefficient matrix $\mathbf{X} \in \mathbb{R}^{n\times n}$ by

   $$
   \mathbf{X} = \mathbf{M}^{1/2}\mathbf{D}\mathbf{C}.
   $$

   Orthonormality holds identically:

   $$
   \mathbf{X}^\top\mathbf{X} = \mathbf{C}^\top\mathbf{D}\mathbf{M}^{1/2}\mathbf{M}^{1/2}\mathbf{D}\mathbf{C} = \mathbf{C}^\top\mathbf{D}\bigl(\mathbf{D}^{-1}\mathbf{S}\mathbf{D}^{-1}\bigr)\mathbf{D}\mathbf{C} = \mathbf{C}^\top\mathbf{S}\mathbf{C} = \mathbf{I}_n.
   $$

Each column of $\mathbf{X}$ represents a molecular orbital expanded in locally orthogonalized atomic orbitals: inter-atomic Pauli overlap compression is encoded through $\mathbf{M}^{1/2}$, while intra-atomic shell multiplet semantics remain well-defined.

---

## 5. Parameter-Free Screened Two-Body Kernel and Zero-Double-Counting Normal-Ordered Hamiltonian

### 5.1 Screened Coulomb–Exchange Kernel in the Orthogonal Atomic Basis

In the `OAO` frame, `OBM1` combines a full one-center four-index atomic tensor with a damped two-center monopole interaction, drawing all physical scales directly from the underlying atomic parameters with zero newly fitted empirical constants:

1. **Hardness-scaled one-center four-index tensor**: On each atom $A$, the analytical unscreened spherical four-index integral tensor over the atom's valence shells is scaled uniformly by the ratio $s_{\text{1c}}^{(Z_A)} = \eta_{\text{g-xTB}}^{(A)} / U_{ss,\text{raw}}^{(A)}$ between the `g-xTB` atomic chemical hardness $\eta_{\text{g-xTB}}^{(A)}$ and the raw $ss$ Coulomb integral $U_{ss,\text{raw}}^{(A)}$, yielding $U^{(A)}_{\alpha\beta,\gamma\delta}$ ($\alpha,\beta,\gamma,\delta \in A$).
2. **Two-center `MNOK` damped monopole kernel**: Inter-atomic electron–electron repulsion ($A \neq B$) is governed by the Mataga–Nishimoto–Ohno–Klopman kernel

   $$
   \Gamma_{AB}(\mathbf{R}) = \begin{cases}
   \left[R_{AB}^2 + \dfrac{4}{(\gamma_A + \gamma_B)^2}\right]^{-1/2}, & A \neq B, \\
   0, & A = B,
   \end{cases} \qquad R_{AB} = \lVert \mathbf{R}_A - \mathbf{R}_B \rVert_2.
   $$

For any symmetric `OAO` matrix $\mathbf{Q} \in \mathbb{R}^{n\times n}$, the screened Coulomb matrix $J^{\text{scr}}[\mathbf{Q}]$, screened exchange matrix $K^{\text{scr}}[\mathbf{Q}]$, and linear superoperator $\mathcal{G}_{(u,v)}[\mathbf{Q}] = u\,J^{\text{scr}}[\mathbf{Q}] + v\,K^{\text{scr}}[\mathbf{Q}]$ are defined (for intra-atomic $\alpha,\beta\in A$ and inter-atomic $\alpha\in A,\ \gamma\in B$) by

$$
J^{\text{scr}}_{\alpha\beta}[\mathbf{Q}] = \sum_{\gamma,\delta\in A} U^{(A)}_{\alpha\beta,\gamma\delta}\,Q_{\gamma\delta} + \delta_{\alpha\beta}\sum_{B=1}^{N_{\text{at}}} \Gamma_{AB}\operatorname{Tr}_B(\mathbf{Q}), \qquad K^{\text{scr}}_{\alpha\gamma}[\mathbf{Q}] = \begin{cases}
\displaystyle\sum_{\beta,\delta\in A} U^{(A)}_{\alpha\beta,\gamma\delta}\,Q_{\beta\delta}, & A = B, \\
\Gamma_{AB}\,Q_{\alpha\gamma}, & A \neq B.
\end{cases}
$$

### 5.2 Three-Index Pair-Density Factorization (Eliminating $O(n^4)$ Integral Tables)

Let $z_A$ denote the number of valence orbitals on atom $A$, and define the total intra-atomic orbital-pair dimension $T_{\text{pair}} = \sum_{A=1}^{N_{\text{at}}} z_A^2$ (typically much smaller than $n^2$). Indexing intra-atomic pairs by $u \equiv (A, \alpha\beta)$, define the raw pair-density factor $\mathbf{P} \in \mathbb{R}^{n^2 \times T_{\text{pair}}}$ and kernel-dressed pair factor $\mathbf{R} \in \mathbb{R}^{n^2 \times T_{\text{pair}}}$:

$$
P_{pq,(A,\alpha\beta)} = X_{\alpha p} X_{\beta q}, \qquad R_{pq,(A,\alpha\beta)} = \sum_{\gamma,\delta\in A} U^{(A)}_{\alpha\beta,\gamma\delta}\,P_{pq,(A,\gamma\delta)} + \delta_{\alpha\beta}\sum_{B=1}^{N_{\text{at}}} \Gamma_{AB}\sum_{\gamma\in B} X_{\gamma p} X_{\gamma q}.
$$

Every molecular-orbital two-electron integral across the entire orbital space is then given exactly by a length-$T_{\text{pair}}$ inner product:

$$
(pq \mid rs)_{\text{scr}} = \sum_{u=1}^{T_{\text{pair}}} P_{pq,u}\,R_{rs,u}.
$$

Consequently, full-space `OBM1/MRCI` never constructs or stores an $O(n^4)$ four-index MO integral table.

### 5.3 Closed-Shell Core Normal Ordering and Zero-Double-Counting Downfolded Hamiltonian

Partition the $n$ molecular orbitals into an orthogonal direct sum of a closed-shell doubly occupied core space $\mathcal{C}$, an active window $\mathcal{A}$ (by default 3 occupied and 3 virtual orbitals, $\dim\mathcal{A} = 6$), and an external virtual space $\mathcal{E}$:

$$
\mathcal{H}_{\text{MO}} = \mathcal{C} \oplus \mathcal{A} \oplus \mathcal{E}, \qquad \dim\mathcal{C} = N_c = o - 3,\quad \dim\mathcal{A} = 6,\quad \dim\mathcal{E} = N_v = n - N_c - 6.
$$

Taking the doubly occupied core determinant $\lvert\Phi_{\mathcal{C}}\rangle = \prod_{i\in\mathcal{C}} c_{i\alpha}^\dagger c_{i\beta}^\dagger \lvert 0\rangle$ as the particle–hole vacuum, define the non-core residual occupation vector $\mathbf{p}$ and `OAO` residual density matrix $\mathbf{D}_{\text{res}}$:

$$
p_r = n_r - 2\cdot\mathbf{1}_{r\in\mathcal{C}} \quad (r = 1,\dots,n), \qquad \mathbf{D}_{\text{res}} = \mathbf{X}\operatorname{diag}(\mathbf{p})\mathbf{X}^\top.
$$

Because $\Omega_{\text{ref}}$ and $\boldsymbol{\epsilon}$ already contain the mean-field Coulomb–exchange interaction of the reference density $\mathbf{P}_0$, adding explicit two-body interactions requires subtracting the mean-field contribution of $\mathbf{D}_{\text{res}}$ from the one-body operator and core scalar energy to prevent double counting. With hybrid exchange weight $a_x = 0.55$ in `OBM1`, define the subtraction coefficients

$$
a = -\frac{1 + a_x}{2},\quad b = \frac{a_x}{2}, \qquad d = \frac{a_x}{2},\quad e = \frac{1}{4} - \frac{a_x}{2}.
$$

Normal-ordered with respect to $\lvert\Phi_{\mathcal{C}}\rangle$, the full-space `OBM1` second-quantized Hamiltonian reads

$$
\hat{H}_{\text{OBM1}} = E_{\text{core}}^{\text{NO}} + \sum_{p,q=1}^{n} F_{0,pq}\,{:}\hat{E}_{pq}{:}_{\mathcal{C}} + \frac{1}{2}\sum_{p,q,r,s=1}^{n} (pq \mid rs)_{\text{scr}}\,{:}\hat{e}_{pqrs}{:}_{\mathcal{C}},
$$

where ${:}\hat{E}_{pq}{:}_{\mathcal{C}} = \sum_{\sigma\in\{\alpha,\beta\}} {:}c_{p\sigma}^\dagger c_{q\sigma}{:}_{\mathcal{C}}$ and ${:}\hat{e}_{pqrs}{:}_{\mathcal{C}} = \sum_{\sigma,\tau} {:}c_{p\sigma}^\dagger c_{r\tau}^\dagger c_{s\tau} c_{q\sigma}{:}_{\mathcal{C}}$ are the spin-summed normal-ordered one- and two-body operators, and the core scalar $E_{\text{core}}^{\text{NO}}$ and effective one-body matrix $\mathbf{F}_0 \in \mathbb{R}^{n\times n}$ are

$$
E_{\text{core}}^{\text{NO}} = \Omega_{\text{ref}} - \sum_{r=1}^{n} p_r\epsilon_r + \operatorname{Tr}\Bigl(\mathbf{D}_{\text{res}}\,\mathcal{G}_{(d,e)}[\mathbf{D}_{\text{res}}]\Bigr), \qquad \mathbf{F}_0 = \operatorname{diag}(\boldsymbol{\epsilon}) + \mathbf{X}^\top \mathcal{G}_{(a,b)}[\mathbf{D}_{\text{res}}]\,\mathbf{X}.
$$

This construction satisfies two exact algebraic consistency properties:

1. **Zero-double-counting reference recovery**: When the normal-ordered one-body density equals the reference residual occupation $\langle {:}\hat{E}_{pq}{:}_{\mathcal{C}} \rangle = p_p\delta_{pq}$ and the normal-ordered two-body expectation factorizes in closed-shell mean-field form as $\frac{1}{2}\operatorname{Tr}\bigl(\mathbf{D}_{\text{res}}\mathcal{G}_{(1, -1/2)}[\mathbf{D}_{\text{res}}]\bigr)$, the identities

   $$
   d + a + \frac{1}{2} = \frac{a_x}{2} - \frac{1 + a_x}{2} + \frac{1}{2} \equiv 0, \qquad e + b - \frac{1}{4} = \left(\frac{1}{4} - \frac{a_x}{2}\right) + \frac{a_x}{2} - \frac{1}{4} \equiv 0
   $$

   cancel the scalar, one-body subtraction, and two-body mean-field terms identically for arbitrary $a_x$, recovering $\langle\hat{H}_{\text{OBM1}}\rangle \equiv \Omega_{\text{ref}}$;
2. **Exact reduction to `OBM1/CASCI`**: Restricting the variational space to $\mathcal{H}_{\text{CAS}(6,6)}$ (frozen doubly occupied core, empty external virtuals) annihilates every normal-ordered operator carrying an external index ($p\notin\mathcal{A}$ or $q\notin\mathcal{A}$), so $\hat{H}_{\text{OBM1}}$ reduces term-by-term to the 6-orbital `OBM1/CASCI` active-space Hamiltonian.

---

## 6. Spin-Pure Singlet Wavefunction Spaces: `CASCI` and `MRCI`

Because single-reference or collinear spin-flip (`SF-TDDFT`) methods often suffer from triplet spin contamination ($\langle\hat{S}^2\rangle > 0$) near conical intersections, `OBM1` solves simultaneously for the lowest two singlet eigenstates $(E_0, \lvert\Psi_0\rangle)$ and $(E_1, \lvert\Psi_1\rangle)$ directly inside the spin-pure ($\hat{S}^2 = 0,\ M_S = 0$) configuration state function (`CSF`) space:

- **`OBM1/CASCI`**: Spans the complete singlet space in $\text{CAS}(6,6)$. By the unitary-group Weyl dimension formula

  $$
  f(N_{\text{act}}, m, S) = \frac{2S + 1}{m + 1}\binom{m + 1}{\frac{N_{\text{act}}}{2} - S}\binom{m + 1}{\frac{N_{\text{act}}}{2} + S + 1},
  $$

  this gives $f(6, 6, 0) = 175$ singlet `CSF`s (out of $400$ determinants with $M_S = 0$).
- **`OBM1/MRCI` (untruncated first-order multireference configuration interaction, `FOCI / MRCIS`)**: Retains all four orthogonal spin-pure singlet sectors allowing at most **1 core hole** ($n_{\text{hole}} \le 1$) and at most **1 external virtual particle** ($n_{\text{part}} \le 1$) relative to $\text{CAS}(6,6)$:
  1. **`0h0p`** (`CAS`): $\mathcal{C}^{2N_c}\mathcal{A}^6\mathcal{E}^0$, active spin $S_{\mathcal{A}} = 0$, dimension $175$;
  2. **`1h`** (core $\to$ active): $\mathcal{C}^{2N_c-1}\mathcal{A}^7\mathcal{E}^0$, coupling $s_i = \tfrac{1}{2}$ with $S_{\mathcal{A}} = \tfrac{1}{2}$ into a singlet, contributing $f(7,6,\tfrac{1}{2}) = 210$ per core orbital ($210\,N_c$ total);
  3. **`1p`** (active $\to$ virtual): $\mathcal{C}^{2N_c}\mathcal{A}^5\mathcal{E}^1$, coupling $S_{\mathcal{A}} = \tfrac{1}{2}$ with $s_a = \tfrac{1}{2}$ into a singlet, contributing $f(5,6,\tfrac{1}{2}) = 210$ per virtual orbital ($210\,N_v$ total);
  4. **`1h1p`** (core + active $\to$ virtual): $\mathcal{C}^{2N_c-1}\mathcal{A}^6\mathcal{E}^1$, coupling a core–virtual pair in either singlet ($S_{\mathcal{A}}=0$, $175$) or triplet ($S_{\mathcal{A}}=1$, $f(6,6,1)=189$) symmetry, contributing $175 + 189 = 364$ per $(i,a)$ pair ($364\,N_c N_v$ total).

The total spin-pure singlet `CSF` dimension is

$$
N_{\text{CSF}} = 175 + 210\,(N_c + N_v) + 364\,N_c N_v.
$$

Physically, minimal `CAS(6,6)` lacks out-of-window orbital relaxation and systematically overestimates charge-transfer or zwitterionic excited branches. Including the `1h`, `1p`, and especially `1h1p` ($\sigma \to \sigma^*$ and out-of-window $\pi$ dynamic polarization) sectors enables the molecular framework to polarize around separated charges while preserving exact $\hat{S}^2 \equiv 0$, lowering inflated polar gaps and restoring accurate conical-intersection seam geometries.

During matrix-free `Thick-Restart Davidson` iterations, blocks involving 0 to 3 external indices are pre-contracted into compact dense operators. The four-external `1h1p <-> 1h1p` coupling splits into two table-free contractions: the exchange channel $(ia \mid jb)_{\text{scr}}$ contracts directly through the three-index factors $\mathbf{P}_{\mathcal{C}\mathcal{E}}, \mathbf{R}_{\mathcal{C}\mathcal{E}}$ in two matrix multiplications, while the Coulomb channel $(ij \mid ab)_{\text{scr}}$ transforms each spin channel's $N_c\times N_v$ amplitude matrix into the $n\times n$ `OAO` basis via $\mathbf{X}_{\mathcal{C}}(\cdot)\mathbf{X}_{\mathcal{E}}^\top$, applies elementwise $\Gamma_{AB}$ and intra-atomic $\mathbf{U}^{(A)}$, and projects back to core–virtual space, reducing per-iteration cost from $O(N_c^2 N_v^2)$ to $O(n^2 + N_c N_v T_{\text{pair}})$.

---

## 7. Analytic Nuclear Gradients, Branching-Plane Vectors, and Nonadiabatic Couplings

### 7.1 Target Observables and the Transition-Density Identity

Conical-intersection optimization and nonadiabatic dynamics require simultaneous evaluation of the adiabatic energies $(E_0, E_1)$, nuclear gradients $\nabla_{\mathbf{R}} E_I$ ($I \in \{0, 1\}$), difference-gradient vector $\mathbf{g}_{01}$, branching-plane coupling vector $\mathbf{h}_{01}$, and first-order nonadiabatic coupling vector $\mathbf{d}_{01}$:

$$
\mathbf{g}_{01} = \nabla_{\mathbf{R}}(E_1 - E_0), \qquad \mathbf{h}_{01} = (E_1 - E_0)\langle\Psi_0 \mid \nabla_{\mathbf{R}}\Psi_1\rangle_{\text{CI}} = \sum_{\mu,\nu} c_{\mu 0} c_{\nu 1}\nabla_{\mathbf{R}} H_{\mu\nu}, \qquad \mathbf{d}_{01} = \langle\Psi_0 \mid \nabla_{\mathbf{R}}\Psi_1\rangle = \frac{\mathbf{h}_{01}}{E_1 - E_0} + \mathbf{d}_{01}^{\text{MO}}.
$$

By Rayleigh–Ritz variational stationarity, converged `CASCI` or untruncated `MRCI` eigenvectors satisfy $\mathbf{H}\mathbf{c}_I = E_I\mathbf{c}_I$ with $\mathbf{c}_I^\top\mathbf{c}_J = \delta_{IJ}$, requiring no separate `CI`-amplitude response equation. For each state pair $(I, J) \in \{(0,0), (1,1), (0,1)\}$, the exact transpose of the forward contraction extracts the normal-ordered one-body reduced density matrix $\boldsymbol{\gamma}^{(IJ)} = \langle\Psi_I \mid {:}\hat{\mathbf{E}}{:}_{\mathcal{C}} \mid \Psi_J\rangle$ and three-index pair-factor adjoints $(\overline{\mathbf{P}}^{(IJ)}, \overline{\mathbf{R}}^{(IJ)})$. For $I \neq J$, orthogonality $\langle\Psi_0 \mid \Psi_1\rangle = 0$ annihilates the core-vacuum constant shift $2\delta_{pq}\mathbf{1}_{p\in\mathcal{C}}\hat{I}$, so the normal-ordered transition density equals the physical many-electron one-particle transition density matrix across all orbital blocks:

$$
\gamma_{pq}^{(01)} = \langle\Psi_0 \mid {:}\hat{E}_{pq}{:}_{\mathcal{C}} \mid \Psi_1\rangle \equiv \langle\Psi_0 \mid \sum_{\sigma} c_{p\sigma}^\dagger c_{q\sigma} \mid \Psi_1\rangle \qquad (\forall\, p, q \in \{1,\dots,n\}).
$$

### 7.2 Two-Stage Spectral Pullback and `CP-g-xTB` `Z-vector` Closure

Because $\hat{H}_{\text{OBM1}}$ depends implicitly on self-consistent orbitals and breathing-basis atomic charges through $(\Omega_{\text{ref}}, \mathbf{S}, \mathbf{C}, \boldsymbol{\epsilon}, \mathbf{n}, \mathbf{R})$, analytic derivatives follow a three-step reverse-mode chain-rule pullback:

1. **Downfolding and direct two-center nuclear pullback**: Pull $(\boldsymbol{\gamma}^{(IJ)}, \overline{\mathbf{P}}^{(IJ)}, \overline{\mathbf{R}}^{(IJ)})$ (with scalar weight $\delta = 1$ for state energies $E_{0,1}$ and $\delta = 0$ for off-diagonal coupling $\mathbf{h}_{01}$) back to explicit nuclear forces $\mathbf{g}_{\text{direct}}^{(IJ)}$ from $\Gamma_{AB}(\mathbf{R})$ together with partial adjoints $(\overline{\mathbf{X}}, \overline{\boldsymbol{\epsilon}}, \overline{\mathbf{n}})$.
2. **Daleckii–Krein spectral pullback through two-stage orthogonalization**: Using the eigendecomposition $\mathbf{M} = \mathbf{V}\operatorname{diag}(\mathbf{w}^2)\mathbf{V}^\top$ ($w_i > 0$) and the divided-difference differential of the matrix principal square root,

   $$
   \Bigl(\mathbf{V}^\top\,\mathrm{d}\bigl(\mathbf{M}^{1/2}\bigr)\,\mathbf{V}\Bigr)_{ij} = \frac{\bigl(\mathbf{V}^\top\,\mathrm{d}\mathbf{M}\,\mathbf{V}\bigr)_{ij}}{w_i + w_j},
   $$

   propagate $\overline{\mathbf{X}}$ backward through $\mathbf{M}^{1/2}$ and intra-atomic $\mathbf{D} = \operatorname{diag}_A\bigl(\mathbf{S}_{AA}^{1/2}\bigr)$ to assemble total non-orthogonal overlap and MO-coefficient adjoints $(\overline{\mathbf{S}}, \overline{\mathbf{C}})$.
3. **Multi-RHS `CP-g-xTB` linear response and breathing-charge pullback**: Batch the three adjoint right-hand sides $(E_0, E_1, \mathbf{h}_{01})$ together with the MO-transport coupling column $\mathbf{d}_{01}^{\text{MO}}$ into a four-column panel under the shared finite-temperature `FOMO-g-xTB` coupled orbital–charge Hessian, solve for the `CP-g-xTB` `Z-vector` multipliers via block conjugate gradients (`Block-CG` with `GMRES` fallback), pull back the implicit breathing-basis charge derivative through the `EEQ-BC` linear system, and contract shell-derivative integrals in a single pass to produce exact $\nabla_{\mathbf{R}} E_0$, $\nabla_{\mathbf{R}} E_1$, $\mathbf{g}_{01}$, $\mathbf{h}_{01}$, and both electron-translation-corrected and exact lab-frame nonadiabatic couplings $(\mathbf{d}_{01}^{\text{ETF}}, \mathbf{d}_{01}^{\text{exact}})$.

---

## 8. Current Scope Boundaries and Future Roadmap

Across the `MECI-242` polycyclic aromatic hydrocarbon benchmark, whenever the active window stably covers the frontier orbitals driving the state crossing, spin-pure `OBM1/MRCI` optimizes to conical intersection geometries and relative barriers in close agreement with `SF-TDDFT` references. At the same time, benchmarking highlights two structural boundaries of a fixed `(6,6)` active window in extended conjugated molecules:

1. **Active-window capacity and missing external double holes**: Extended polycyclic aromatics and multi-rotor luminogens typically carry 10 to 16 or more delocalized $\pi$ orbitals with millielectronvolt-scale frontier near-degeneracies. Truncating the active space to 6 orbitals can induce discrete orbital swaps across the window boundary during optimization or cold re-evaluation, while first-order `MRCI` ($n_{\text{hole}} \le 1$) omits external double-hole (`2h`) configurations needed to recover double excitations out of dropped $\pi$ orbitals.
2. **Solver throughput on large untruncated external spaces**: Full-molecule untruncated `1h1p` spaces grow quadratically as $N_c N_v$, making million-dimensional matrix-free `Davidson` contractions and adjoint pullbacks memory-bandwidth-bound on hundred-orbital systems.

To overcome both boundaries simultaneously, the primary development roadmap (`TODO`) is to **couple large-active-space multireference calculations (such as `MRCI`) directly with density matrix renormalization group (`DMRG`) solvers**: using smoothly projected larger paired active spaces combined with spin-adapted/state-averaged `DMRG` and tangent-space linear response to capture extended static correlation without window-boundary drops, alongside compressed dynamic-correlation contractions to substantially increase both multireference solver capability and computational speed on complex molecular systems.
