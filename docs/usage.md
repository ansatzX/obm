# Using OBM

Follow the [installation guide](install.md) before running these examples. Each Python block is a separate script. Use a fresh working directory for the optimization examples.

## Model, levels and units

`obm` is the Python interface to the OBM framework. The only supported model is `"OBM1"`. Select the electronic-structure level separately with `method="CASCI"` (default) or `method="MRCI"`. Names are case-sensitive. Both methods return the two lowest singlet roots for a neutral closed-shell reference.

| Quantity | Convention |
|---|---|
| Atomic numbers | Integer vector `z` of length `N`, entries 1 through 103 |
| Coordinates | Finite `x` of shape `(N, 3)`, in bohr, in the same atom order as `z` |
| Energies and gaps | Hartree (Ha) |
| Nuclear gradients, `g` and `h` | Ha/bohr |
| Nonadiabatic derivative couplings | Inverse bohr |

Convert Cartesian coordinates in angstroms to bohr by dividing by 0.529177210903. Gradients are energy derivatives. Negate a gradient to obtain a force.

Both levels start with six electrons in six orbitals. The initial window contains the three highest occupied and three lowest virtual reference orbitals. The CASCI pairing step uses an SVD to align the virtual subspace with the occupied projections, retaining the original virtual basis for a rank-deficient pairing. MRCI keeps the reference ordering initially and adds the one-hole, one-particle and one-hole–one-particle sectors to the CAS. During optimization, both paths track the previous active space by overlap, retaining three orbitals on each side of the occupied–virtual boundary.

The public calls require an even valence electron count and at least three occupied and three virtual orbitals. The MRCI implementation rejects more than 500 reference orbitals. Neither call exposes charge, multiplicity or active-space size. See the [method description](method.md) for the Hamiltonian and response equations.

## Python single point

`obm.single_point(z, x, method="CASCI", *, model="OBM1", param=None)` starts from a fresh reference guess. It returns an `obm.Result` dataclass. Read its fields as attributes.

```python
import numpy as np
import obm

z = [6, 8, 1, 1]
angstrom = np.array([[0, 0, 0], [1.21, 0, 0],
                     [-0.54, -0.935, 0.03], [-0.54, 0.935, 0.09]])
x = angstrom / 0.529177210903

for level in ("CASCI", "MRCI"):
    r = obm.single_point(z, x, method=level, model="OBM1")
    print(level, "energies (Ha)", r.energy)
    print("gap (Ha)", r.energy[1] - r.energy[0])
    print("active orbital indices", r.active)
    print("S0 and S1 gradients (Ha/bohr)", r.gradient)
    print("g and h (Ha/bohr)", r.g, r.h)
    print("ETF and lab-frame NACs (1/bohr)", r.nac_etf, r.nac_exact)
    np.testing.assert_allclose(r.g, r.gradient[1] - r.gradient[0])
```

| Field | Shape | Meaning |
|---|---|---|
| `energy` | `(2,)` | S0 and S1 energies, in that order |
| `gradient` | `(2, N, 3)` | Root, atom, Cartesian component |
| `g` | `(N, 3)` | S1 gradient minus S0 gradient |
| `h` | `(N, 3)` | Off-diagonal Hamiltonian derivative in the branching plane |
| `nac_etf` | `(N, 3)` | Derivative coupling with uniform translation projected out |
| `nac_exact` | `(N, 3)` | Lab-frame derivative coupling including orbital transport |
| `active` | `(6,)` | Zero-based reference orbital indices spanning the active space |

The formaldehyde example gives approximately −114.540911 and −114.381676 Ha with CASCI, and −114.560995 and −114.459343 Ha with MRCI. A change in relative electronic phase can reverse the signs of `h` and the couplings. Derivative couplings contain an inverse energy gap. At a crossing, inspect the gap and branching plane instead of interpreting a large coupling as a finite observable.

## Optimization

`obm.optimize(z, x, method="CASCI", *, model="OBM1", param=None, target="seam", maxiter=230, output=None)` returns `(status, coordinates)`. The molecular inputs and model choices are the same as for `single_point`.

| Keyword | Effect |
|---|---|
| `target` | `"s0"` for ground-state relaxation or `"seam"` for an S0/S1 minimum-energy conical intersection search |
| `maxiter` | Positive integer limit on trial iterations, including rejected trials |
| `output` | Path to a directory for logs and snapshots. With `None`, a temporary directory is removed on return. |

For a ground-state relaxation, the RMS gradient threshold is 0.0001 Ha/bohr. The seam search starts with a penalty objective when far from degeneracy and switches to a constrained step near the seam. Convergence requires a gap at most 0.00005 Ha and an RMS projected mean gradient at most 0.0003 Ha/bohr. These thresholds are fixed in the optimizer. Raising `maxiter` changes the trial budget only.

### Ground-state relaxation

```python
import numpy as np
import obm

z = [6, 8, 1, 1]
x = np.array([[0, 0, 0], [1.21, 0, 0],
              [-0.54, -0.935, 0.03], [-0.54, 0.935, 0.09]]) / 0.529177210903
status, y = obm.optimize(z, x, method="MRCI", model="OBM1", target="s0",
                         maxiter=100, output="formaldehyde-s0")
print("S0 status", status)
if status == "ok" and y is not None:
    check = obm.single_point(z, y, method="MRCI")
    print("S0 energy (Ha)", check.energy[0])
    print("S0 gradient RMS (Ha/bohr)", np.sqrt(np.mean(check.gradient[0]**2)))
    print("coordinates (angstrom)", y * 0.529177210903)
```

### Seam search

This example starts from a distorted ethylene geometry. A fresh single point can select a different active window from the tracked trajectory. Compare the indices and gap before using the final structure.

```python
import numpy as np
import obm

z = [6, 6, 1, 1, 1, 1]
x = np.array([[0, 0, 0], [1.45, 0.01, 0],
              [-0.54, -0.935, 0.03], [-0.54, 0.935, 0.07],
              [1.99, 0.02, 0.93], [1.09, 0.1, -0.93]]) / 0.529177210903
status, y = obm.optimize(z, x, target="seam", output="ethylene-seam")
print("seam status", status)
if status == "ok" and y is not None:
    check = obm.single_point(z, y)
    with np.load("ethylene-seam/trajectory.npz") as step:
        print("tracked gap (Ha)", step["E"][1] - step["E"][0])
        print("projected gradient RMS (Ha/bohr)", step["score"][0])
        print("tracked and fresh indices", step["ids"], check.active)
    print("fresh gap (Ha)", check.energy[1] - check.energy[0])
```

### Status and saved files

`"ok"` means the optimizer met its local stopping criteria. It does not establish a global minimum or the identity of the electronic states. `"budget"` means the trial limit was reached, `"stalled"` indicates repeated rejected steps, and `"failed"` indicates failure before a first accepted point. The native step can also return `"rank1"` for a vanishing difference gradient, `"rank2"` for a vanishing orthogonal component of the coupling, `"rank3"` for a nonpositive constraint determinant or `"rank4"` for a nonfinite step norm. Coordinates are the last accepted geometry in bohr, or `None` if no snapshot exists. Treat any non-`"ok"` geometry as diagnostic.

- `trajectory.log` records iterations, including rejection and reference-retry messages.
- `trajectory.npz` stores the last accepted point. Its fields are `z`, `x`, `E`, `grad`, `h`, `ids`, `score`, `ok`, `it`, `phase`, `den` and `eref`. The trial index `it` starts at zero. The `phase` codes are 0 for S0, 1 for the constrained seam step and 2 for the penalty step.
- `trajectory_best.npz` stores the lowest S0 energy or, for a seam, the lowest internal sum of gap and step RMS score. It can differ from the returned point.

Use a new output directory for each run. Existing names beginning with `trajectory` cause `FileExistsError`. Invalid model names, methods or input dimensions raise `ValueError`.

## Parameter Files and Fine-Tuning

Each call starts with the compiled OBM1 values and applies one file or nested dictionary. Pass `param={}` to select the compiled values alone. With `param=None`, discovery checks `OBM_PARAM_FILE`, each directory in `OBM_PARAM_PATH`, then the installed and source parameters. The first matching file wins. An optimization keeps the same values throughout its trajectory.

Save this partial override as `trial.toml`. It changes the exchange fraction and carbon hardness.

```toml
[obm]
ax = 0.50

[element.C]
gam = 0.425
```

```python
from pathlib import Path
import numpy as np
import obm

z = [6, 8, 1, 1]
x = np.array([[0, 0, 0], [1.21, 0, 0],
              [-0.54, -0.935, 0.03], [-0.54, 0.935, 0.09]]) / 0.529177210903
trial = {"obm": {"ax": 0.50}, "element": {"C": {"gam": 0.425}}}
a = obm.single_point(z, x, param=Path("trial.toml"))
b = obm.single_point(z, x, param=trial)
np.testing.assert_array_equal(a.energy, b.energy)
print(a.energy)
status, y = obm.optimize(z, x, method="MRCI", param=trial, maxiter=1)
print(status)  # One trial step only.
```

Use the shipped file as the field reference. The native reader accepts section headers, decimal numeric assignments, single-line arrays, comments and the exact model metadata. For example, `[element.O.shells.2p]` selects the second shell in oxygen. Keep array lengths and basis topology (`ns`, `na`, `al`, `l`, `ng`) fixed. The closed-shell solver preserves `en`, `wll_scale` and `spin_w0` as read-only reference data. Use `pauling_en` for EEQ. Unknown names, duplicate assignments, invalid dimensions and nonfinite values raise `ValueError`.

Temperatures `etemp` and `etemp_retry` are in kelvin. The retry temperature generates an initial density only. The upper model uses `obm_gam` when supplied for an element, otherwise its `gam`. Multiply this hardness by `gamma_scale` for two-center MNOK and by `s1c_scale` for the one-center tensor. An element's `obm_s1c_scale` replaces the global one-center scale. The lower reference always uses `gam`.

For C11, call `obm_param_load("trial.toml")` before building the basis, or pass `NULL` for discovery. `obm_param_text` accepts the same subset in memory. A failed load returns nonzero, preserves the previous thread-local settings and reports details through `obm_param_error()`. Load once per calling thread and keep parameters unchanged from the forward calculation through response. `obm_param_reset()` restores embedded defaults. The example below reads `ax`, both temperatures and both hardnesses through `obm_param_get`. Existing low-level functions still take explicit arguments.

## C11 single point

Save the following as `consumer/point.c`. This fixed-size OBM1/CASCI example uses the same formaldehyde geometry as the Python single point. The installed headers expose separate reference, CI and response routines. The example uses six occupied reference orbitals, ten basis functions and atomic orbital offsets specific to this molecule. Changing the atomic numbers requires recomputing the dimensions and occupations.

The buffers are contiguous and row-major. The program constructs the one-center tensors, evaluates the two roots, propagates their adjoints and contracts the transition density into the reference orbital basis. It checks for separated orbital energies before passing a null spectral-block pointer. For degenerate orbitals use the Python implementation, which constructs the extra response blocks.

```c
#include <libgxtb.h>
#include <obm.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

enum { A = 4, N = 10, L = N*N, R = 3*A, NV = 2*256 + 2 };
#define CHECK(expr) do { int rc = (expr); if (rc) { \
    fprintf(stderr, "%s returned %d\n", #expr, rc); goto done; \
} } while (0)

int main(int argc, char **argv) {
    double p[5];
    if (obm_param_load(argc > 1 ? argv[1] : NULL)) {
        fprintf(stderr, "%s\n", obm_param_error());
        return EXIT_FAILURE;
    }
    const int z[A] = {6, 8, 1, 1}, f[A+1] = {0, 4, 8, 9, 10};
    double x[R] = {0,0,0, 1.21,0,0, -.54,-.935,.03, -.54,.935,.09};
    int dims[3], ids[6], status = EXIT_FAILURE;
    double g[A], V[NV], q[A], cn[A], S[L], D[3*L], Q[6*L], H[L];
    double ref, C[L], eps[N], occ[N], U[N*6], h[1333], E[2], ci[800], dm[3999];
    double bS[3*L], bC[3*L], be[3*N], bn[3*N], br[3*R], w[3], td[36];
    double gamma[L] = {0}, out[5*R], stats[16];
    void *ctx = NULL, *work = NULL;

    for (int i = 0; i < R; ++i) x[i] /= 0.529177210903;
    CHECK(gx_size(A, z, dims));
    if (dims[1] != N) goto done;

    /* Pack each atom's one-center integrals in shell order. */
    for (int a = 0, base = 0; a < A; ++a) {
        int shell[8], l[4], off[5] = {0}, m = 0;
        double e[36], c[36], pop[4], ex[36], co[36];
        int ns = gx_element(z[a], shell, e, c, &g[a], pop);
        if (ns < 1 || ns > 4) goto done;
        for (int i = 0; i < ns; ++i) {
            l[i] = shell[2*i];
            m += 2*l[i] + 1;
            off[i+1] = off[i] + shell[2*i+1];
            for (int j = 0; j < shell[2*i+1]; ++j) {
                ex[off[i]+j] = e[9*i+j];
                co[off[i]+j] = c[9*i+j];
            }
        }
        if (m != f[a+1] - f[a]) goto done;
        CHECK(obm_eri(ns, l, off, ex, co, V+base));
        if (!(V[base] > 0)) goto done;
        CHECK(obm_param_get(z[a], p));
        g[a] = p[4];
        double scale = p[3] / V[base];
        for (int i = 0; i < m*m*m*m; ++i) V[base++] *= scale;
    }

    CHECK(gx_run(A, z, x, 0, p[1], 0, NULL, NULL, NULL, NULL, NULL, NULL,
                 q, cn, S, D, Q, H, &ref, C, eps, occ, NULL, NULL));
    for (int i = 1; i < N; ++i)
        if (eps[i] - eps[i-1] < 1e-10) goto done;
    CHECK(obm_cache(&ctx));
    work = malloc(obm_bytes(N, A, f));
    if (!work) goto done;
    CHECK(obm_forward(ctx, work, N, A, f, x, g, S, C, eps, occ, 6, ref,
                      V, 0, NULL, 0, p[0], 1, ids, U, h, E, ci, dm));
    CHECK(obm_adjoint(work, N, A, f, x, C, eps, 6, V, p[0], U, ci, dm,
                      bS, bC, be, bn, br, w, td));
    for (int i = 0; i < L; ++i)
        for (int j = 0; j < 36; ++j)
            gamma[i] += U[6*(i/N)+j/6] * td[j] * U[6*(i%N)+j%6];
    if (!(E[1] > E[0])) goto done;
    CHECK(gx_response(A, z, x, 0, p[1], S, D, Q, H, q, cn, C, eps, occ,
                      w, bS, bC, be, bn, gamma, NULL, br, E[1]-E[0], out, stats));
    printf("E0 E1 (Ha): %.12f %.12f\n", E[0], E[1]);
    puts("component grad0 grad1 g h nac_etf nac_exact");
    for (int i = 0; i < R; ++i) {
        for (int k = 0; k < 5; ++k)
            if (!isfinite(out[k*R+i])) goto done;
        printf("%d %.12g %.12g %.12g %.12g %.12g %.12g\n", i,
               out[i], out[R+i], out[R+i]-out[i], out[2*R+i],
               out[3*R+i], out[4*R+i]);
    }
    status = EXIT_SUCCESS;
done:
    free(work);
    if (ctx) obm_free_cache(ctx);
    obm_param_reset();
    return status;
}
```

With `prefix` set to the installation prefix, run these commands from the directory containing `consumer/`. Adjust `lib` for a different installation layout.

```bash
cc -std=c11 -Wall -Wextra -I"$prefix/include" consumer/point.c \
   -L"$prefix/lib" -Wl,-rpath,"$prefix/lib" -lobm -lgxtb -lm -o consumer/point
./consumer/point
./consumer/point trial.toml  # After saving the partial override above.
```

The component index runs through x, y and z for each atom in input order. The six numeric columns after it correspond to the two gradients, `g`, `h`, `nac_etf` and `nac_exact`. For a CMake build of the same file, use the [consumer project](install.md#use-obm-from-cmake).
