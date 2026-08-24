# TCAF — Numerical Solver

Finite-volume, shock-capturing solver for the compressible Euler equations with a
gravitational source. Built incrementally toward an axisymmetric cylindrical `(R,z)`
two-component accretion flow with a standing CENBOL shock, collimated jets, and MHD.

Not Navier–Stokes: this flow is inviscid. The dissipation under study is *numerical*,
which is what the Godunov-vs-TVD comparison measures.

The analytic reference solution lives in [`../Transonic_Flows/Bondi/`](../Transonic_Flows/Bondi/)
and is complete — Phase 1 validates against it.

---

## Build

Compilers are selected by preset, never hard-coded in `CMakeLists.txt`. Each preset gets
its own build tree, so clang and gcc coexist without reconfiguring.

```bash
cd Simulation

cmake --preset clang && cmake --build --preset clang    # default
cmake --preset gcc   && cmake --build --preset gcc      # portability check

ctest --preset clang
```

| Preset | Compiler | Notes |
|---|---|---|
| `clang` | Homebrew LLVM `clang++` | Primary. Debug + ASan/UBSan |
| `gcc` | Homebrew `g++-16` | Second opinion. Has `submdspan`; libc++ does not yet |
| `clang-release` / `gcc-release` | — | Optimised, no sanitizers |

`CMAKE_BUILD_TYPE` defaults to `Debug` — without that guard CMake passes **no** optimisation
flags at all, not even `-O0`, and you end up benchmarking an unoptimised build.

---

## Phase 0 — the algorithm

Everything Phase 0 builds is **one time loop**. Subphase 0.1 writes it; 0.2 through 0.5 each
replace exactly one part of it.

> Phase numbering follows the workflow plan, not `CLAUDE.md` — plan Phase 0 spans
> CLAUDE.md Phases 0–3.

| Subphase | Adds | Status |
|---|---|---|
| **0.1** | 1D Cartesian, exact Riemann, 1st-order Godunov, forward Euler | in progress |
| **0.2** | MUSCL reconstruction + limiters, SSP-RK2 | |
| **0.3** | Harten TVD (characteristic decomposition) | |
| **0.4** | 2D Cartesian, Strang splitting | |
| **0.5** | Cylindrical `(R,z)` geometry | |

### The three waves

The Euler flux Jacobian has three eigenvalues. Which one a wave belongs to determines
whether it can steepen, spread, or neither.

| Eigenvalue | Character | Consequence |
|---|---|---|
| `λ₁ = u − a` | genuinely nonlinear | shock **or** rarefaction |
| `λ₂ = u` | linearly degenerate | always a contact: `p`, `u` continuous, `ρ` jumps |
| `λ₃ = u + a` | genuinely nonlinear | shock **or** rarefaction |

That `λ₂` carries no jump in `p` or `u` is what collapses six unknowns in the star region
down to two — `p*` and `u*` — and makes an exact solver possible.

---

### 1 · The core loop (Subphase 0.1)

```mermaid
flowchart TD
    A["Initialise — Sod IC<br/>uniform grid + ghost cells"] --> B["t = 0"]
    B --> C["Fill ghost cells<br/>transmissive"]
    C --> D["Compute dt from CFL<br/>dt = C · dx / S_max"]
    D --> E["Convert U to W<br/>conserved to primitive"]
    E --> F["Loop over interfaces i+1/2"]
    F --> G["Reconstruct W_L, W_R<br/>piecewise constant"]
    G --> H["Exact Riemann solve"]
    H --> I["Interface flux<br/>F = F of W sampled at x/t = 0"]
    I --> J{"more interfaces?"}
    J -->|yes| F
    J -->|no| K["Conservative update<br/>U_i -= dt/dx times flux difference"]
    K --> L["t = t + dt"]
    L --> M{"reached t_end?"}
    M -->|no| C
    M -->|yes| N["Write CSV"]
```

`S_max = max(abs(u) + a)` over all cells, **recomputed every step**. Computing it once from
initial data works on Sod and then fails silently at 0.5's free expansion.

**Why one flux evaluation per interface suffices.** The Riemann problem is self-similar — its
solution depends on `x` and `t` only through `x/t`. The ray `x/t = 0` sits on the interface, so
the state there is constant in time, and the flux integral over the step collapses to `Δt · F`
with no time quadrature. That constancy also *is* the CFL condition: it holds only while waves
from neighbouring interfaces have not arrived.

---

### 2 · Inside the exact Riemann solve

```mermaid
flowchart TD
    A["Given W_L, W_R"] --> B{"vacuum?<br/>du exceeds 2(a_L + a_R)/(gamma-1)"}
    B -->|yes| C["Vacuum — no star region<br/>two rarefactions, gas separates"]
    B -->|no| D["Initial guess p0<br/>two-rarefaction estimate<br/>MUST underestimate p_star"]
    D --> E["Newton step<br/>p := p - f(p)/f'(p)"]
    E --> F{"converged?"}
    F -->|no| E
    F -->|yes| G["p_star"]
    G --> H["u_star = mean of u_L,u_R<br/>plus half of f_R - f_L"]
    H --> I["Star densities<br/>Hugoniot if shock<br/>isentrope if rarefaction"]
    I --> J["Wave speeds<br/>shock: from mass flux m<br/>fan: head and tail"]
    J --> K["Sample at x/t = 0"]
    K --> L["F = F of sampled state"]
```

`f(p) = f_L(p) + f_R(p) + (u_R − u_L)`, each `f_K` piecewise: shock branch if `p > p_K`,
rarefaction branch if `p ≤ p_K`.

**The wave pattern is an output, not an input.** There is no "classify the pattern" step —
branch selection happens inside the iteration because each `f_K` is defined piecewise. You read
the pattern off afterwards by comparing `p*` against `p_L` and `p_R`. If the implementation
needs the pattern *before* solving, something is structurally wrong.

**Why the initial guess must underestimate `p*`.** `f` is strictly increasing (unique root) and
concave (every tangent lies above it). Starting below the root, Newton steps monotonically
upward and cannot overshoot. Starting above it, concavity works against you and the tangent's
zero can land negative — then the shock branch's square root gives NaN on iteration one.

Two distinguishable failure modes:

| Symptom | Cause |
|---|---|
| iterates oscillate with growing amplitude | wrong derivative |
| iterates walk steadily negative | initial guess too high |

---

### 3 · Sampling at `x/t = 0`

```mermaid
flowchart TD
    A{"u_star positive?"} -->|yes| B["interface is LEFT of contact"]
    A -->|no| C["interface is RIGHT of contact<br/>mirror the logic"]
    B --> D{"left wave is..."}
    D -->|shock| E{"S_shock positive?"}
    E -->|yes| F["W_L — shock not arrived"]
    E -->|no| G["W_star_L — shock passed"]
    D -->|rarefaction| H{"S_head positive?"}
    H -->|yes| F
    H -->|no| I{"S_tail negative?"}
    I -->|yes| G
    I -->|no| J["INSIDE THE FAN<br/>similarity formula from<br/>x/t = u - a and the<br/>Riemann invariant"]
```

The inside-fan branch fires whenever the flow is transonic across the interface — the normal
case in accretion, not an edge case. Sod exercises it from day one.

---

### 4 · What each later subphase changes

Deltas against the 0.1 loop. Everything not listed stays identical.

#### 0.2 — MUSCL + limiters, SSP-RK2

- **replaces** the *Reconstruct* step: piecewise-constant → piecewise-linear. Slope per cell,
  run through a limiter (minmod / van Leer / superbee), extrapolated to the interface.
- **replaces** the *time integrator*: forward Euler → two-stage SSP-RK2, so the whole
  flux-and-update block runs twice per step.
- **unchanged**: the Riemann solver. It never learns its inputs came from a linear
  reconstruction rather than a cell average.
- **needs** 2 ghost cells instead of 1.

*Gate:* Sod sharp; convergence order ≈2 in smooth regions vs ≈1 for 0.1. Measure on a smooth
problem or exclude a window around the discontinuity — a domain-wide L1 norm blends first-order
shock error with second-order smooth error and reads as failure when the scheme is correct.

#### 0.3 — Harten TVD

- **replaces** the whole *Reconstruct → Riemann → Flux* chain. Harten's scheme modifies the flux
  directly: first-order flux plus a limited antidiffusive correction built from jumps projected
  onto characteristic fields. No left/right state pair is ever formed — which is why
  `FluxScheme`, not `Reconstruction`, is the top-level abstraction.
- **adds** eigenvalues and left/right eigenvectors of the flux Jacobian, plus the Harten–Hyman
  entropy fix.
- **why**: this is what Ryu's TCAF simulations used (Molteni, Ryu & Chakrabarti 1996), making
  later CENBOL results directly comparable to published ones.

*Gate:* matches 0.2's sharpness on Sod, **and** the entropy fix is demonstrably active — build a
transonic rarefaction and confirm no expansion shock forms. Not optional: every interesting flow
in this project is transonic.

#### 0.4 — 2D Cartesian, Strang splitting

```mermaid
flowchart LR
    A["U at t_n"] --> B["x-sweep<br/>dt/2"]
    B --> C["y-sweep<br/>dt"]
    C --> D["x-sweep<br/>dt/2"]
    D --> E["U at t_n+1"]
```

- **wraps** an outer sweep structure around the whole 0.1 loop body.
- **unchanged**: Riemann solver, reconstruction, limiter, integrator — none of them learn they
  are in 2D. That is the entire point of splitting.
- **adds** transverse velocity as a passively advected scalar. It never enters the pressure, so
  it never enters the acoustic wave structure; it jumps only across the contact.

Alternating the sweep order between steps is what buys second-order accuracy. Forgetting to
alternate degrades it silently.

*Gate:* axis-aligned 2D Sod reproduces 1D exactly; diagonal Sod shows no axis bias.

#### 0.5 — Cylindrical `(R,z)`

- **replaces** the *update*: fluxes weighted by interface areas and divided by cell volume
  instead of by `dx`, with `A_R = 2πR·dz` and `V = π(R²₊ − R²₋)·dz`.
- **adds** a geometric source term in radial momentum — flat-space geometry, present even at
  zero rotation, distinct from Phase 2's centrifugal term.
- **adds** axis handling at `R = 0`: reflecting, `u_R` odd.
- **unchanged**: everything about the flux computation. Geometry lives behind the `Grid`
  interface and never appears inline in the update loop.

*Gate (Phase 0 gate):* uniform radial outflow stays uniform; free expansion matches analytic.

---

## Checkpoints inside 0.1

| | Checkpoint | Done when |
|---|---|---|
| **CP1** | Builds and does nothing | Both presets configure, build clean under `-Wall -Wextra -Wpedantic`, binary runs. ✅ |
| **CP2** | **Riemann solver correct in isolation** | All five Toro tests pass on `p*`, `u*` to ≥5 significant figures, `ctest` green — *before* the solver is wired into any time loop |
| **CP3** | One Godunov step is right | Single step on Sod, interface fluxes compared against exact |
| **CP4** | **0.1 gate** | Sod to `t = 0.2`: shock, contact, rarefaction all in the right *places*; smeared but not oscillatory |

CP2 is strict for a reason. A Godunov scheme is forgiving of a slightly wrong Riemann solver —
a `p*` off by 1% still runs, still looks stable, and puts the shock in *almost* the right place,
which is indistinguishable by eye from first-order numerical diffusion. Testing the solver as a
pure function costs an hour and removes that ambiguity from every later debugging session.

Sod reference (`γ = 1.4`, `ρ,u,p = 1,0,1 | 0.125,0,0.1`): `p* ≈ 0.30313`, `u* ≈ 0.92745`.
Verify against Toro Table 4.1 before hard-coding. Toro Test 2 (the "123 problem", near-vacuum
star region) is the one that breaks naive implementations.

---

## Layout

```
Simulation/
├── CMakeLists.txt          compiler-neutral build description
├── CMakePresets.json       compiler selection lives here
├── .clang-format           style is automatic; format-on-save is wired up
├── include/tcaf/core/      Variables.hpp, EOS.hpp, IdealGasEOS.hpp, ...
├── src/tcaf/core/          mirrors include/ -> tcaf_core
├── apps/                   thin main() drivers
├── tests/                  CTest executables, no framework
├── analysis/               Python: exact Riemann, convergence, diagnostics
├── notebooks/              Jupyter analysis
└── build/{clang,gcc}/      gitignored, one tree per preset
```

`core/` stays flat until it is genuinely hard to scan. Subdivide when a directory
earns it, not on principle.
