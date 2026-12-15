# Item 5 — The Exact Riemann Solver: class notes

Subphase 0.1 · sessions 2026-12-10 to 2026-12-12 · reading done: Toro Ch 1–5

> Equation and section numbers are Toro, 3rd edition, quoted from memory — check them against
> your copy. Every number in these notes was computed and checked in a Python probe.

---

## 0. The whole solver in one picture

```
left state (ρ_L, u_L, v_L, p_L)  ┐
                                 ├─→ solve ONE equation f(p) = 0 for p⋆   (Newton)
right state (ρ_R, u_R, v_R, p_R) ┘          │
                                            ↓
                              u⋆, ρ⋆L, ρ⋆R, wave speeds   (no more iteration)
                                            ↓
                              sample the solution at S = x/t = 0
                                            ↓
                              Godunov flux F = F(W at S = 0)
```

The exact Riemann solver is **one scalar root-find**. Everything else follows from `p⋆`.

---

## 1. Wave structure  *(question 1)*

Three waves leave the interface:

| Wave | Family (speed) | What it does |
|---|---|---|
| left | `u − a` | shock **or** rarefaction |
| middle | `u` | **contact** — separates gas that started left from gas that started right |
| right | `u + a` | shock **or** rarefaction |

**Sod** `(ρ, u, p) = (1, 0, 1) | (0.125, 0, 0.1)`:

```
   rarefaction ←      contact →      shock →
  (left gas expands) (the piston)  (right gas compressed)
```

**Piston picture:** the contact is a piston. It pushes *into* the right gas → shock. It pulls
*away from* the left gas → rarefaction.

**Family ≠ direction.** "`u+a` goes right, `u−a` goes left" is true in Sod only because `u = 0`
on both sides. In supersonic flow (`|u| > a`) all three waves move the same way — the normal case
inside Bondi's sonic surface. The solver must use the **sign of each wave speed**, never the family.

> ⚠ *My slips:* said the high-pressure gas moves left (it moves **right**); named only two waves
> (there are **three** — the contact is the piston).

---

## 2. The transverse velocity `v`  *(question 2)*

`v` jumps **only across the contact.**

**Why:**

1. **Nothing pushes sideways.** In an x-sweep the only force is `∂p/∂x`, along x. Combining the
   `ρv` and mass equations: `∂v/∂t + u ∂v/∂x = 0`. Each fluid particle keeps its `v` — a
   **passive scalar**.
2. **Gas flows *through* shocks and rarefactions**, keeping its `v` → `v` continuous there.
3. **No gas crosses the contact.** Left of it, every particle started left (`v_L`); right of it,
   every particle started right (`v_R`). The jump is the initial jump, never removed.

| Region | L | across fan | ⋆L | **contact** | ⋆R | across shock | R |
|---|---|---|---|---|---|---|---|
| `v` | `v_L` | `v_L` | `v_L` | **jumps** | `v_R` | `v_R` | `v_R` |

- **Ch 3 link:** 2D eigenvalues are `u−a, u, u, u+a`. `u` appears twice: one for the density
  jump, one for the `v` jump. Both live on the contact.
- **Numerical prediction (Checkpoint 4):** Godunov is diffusive. The `v` jump will be smeared over
  more cells than the shock, and will keep **widening** with time — a shock self-steepens, a
  contact does not.
- **Item 5 consequence:** `v` costs no iteration. Once `u⋆` is known, the side of the contact
  picks `v_L` or `v_R`.
- **Project link:** `l = R·u_φ` (Phase 2) is source-free, so it is carried exactly like `v`. The
  disk–halo boundary will be a contact with a jump in `l`.

> ⚠ *My slip:* said the jump is "because of shear via viscosity". Euler has **no viscosity** —
> and viscosity would *smooth* the jump, not create it. Only numerical diffusion smears it.

---

## 3. What is continuous across the contact?  *(side question)*

**Pressure `p` and the normal velocity `u`** (the sweep-direction component: `u_R` in an R-sweep,
`u_z` in a z-sweep). The tangential `v` and the density `ρ` may jump.

**Notation:** `[q] = q_R − q_L`, the jump in `q` across the discontinuity.

**Proof (Rankine–Hugoniot in the frame of the discontinuity).** Let `w = u − S` (gas velocity
relative to it) and `m = ρw` (mass flux *through* it). Fluxes balance:

| Conserved | Jump condition | Note |
|---|---|---|
| mass | `[ρw] = 0` | so `m` is the same on both sides |
| normal momentum | `[ρw² + p] = 0` → `m[w] + [p] = 0` | `ρw² = m·w`, and `m` leaves the bracket |
| transverse momentum | `[ρwv] = 0` → `m[v] = 0` | same trick |

A contact is the surface **no gas crosses**: `m = 0`. Then:

- `w_L = w_R = 0` → `u_L = u_R = S` — normal velocity continuous; the contact moves with the gas
- `[p] = 0` — pressure continuous
- `0·[v] = 0` — any `[v]` allowed
- nothing constrains `[ρ]` — density may jump

**The same three lines classify both discontinuities:**

| | `m ≠ 0` — **shock** | `m = 0` — **contact** |
|---|---|---|
| gas crosses it? | yes | no |
| `p`, `u` | jump | continuous |
| `ρ` | jumps | jumps |
| `v` | continuous (`m[v] = 0` forces `[v] = 0`) | jumps |

Physical sense: if `p` jumped, a massless sheet would feel a net force → infinite acceleration.
If `u` jumped, the gases would separate (vacuum) or interpenetrate. Toro's route: generalised
Riemann invariants across the `λ = u` wave (Ch 3).

---

## 4. The pressure equation  *(Part 1)*

**Two unknowns** in the star region: `p⋆` and `u⋆` (shared across the contact, §3).

**Each outer wave gives one relation** between the pressure behind it and the velocity behind it:

```
left wave:   u = u_L − f_L(p)
right wave:  u = u_R + f_R(p)
```

`f_K(p)` = the velocity change needed to take side K's gas from pressure `p_K` to `p`.

**The contact makes the two velocities equal** → one equation, one unknown (Toro 4.5):

```
f(p) ≡ f_L(p) + f_R(p) + (u_R − u_L) = 0

then   u⋆ = ½(u_L + u_R) + ½(f_R(p⋆) − f_L(p⋆))
```

**The two branches of `f_K`** (Toro 4.6–4.7):

| Branch | When | Physics | Form | Read it as |
|---|---|---|---|---|
| shock | `p > p_K` | Rankine–Hugoniot | `f_K = (p − p_K) / Q_K`, `Q_K = √((p + B_K)/A_K)` | pressure jump = mass flux × velocity jump |
| rarefaction | `p ≤ p_K` | isentropic; Riemann invariant `u ± 2a/(γ−1)` | `f_K = (2a_K/(γ−1))·[(p/p_K)^((γ−1)/(2γ)) − 1]` | gas trades sound speed for flow speed, losslessly |

with `A_K = 2/((γ+1)ρ_K)`, `B_K = (γ−1)/(γ+1)·p_K`.

**The branch is chosen every time `f_K` is evaluated**, by comparing the *current guess* `p`
with `p_K`:

| Guess | Left gas is… | Branch |
|---|---|---|
| `p > p_L` | compressed (piston pushes in) | shock |
| `p ≤ p_L` | expanded (piston pulls away) | rarefaction |

- **Nothing can be hard-wired** — Toro's five tests use all four combinations (computed at their
  published `p⋆`):

  | Test | 1 (Sod) | 2 | 3 | 4 | 5 |
  |---|---|---|---|---|---|
  | left wave | rarefaction | rarefaction | rarefaction | shock | shock |
  | right wave | shock | rarefaction | shock | rarefaction | shock |

- **A Newton guess may cross `p_K` mid-iteration** — fine: the branches meet at `p = p_K` with
  equal value and slope (no kink).

**Sign check on Sod** (`p⋆ = 0.30313`):

| Quantity | Value | Meaning |
|---|---|---|
| `f_L(p⋆)` | −0.92745 (rarefaction) | negative → left gas accelerated **rightward** as it expands |
| `f_R(p⋆)` | +0.92745 (shock) | positive → right gas shoved **rightward** |
| `Q_R·(u⋆ − u_R)` | 0.20313 = `p⋆ − p_R` | "pressure jump = mass flux × velocity jump" ✓ |

> ⚠ *My slip:* "the left side is a rarefaction, so `f_L` uses the rarefaction formula" — that is
> the **result**, not an input. The solver doesn't know it in advance.

---

## 5. How many roots?  *(Part 2a)*

**At most one:** `f_L` and `f_R` are both increasing (and concave down), so their sum `f` is
increasing and crosses zero at most once. (The root is of the **sum** — `f_L` alone has the
trivial root `p = p_L`.)

**Exactly one — only if `f(0) < 0`:**

| End | `f` | Sign |
|---|---|---|
| `p → ∞` | grows like `√p` (shock branch) | always positive |
| `p → 0` | `Δu − 2(a_L + a_R)/(γ−1)` | depends on the data |

**Pressure positivity condition** (Toro §4.3): `Δu < 2(a_L + a_R)/(γ−1)`.

*Physics:* each gas, expanding all the way to `p = 0`, can gain at most `2a/(γ−1)` of speed (the
Riemann invariant at `a = 0`). If the two sides separate faster than both maxima combined, a
**vacuum** opens. Example: Toro Test 2 has `Δu = 4` vs limit 7.48 → root exists, `p⋆ = 0.00189`;
with `u = ∓4` (`Δu = 8 > 7.48`) → vacuum, no root.

**For this project:** no vacuum solver in Phase 0 — **assert** the condition before iterating.

**The wave pattern is known before iterating** — evaluate `f` at `p_min`, `p_max`:

| Signs | `p⋆` lies | Pattern | Tests |
|---|---|---|---|
| `f(p_min) > 0` | below both | two rarefactions | T2 |
| `f(p_min) ≤ 0 ≤ f(p_max)` | between | one of each | T1, T3, T4 |
| `f(p_max) < 0` | above both | two shocks | T5 |

> ⚠ *My slip:* "`p_min < p⋆ < p_max` since `p⋆ = 0.30313`" — circular (uses the answer), and
> Sod-only. Also "unique solution for each curve" — the root is of the sum.

---

## 6. Newton's method  *(Part 2b)*

**From any guess above `p⋆`, the first step lands at or below `p⋆`.** Proof: the step goes to
where the tangent crosses zero; a concave-down curve lies below every tangent, so `f(p₁) ≤ 0`,
so `p₁ ≤ p⋆`. **From below**, every step climbs toward `p⋆` and never passes it.

| Test | start `p₀` | `p⋆` | first step `p₁` |
|---|---|---|---|
| T1 (Sod) | 1.0 (= `p_L`) | 0.30313 | **−0.0142** |
| T1 | 5.0 | 0.30313 | **−3.68** |
| T2 | 0.4 | 0.00189 | **−1.10** |
| T3 | 1000 | 460.9 | 298.7 |
| T5 | 5000 | 1691.6 | 670.1 |

All below `p⋆`; three **negative**. Sod from below: 0.0100 → 0.0542 → 0.1607 → 0.2689 → 0.3015 →
0.30313 (monotone, no overshoot).

**Design decisions (mine to make when writing item 5):**

| Decision | Recommendation | Evidence |
|---|---|---|
| initial guess | PVRS (Toro §4.3.2) with a positive floor; Ch 9 adaptive only if profiling asks | 4–9 iterations on all five tests; **exact** for a uniform state (`f = 0.0`, done at once). Two-rarefaction guess misses a uniform state by up to 6e-14 |
| stopping test | relative change between iterates `< ~1e-12` | quadratic convergence: 1e-6 → 1e-12 cost exactly **one** extra iteration on every test |
| negative guard | required — no standard guess is guaranteed below `p⋆` (two-rarefaction guess was above in all five) | see the trap below |
| iteration cap | `assert` if reached | worst case seen: 12 iterations |

**⚠ The floor trap.** Toro's code resets a negative iterate to an absolute `1e-6`. Sod with every
pressure × 1e-8: floored guess = 1e-6 → step negative → reset to 1e-6 → change = 0 →
**"converged" after one iteration at `p = 1e-6`, 330× the true `p⋆ = 3.03e-9`.** Bondi and
jet-funnel pressures in our units can be small.

Rules:

1. The guard must be **unit-independent** — scale the floor to the data, or replace a negative
   step with a fraction of the current iterate.
2. **A guarded step must never count as converged.**

(Resetting a Newton *iterate* is a legitimate safeguard — unlike clamping a physical state — but
only if it can never satisfy the stopping test by itself.)

---

## 7. Sampling at `x/t = 0`  *(Part 3)*

**Self-similarity.** A Riemann problem has no length or time scale, so the solution depends only
on `S = x/t`; every wave is a straight line from the origin. The interface (`x = 0`) sees `S = 0`
for all `t > 0` → **constant interface state → constant flux for the whole step**, until a wave
from the neighbouring interface arrives (CFL, item 9).

**Decision tree — six possible answers:**

```
S ≤ u⋆ ?                      ← which side of the contact
├─ yes → LEFT.   p⋆ > p_L ?
│   ├─ shock:        S ≤ S_L     → W_L          else → W⋆L
│   └─ rarefaction:  S ≤ head    → W_L
│                    S ≥ tail    → W⋆L
│                    in between  → W_Lfan(S)
└─ no  → RIGHT.  mirror image  → W_R, W⋆R or W_Rfan(S)

v rides along: v_L anywhere left of the contact, v_R anywhere right
```

**Wave speeds** (left side; right side mirrors with `+`):

| Wave | Speed | Why |
|---|---|---|
| shock | `S_L = u_L − Q_L/ρ_L` | the mass flux `Q_L` again; Toro's form `u_L − a_L√((γ+1)/(2γ)·p⋆/p_L + (γ−1)/(2γ))` |
| fan head | `u_L − a_L` | first sound wave, into undisturbed gas |
| fan tail | `u⋆ − a⋆L` | last sound wave, in the star gas |
| contact | `u⋆` | moves with the gas (`m = 0`) |

**Star densities:** behind a shock — the Rankine–Hugoniot density ratio; behind a rarefaction —
isentropic, `ρ⋆L = ρ_L (p⋆/p_L)^(1/γ)`.

**Inside a fan**, two facts fix the state at any `S`:

1. the sound wave through the origin: `u − a = S`
2. the Riemann invariant from the left state: `u + 2a/(γ−1) = u_L + 2a_L/(γ−1)`

Two equations → `u`, `a`; isentropy → `ρ`, `p` (Toro 4.56). At `S = 0`: `u = a` — the interface
sits at the **sonic point**.

**Godunov flux** from the sampled `W = (ρ, u, v, p)`:

```
F = ( ρu,   ρu² + p,   ρuv,   u(E + p) ),     E = p/(γ−1) + ½ρ(u² + v²)
```

`v` appears **twice** — in `ρuv` and inside `E`. Dropping it from `E` repeats the item 2b bug in
the flux; item 6's transverse test exists to catch it.

**Transonic rarefaction — not an edge case for TCAF.** Bondi and CENBOL flows pass through a sonic
point. Example: Sod with `u_L = 0.75` (Toro Ch 6 test 1): left fan from −0.43322 to +0.29987
straddles 0; sampled state `ρ = 0.72992`, `u = a = 1.11101`, `p = 0.64356`. The exact solver gets
this right with no fix; Harten (0.3) needs its entropy fix for exactly this case.

**`u⋆ = 0` (contact on the interface) is harmless:** both sides give `F = (0, p⋆, 0, 0)`.

---

## 8. Worked example — Sod at `S = 0` (reference numbers)

**Wave positions on the `S` line:**

```
   W_L    │   fan    │   W⋆L    │   W⋆R    │   W_R
──────────┼──────────┼──────────┼──────────┼──────────→  S = x/t
       −1.18322   −0.07027   +0.92745   +1.75216
       fan head   fan tail   contact    shock
```

`S = 0` lies between the fan tail and the contact → **W⋆L**.

| Star quantity | Value |
|---|---|
| `p⋆` | 0.30313 |
| `u⋆` | 0.92745 |
| `ρ⋆L` | 0.42632 |
| `ρ⋆R` | 0.26557 |

**Godunov flux at Sod's middle interface — Checkpoint 3 reference:**

| Component | Formula | Value |
|---|---|---|
| mass | `ρu` | 0.39539 |
| x-momentum | `ρu² + p` | 0.66984 |
| y-momentum | `ρuv` | 0 |
| energy | `u(E + p)` | 1.15404 |

Every other interface sits in a uniform region; its flux must equal that state's own flux
**exactly**.

- The momentum flux (0.66984) is over twice `p⋆` (0.30313): the extra 0.36671 is `ρu²` — momentum
  *carried* across by moving gas, not pushed across by pressure.
- `S = 0` sits only 0.070 right of the fan tail — slightly different data puts the interface
  inside the fan (the transonic case).

---

## 9. Still open for item 5

- **Part 4 (next):** the `ExactRiemannSolver` class — inputs, outputs, the test-only `p⋆`/`u⋆`
  accessor.
- Settled already (DECISIONS.md): `RiemannSolver` returns the **flux**, not the state;
  `ExactRiemannSolver` holds `const IdealGasEOS&` (ideal gas only).
- My decisions to make: initial guess, stopping tolerance, guard design, iteration cap, vacuum
  assert (§5–6).
- Unanswered from earlier: should `IdealGasEOS::soundSpeed` assert `p > 0`? The solver takes the
  sound speed of both states.

## Summary of my corrected misconceptions

| I said | Correct |
|---|---|
| high-pressure gas moves left | it moves right, into the low-pressure gas |
| two waves | three — the contact is the piston |
| `u+a` always goes right | family ≠ direction; supersonic flow sends all waves one way |
| `v` jumps because of viscous shear | Euler has no viscosity; `v` jumps because no gas crosses the contact |
| the branch is fixed by which side is a rarefaction | the branch is chosen per evaluation, by comparing the guess with `p_K` |
| bracket `p⋆` using `p⋆ = 0.30313` | circular; use the signs of `f(p_min)`, `f(p_max)` |
| one root "for each curve" | one root of the **sum** `f = f_L + f_R + Δu` |
| Newton's first step from above "depends on Δp" | the distance does; the side doesn't — always at or below `p⋆` |
