"""High-precision reference values for tests/test_exact_riemann.cpp.

Solves the exact Riemann problem for the 1D Euler equations (ideal gas, gamma = 1.4) in 80-digit
decimal arithmetic and prints the C++ initialisers that test_exact_riemann.cpp freezes:
star pressure and velocity, star densities either side of the contact, and the Godunov flux at
S = x/t = 0.

Independent of the C++ solver by construction: its own Newton iteration (plain, from a simple
positive guess), its own sampler written out separately for each side (no sigma trick), and its
own flux. Agreement between the two is therefore evidence, not an echo.

Inputs are first rounded to the double the test actually passes in (Decimal(float(s))), and the
exact answer is computed for THAT input. This matters: Toro prints Test 5's u* = 8.68975, which
he computed from the unrounded outputs of Tests 3 and 4; with Table 4.1's inputs as printed, the
exact answer is 8.68977.

Usage (from Simulation/):
    python3 analysis/riemann_reference.py            # C++ initialisers
    python3 analysis/riemann_reference.py --table    # the same values as a readable table

Notation follows Toro, Riemann Solvers and Numerical Methods for Fluid Dynamics, Ch. 4.
"""

import sys
from decimal import Decimal as D, getcontext

getcontext().prec = 80  # well beyond double; the near-vacuum case needs the headroom

GAMMA = D("1.4")
G = (GAMMA - 1) / (GAMMA + 1)
Z = (GAMMA - 1) / (2 * GAMMA)

# (name, left (rho, u, p), right (rho, u, p)) as the decimal strings written in the C++ test.
# v = 0 in every case; the test adds transverse velocity itself where it needs it.
CASES = [
    ("Toro 1 (Sod)", ("1", "0", "1"), ("0.125", "0", "0.1")),
    ("Toro 2 (123)", ("1", "-2", "0.4"), ("1", "2", "0.4")),
    ("Toro 3 (blast, left half)", ("1", "0", "1000"), ("1", "0", "0.01")),
    ("Toro 4 (blast, right half)", ("1", "0", "0.01"), ("1", "0", "100")),
    ("Toro 5 (shock collision)", ("5.99924", "19.5975", "460.894"), ("5.99242", "-6.19633", "46.0950")),
    ("sonic left fan (Sod, uL = 0.75)", ("1", "0.75", "1"), ("0.125", "0", "0.1")),
    ("sonic right fan (mirror of the above)", ("0.125", "0", "0.1"), ("1", "-0.75", "1")),
]

# Near-vacuum regression: uR - uL is 0.99959 of the vacuum budget 2(aL + aR)/(gamma - 1).
NEAR_VACUUM = (
    ("2.1925761474283503", "-1.5265336447491251", "0.048715000564847157"),
    ("10.724832241960959", "0.15068998177922044", "0.19418791559056967"),
)


def as_double(s):
    """The exact value of the double nearest to the decimal string s."""
    return D(float(s))


def sound_speed(rho, p):
    return (GAMMA * p / rho).sqrt()


def f_K(p, rho_K, p_K):
    """Toro's pressure function for one side and its derivative: shock branch if p > p_K."""
    a_K = sound_speed(rho_K, p_K)
    if p > p_K:
        A, B = 2 / ((GAMMA + 1) * rho_K), G * p_K
        q = (A / (p + B)).sqrt()
        return (p - p_K) * q, q * (1 - (p - p_K) / (2 * (p + B)))
    return 2 * a_K / (GAMMA - 1) * ((p / p_K) ** Z - 1), (1 / (rho_K * a_K)) * (p / p_K) ** (-(GAMMA + 1) / (2 * GAMMA))


def star_state(L, R):
    """p*, u* by plain Newton on f_L + f_R + (uR - uL) = 0; a step to p <= 0 divides p by 10."""
    (rho_L, u_L, p_L), (rho_R, u_R, p_R) = L, R
    p = (p_L + p_R) / 2
    for _ in range(2000):
        fl, dl = f_K(p, rho_L, p_L)
        fr, dr = f_K(p, rho_R, p_R)
        p_new = p - (fl + fr + u_R - u_L) / (dl + dr)
        if p_new <= 0:
            p_new = p / 10
        if abs(p_new - p) / p < D("1e-60"):
            p = p_new
            break
        p = p_new
    else:
        raise RuntimeError("Newton did not converge")
    fl, _ = f_K(p, rho_L, p_L)
    fr, _ = f_K(p, rho_R, p_R)
    return p, (u_L + u_R) / 2 + (fr - fl) / 2


def star_density(p, rho_K, p_K):
    """Shock (Rankine-Hugoniot) if p > p_K, otherwise isentropic rarefaction."""
    if p > p_K:
        return rho_K * ((p / p_K + G) / (G * p / p_K + 1))
    return rho_K * (p / p_K) ** (1 / GAMMA)


def sample(L, R, p, u, S):
    """Primitive (rho, u, p) at S = x/t. Toro 4.5, each side written out separately."""
    (rho_L, u_L, p_L), (rho_R, u_R, p_R) = L, R
    if S <= u:  # left of the contact
        a = sound_speed(rho_L, p_L)
        if p > p_L:  # left shock
            S_L = u_L - a * ((GAMMA + 1) / (2 * GAMMA) * p / p_L + (GAMMA - 1) / (2 * GAMMA)).sqrt()
            return (rho_L, u_L, p_L) if S <= S_L else (star_density(p, rho_L, p_L), u, p)
        S_head, S_tail = u_L - a, u - a * (p / p_L) ** Z  # left rarefaction
        if S <= S_head:
            return (rho_L, u_L, p_L)
        if S > S_tail:
            return (star_density(p, rho_L, p_L), u, p)
        base = 2 / (GAMMA + 1) + G / a * (u_L - S)
        return (rho_L * base ** (2 / (GAMMA - 1)), 2 / (GAMMA + 1) * (a + (GAMMA - 1) / 2 * u_L + S),
                p_L * base ** (2 * GAMMA / (GAMMA - 1)))
    a = sound_speed(rho_R, p_R)  # right of the contact
    if p > p_R:  # right shock
        S_R = u_R + a * ((GAMMA + 1) / (2 * GAMMA) * p / p_R + (GAMMA - 1) / (2 * GAMMA)).sqrt()
        return (rho_R, u_R, p_R) if S >= S_R else (star_density(p, rho_R, p_R), u, p)
    S_head, S_tail = u_R + a, u + a * (p / p_R) ** Z  # right rarefaction
    if S >= S_head:
        return (rho_R, u_R, p_R)
    if S < S_tail:
        return (star_density(p, rho_R, p_R), u, p)
    base = 2 / (GAMMA + 1) - G / a * (u_R - S)
    return (rho_R * base ** (2 / (GAMMA - 1)), 2 / (GAMMA + 1) * (-a + (GAMMA - 1) / 2 * u_R + S),
            p_R * base ** (2 * GAMMA / (GAMMA - 1)))


def godunov_flux(W):
    """Physical flux of the state at S = 0, Conserved order; v = 0 so F[transverse] = 0."""
    rho, u, p = W
    E = p / (GAMMA - 1) + rho * u * u / 2
    return (rho * u, rho * u * u + p, D(0), u * (E + p))


def c17(x):
    """17 significant digits: round-trips to the nearest double."""
    return "0.0" if x == 0 else f"{x:.16e}"


def solve(L_str, R_str):
    L = tuple(as_double(s) for s in L_str)
    R = tuple(as_double(s) for s in R_str)
    p, u = star_state(L, R)
    rho_sL, rho_sR = star_density(p, L[0], L[2]), star_density(p, R[0], R[2])
    F = godunov_flux(sample(L, R, p, u, D(0)))
    return p, u, rho_sL, rho_sR, F


def print_cpp():
    print("    constexpr RiemannReference cases[] = {")
    for name, L_str, R_str in CASES:
        p, u, rho_sL, rho_sR, F = solve(L_str, R_str)
        lit = lambda s: s if "." in s else s + ".0"
        print(f'        {{"{name}",')
        print(f"         {{{lit(L_str[0])}, {lit(L_str[1])}, 0.0, {lit(L_str[2])}}}, "
              f"{{{lit(R_str[0])}, {lit(R_str[1])}, 0.0, {lit(R_str[2])}}},")
        print(f"         {c17(p)}, {c17(u)},")
        print(f"         {c17(rho_sL)}, {c17(rho_sR)},")
        print(f"         {{{c17(F[0])}, {c17(F[1])}, {c17(F[2])}, {c17(F[3])}}}}},")
    print("    };")
    p, u, *_ = solve(*NEAR_VACUUM)
    print(f"    constexpr double nearVacuumPStar = {c17(p)};")
    print(f"    constexpr double nearVacuumUStar = {c17(u)};")


def print_table():
    print(f"{'case':40s} {'p*':>14s} {'u*':>14s} {'rho*L':>14s} {'rho*R':>14s}")
    for name, L_str, R_str in CASES:
        p, u, rho_sL, rho_sR, _ = solve(L_str, R_str)
        print(f"{name:40s} {float(p):14.6g} {float(u):14.6g} {float(rho_sL):14.6g} {float(rho_sR):14.6g}")
    p, u, *_ = solve(*NEAR_VACUUM)
    print(f"{'near vacuum':40s} {float(p):14.6g} {float(u):14.6g}")


if __name__ == "__main__":
    print_table() if "--table" in sys.argv[1:] else print_cpp()
