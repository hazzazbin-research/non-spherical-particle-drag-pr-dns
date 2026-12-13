# eqsphere.py — equivalent-sphericity terminal-settling-velocity tool
#
# Predicts the terminal settling velocity (TSV) of a non-spherical particle in
# Newtonian, power-law, or Herschel-Bulkley (yield-power-law) fluids.
#
# Method (Paper 3):
#   1. characterise the particle by (d_eq, psi, AR, r_theta)
#   2. map it to the appropriate equivalent sphericity:
#          f_s = psi^(-p1) * r(theta)^p2
#   3. solve the terminal force balance for V (bisection)
#
# Usage:
#   python eqsphere.py --d 0.01 --rhop 2500 --psi 0.886 --r 0.542 \
#                      --rho 1250 --mu 0.5
#   python eqsphere.py --d 0.01 --rhop 2500 --psi 0.65 --r 2.237 \
#                      --rho 1000 --k 0.0585 --n 0.579 --tauy 0.0652
#
# Parameters (calibrated on 292 verified PR-DNS solutions, dataset_v5_transient_re1000):
P1 = 0.979    # Eq. (10) sphericity exponent
P2 = 0.384    # Eq. (10) projected-area-ratio exponent

# Reynolds-blended Eq. (11) parameters:
P1_EQ11 = 0.911
P2_EQ11 = 0.277
C1_EQ11 = 2.635
RE0_EQ11 = 81.0

import argparse, math

G = 9.81

# --- Paper 2 spherical backbone (power-law, one continuous fit) ---
_CX = [0.6345466897393781, 0.952168038615735, 0.7855491150896879,
       -0.5927599881576491, -1.1621573668116028, 1.0718327051888683]
_CY = [-0.1509608671512824, -0.6656934160607421, -0.14665856374413924,
       0.4372431089037189, 0.26966283773355726, 0.10580004858085368]
_CZ = [-1.3502502523208662, 0.8746614247103858, 1.2777860935038057,
       -0.6216964336196313, -0.2737873925538606, 0.7870348809305134]

# --- Herschel-Bulkley yield-excess knots (n, A0, Ainf, Bc) ---
_KNOTS = [(0.60, 2.19394, 1.13853, 1.76623),
          (0.80, 2.44854, 1.06553, 2.67768),
          (1.00, 3.08493, 1.13329, 2.53055),
          (1.20, 2.62748, 0.82633, 1.90197),
          (1.55, 2.23672, 1.25417, 43.03400),
          (1.97, 3.79018, 3.15494, 70.02979)]


def _cd_sphere(Re, n):
    """Spherical-porosity backbone value at generalized Reynolds number Re."""
    x = sum(c * (n - 1.0) ** i for i, c in enumerate(_CX[::-1]))
    y = sum(c * (n - 1.0) ** i for i, c in enumerate(_CY[::-1]))
    z = sum(c * (n - 1.0) ** i for i, c in enumerate(_CZ[::-1]))
    return 24.0 / Re * (x + y * Re ** z)


def _interp(n, idx):
    ns = [k[0] for k in _KNOTS]
    if n <= ns[0]:
        return _KNOTS[0][idx]
    if n >= ns[-1]:
        return _KNOTS[-1][idx]
    for i in range(len(ns) - 1):
        if ns[i] <= n <= ns[i + 1]:
            w = (n - ns[i]) / (ns[i + 1] - ns[i])
            return (1 - w) * _KNOTS[i][idx] + w * _KNOTS[i + 1][idx]
    return _KNOTS[-1][idx]


def cd_sphere_fluid(Re_pg, Bi, n):
    """Validated spherical drag coefficient for power-law / Herschel-Bulkley fluids.

    Re_pg : generalized Reynolds number (Re at the zero-shear end; = Re for Newtonian/PL)
    Bi    : Bingham number
    n     : flow index
    """
    Re = Re_pg * (1.0 + Bi)
    nb = min(max(n, 0.2), 1.8)
    bb = _cd_sphere(Re, nb) if Re <= 1000.0 else _cd_sphere(1000.0, nb) * (Re / 1000.0) ** (-0.25)
    A0, Ai, Bc = _interp(n, 1), _interp(n, 2), _interp(n, 3)
    excess = Bi * (Ai + (A0 - Ai) / (1.0 + Bi / Bc)) * 24.0 / Re
    return max(bb + excess, 1e-4)


def shape_factor(psi, r_theta):
    return (psi ** (-P1)) * (r_theta ** P2)


def predict_tsv(d_eq, rho_p, psi, r_theta, rho_f, k=None, n=1.0, tau_y=0.0, mu=None,
                vmax=50.0, iters=200):
    """Return the terminal settling velocity [m/s].

    d_eq   : volume-equivalent diameter [m]
    rho_p  : particle density [kg/m^3]
    psi    : Wadell sphericity
    r_theta: orientation-resolved projected-area ratio A_p(theta)/A_ref
    rho_f  : fluid density [kg/m^3]
    k      : consistency index [Pa s^n] (use mu for Newtonian: pass k=mu, n=1)
    n      : flow index (1 for Newtonian/Bingham)
    tau_y  : yield stress [Pa]
    mu     : dynamic viscosity [Pa s] for a Newtonian fluid (optional convenience)
    """
    if mu is not None and k is None:
        k, n, tau_y = mu, 1.0, 0.0
    if k is None:
        raise ValueError("provide k (consistency index) or mu (Newtonian viscosity)")
    Vp = math.pi * d_eq ** 3 / 6.0
    A_ref = math.pi * d_eq ** 2 / 4.0
    W = (rho_p - rho_f) * G * Vp
    fs = shape_factor(psi, r_theta)

    def residual(V):
        Re_pg = rho_f * V * V / (tau_y + k * (V / d_eq) ** n)
        Bi = (tau_y * d_eq ** n / (k * V ** n)) if (tau_y > 0 and V > 0) else 0.0
        cd = cd_sphere_fluid(Re_pg, Bi, n) * fs
        return cd * 0.5 * rho_f * V * V * A_ref - W

    # Robust bracket scan: with a yield stress the drag curve can be
    # non-monotonic as V -> 0, so search a log grid for the physical bracket
    # (drag falls below the immersed weight) before bisecting.
    grid = [1e-7 * (10 ** (k / 20.0)) for k in range(0, 20 * 9 + 1)]  # 1e-7 .. ~100 m/s
    prev = None
    lo = hi = None
    for vs in grid:
        if vs > vmax:
            break
        rv = residual(vs)
        if prev is not None and prev < 0 <= rv:
            lo, hi = prev_v, vs
            break
        prev, prev_v = rv, vs
    if lo is None:
        # fall back: no crossing found within the grid
        if residual(1e-9) <= 0 and residual(vmax) >= 0:
            lo, hi = 1e-9, vmax
        else:
            return None
    for _ in range(iters):
        mid = math.sqrt(lo * hi)
        if mid <= 0:
            break
        if residual(mid) < 0:
            lo = mid
        else:
            hi = mid
        if hi / lo < 1.0001:
            break
    return math.sqrt(lo * hi)


def main():
    ap = argparse.ArgumentParser(description="Equivalent-sphericity TSV predictor (Paper 3)")
    ap.add_argument("--d", type=float, required=True, help="volume-equivalent diameter [m]")
    ap.add_argument("--rhop", type=float, required=True, help="particle density [kg/m^3]")
    ap.add_argument("--psi", type=float, required=True, help="Wadell sphericity")
    ap.add_argument("--r", type=float, required=True, help="projected-area ratio A_p(theta)/A_ref")
    ap.add_argument("--rho", type=float, required=True, help="fluid density [kg/m^3]")
    ap.add_argument("--k", type=float, default=None, help="consistency index [Pa s^n]")
    ap.add_argument("--n", type=float, default=1.0, help="flow index (default 1)")
    ap.add_argument("--tauy", type=float, default=0.0, help="yield stress [Pa] (default 0)")
    ap.add_argument("--mu", type=float, default=None, help="Newtonian viscosity [Pa s]")
    a = ap.parse_args()
    V = predict_tsv(a.d, a.rhop, a.psi, a.r, a.rho, k=a.k, n=a.n, tau_y=a.tauy, mu=a.mu)
    if V is None:
        print("no settling solution for the given parameters")
    else:
        Re_pg = a.rho * V * V / (a.tauy + (a.k if a.k else a.mu) * (V / a.d) ** a.n)
        print(f"V_t = {V:.6g} m/s   (V = {V*1000:.3f} mm/s, Re_pg = {Re_pg:.3g})")


if __name__ == "__main__":
    main()
