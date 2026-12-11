"""
Thin-interface check of the anti-trapping current in the quadratic
grand-potential model (include/ammber/core/quadratic_equations.h).

One-sided growth (D_solid = 0) of a flat solid interface at velocity V, to first
order in the Peclet number. In the frame of the interface, xi < 0 is solid and
xi > 0 liquid; lengths are in units of l_int. The equilibrium profile is

    eta_s = 1/2 (1 - tanh(2 xi)),   |d eta_s / d xi| = 4 eta_s eta_L,   eta_L = 1 - eta_s,

composition and mobility are interpolated with h = eta^2 / sum(eta^2) and
q = h_L, and the anti-trapping current is

    J_at = k (l_int / 4) (c_L - c_s) (d eta_s / dt) n_s w,

with n_s the unit normal out of the solid and w a weight. Integrating the
solute balance from the solid side gives the inner chemical-potential slope

    mu' = g (1 - R),   R = J_at / (V (c_L - c_s) q),

where g is the outer slope in the liquid. The chemical-potential jump between
the outer solutions extrapolated to xi = 0 (solid: mu' = 0, liquid: mu' = g) is

    jump / g = int_{-inf}^0 (1 - R) d xi - int_0^inf R d xi,

which is finite only if R -> 1 in the solid, and vanishes if, in addition, R is
antisymmetric about the interface (R(xi) + R(-xi) = 1). Karma's model has
R = (1 + phi)/2 for a = 1/(2 sqrt 2). Here:

- w = 1 (Karma's form as is): R = k eta_s (eta_s^2 + eta_L^2) / eta_L, which
  diverges in the solid; no k removes the jump.
- w = eta_L / sum(eta^2) (= h_L / eta_L at a two-phase interface, and 0 where
  there is no liquid): R = k eta_s, so the jump vanishes for k = 1.

The interface-stretching and surface-diffusion corrections, int (h_s - theta)
and int (q - theta_L), vanish because h and q are antisymmetric.

Usage: python tools/antitrapping_coefficient.py
"""

import numpy as np
from scipy.optimize import brentq

xi = np.linspace(-6.0, 6.0, 240001)
dxi = xi[1] - xi[0]
eta_s = 0.5 * (1.0 - np.tanh(2.0 * xi))
eta_l = 1.0 - eta_s
sum_sq = eta_s**2 + eta_l**2
h_s = eta_s**2 / sum_sq
q = eta_l**2 / sum_sq                  # mobility: h_L D chi_L
slope = 4.0 * eta_s * eta_l            # (l_int / 4)|d eta / d xi| = eta_s eta_L, times 4 for l_int = 1
solid = xi < 0.0


def jump(R):
    """Chemical-potential jump divided by the outer liquid slope g."""
    return np.trapezoid(np.where(solid, 1.0 - R, -R), dx=dxi)


def R_of(weight, k):
    return k * 0.25 * slope * weight / q


weights = {
    "1 (Karma's form)": np.ones_like(xi),
    "h_L / (h_s + h_L)": q / (h_s + q),
    "eta_L / sum(eta^2)": eta_l / sum_sq,
}
for name, weight in weights.items():
    R = R_of(weight, 1.0)
    print(f"w = {name:20s} R at xi = -3, -1.5: {R[np.searchsorted(xi, -3.0)]:.4g}, "
          f"{R[np.searchsorted(xi, -1.5)]:.4g};  jump/g at k = 1: {jump(R):+.3e}")

weight = weights["eta_L / sum(eta^2)"]
k = brentq(lambda k: jump(R_of(weight, k)), 0.5, 2.0)
print(f"\nk that removes the jump for w = eta_L / sum(eta^2): {k:.6f}")
print(f"R = k eta_s: max |R - eta_s| = {np.max(np.abs(R_of(weight, 1.0) - eta_s)):.1e}")
print(f"int (h_s - theta_s) = {np.trapezoid(h_s - solid, dx=dxi):+.1e}, "
      f"int (q - theta_L) = {np.trapezoid(q - (~solid), dx=dxi):+.1e}")
