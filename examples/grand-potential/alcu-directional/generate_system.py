"""
Generate system.json for the Al-Cu eutectic directional solidification example
with AMMBER_python (TemperatureDependentQuadraticSystem).

Thermodynamics: LIQUID, FCC_A1 (alpha-Al) and AL2CU (theta) from an Al-Cu TDB,
fitted as quadratic free energies with every parameter linear in temperature
(A + A1 T, B + B1 T, C + C1 T, c_ref + c_ref_1 T). At each fit temperature the
FCC_A1/AL2CU common tangent at the eutectic composition sets the tangent plane
(metastable above T_e): the solids are fitted near their tangent compositions
and the liquid near the eutectic liquid composition. Keeping the same tangent at
every temperature keeps the coefficients close to linear in T.

Kinetics and interfaces (D, Q, sigma, mu_int, mu_int_Q, l_int, Vm) are set
below; sigma and mu_int are placeholders.

Needs AMMBER_python with TemperatureDependentQuadraticSystem (branch
temperature-dependent-systems until it is released), and an Al-Cu TDB, e.g.
AMMBER_python's test/databases/AlCu.TDB.

Usage: python generate_system.py --tdb /path/to/AlCu.TDB [--dT 10 5 0] [--out system.json]
"""

import argparse
import json

import numpy as np
from pycalphad import Database
from scipy.optimize import brentq

from ammber.Systems import (
    IsothermalDiscreteSystem,
    IsothermalQuadraticSystem,
    TemperatureDependentQuadraticSystem,
)

PHASES = ["LIQUID", "FCC_A1", "AL2CU"]
N_GRID = 2000            # site-fraction grid divisions (spacing 5e-4 in x_Cu)
XDIST = {"FCC_A1": 0.01, "LIQUID": 0.03, "AL2CU": 0.01}  # fit radius per phase
X_BETWEEN_SOLIDS = 0.2   # a composition between the solids

# Phase-field parameters (SI units)
VM = 9.5e-6              # m^3/mol, Vegard average of Al and Cu at the eutectic
L_INT = 2.5e-8           # m, interface width
D_LIQUID = 2.0e-9        # m^2/s
D_SOLID = 1.0e-15        # m^2/s (effectively frozen)
SIGMA_SL = 0.16          # J/m^2, solid-liquid (placeholder)
SIGMA_SS = 0.30          # J/m^2, alpha-theta (placeholder)
MU_INT = 1.0e-8          # m^4/(J s), interface mobility (placeholder)
DIMENSIONS = {"length_scale": 1e-8, "time_scale": 1e-6, "energy_density_scale": 1e9}


def sample(db, T):
    system = IsothermalDiscreteSystem()
    system.fromTDB(db, ["CU"], "AL", T, phase_list=PHASES, n=N_GRID)
    return system


def solid_tangent(system):
    """Equilibrium of FCC_A1 and AL2CU alone: their common tangent."""
    solids = IsothermalDiscreteSystem(["CU"], "AL")
    solids.phases = {name: system.phases[name] for name in ("FCC_A1", "AL2CU")}
    return solids.get_equilibrium([X_BETWEEN_SOLIDS])


def liquid_margin(db, T):
    """Lowest G_liquid - (FCC_A1/AL2CU tangent) and where it is; zero at T_e."""
    system = sample(db, T)
    slope, intercept = solid_tangent(system).get_tangent_plane()
    liquid = system.phases["LIQUID"]
    excess = liquid.Gdata - (liquid.xdata @ slope + intercept)
    return float(excess.min()), float(liquid.xdata[np.argmin(excess), 0])


def source(name):
    """Sampled phase name of an equilibrium label (FCC_A1_0 -> FCC_A1)."""
    return next(p for p in PHASES if name == p or name.startswith(p + "_"))


def fit_isotherm(db, T, x_liquid):
    system = sample(db, T)
    equilibrium = solid_tangent(system)
    data = IsothermalDiscreteSystem(["CU"], "AL")
    for name, comp, _ in equilibrium:
        data.phases[name] = system.phases[source(name)].mask_near_xpoint(comp, xdist=XDIST[source(name)])
    data.phases["LIQUID"] = system.phases["LIQUID"].mask_near_xpoint([x_liquid], xdist=XDIST["LIQUID"])
    return IsothermalQuadraticSystem().from_discrete(data, equilibrium=equilibrium), equilibrium


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--tdb", required=True, help="Al-Cu TDB, e.g. AMMBER_python/test/databases/AlCu.TDB")
    parser.add_argument("--dT", type=float, nargs="+", default=[10.0, 5.0, 0.0],
                        help="fit temperatures as undercoolings below T_e (K)")
    parser.add_argument("--out", default="system.json")
    args = parser.parse_args()
    db = Database(args.tdb)

    Te = brentq(lambda T: liquid_margin(db, T)[0], 800.0, 840.0, xtol=1e-3)
    x_liquid = liquid_margin(db, Te)[1]
    print(f"T_e = {Te:.2f} K, eutectic liquid x_Cu = {x_liquid:.4f}")

    temperatures = sorted(Te - dT for dT in args.dT)
    fits = [fit_isotherm(db, T, x_liquid) for T in temperatures]
    system = TemperatureDependentQuadraticSystem.from_isothermal([fit for fit, _ in fits])
    c0 = {name: [float(comp[0])] for name, comp, _ in fits[-1][1]}  # solids at the T_e tangent
    c0["LIQUID"] = [x_liquid]
    for name, phase in system.phases.items():
        lo, hi = phase.get_A(temperatures[0])[0, 0], phase.get_A(temperatures[-1])[0, 0]
        print(f"{name}: A {lo:.4g} -> {hi:.4g} J/mol over {temperatures[0]:.1f}-{temperatures[-1]:.1f} K, "
              f"c_ref {phase.get_c_ref(temperatures[-1])[0]:.4f} at T_e, residuals "
              + ", ".join(f"{k} {v:.3g}" for k, v in phase.fit_residuals.items()))
        if not (phase.is_positive_definite(temperatures[0]) and phase.is_positive_definite(Te + 10.0)):
            raise RuntimeError(f"{name}: A(T) is not positive definite over the fit range")

    order = ["LIQUID"] + [n for n in system.phases if n != "LIQUID"]
    out = {"dimensions": DIMENSIONS}
    system.add_to_dict(out)
    out["phase_order"] = order
    out["phases"] = {name: out["phases"][name] for name in order}
    for name, entry in out["phases"].items():
        entry["c0"] = c0[name]
        entry["D"] = [[D_LIQUID if name == "LIQUID" else D_SOLID]]
        entry["Q"] = [[0.0]]  # no Arrhenius temperature dependence of D
    n = len(order)
    out["Vm"] = VM
    out["l_int"] = L_INT
    out["sigma"] = [[0.0 if i == j else (SIGMA_SL if "LIQUID" in (a, b) else SIGMA_SS)
                     for j, b in enumerate(order)] for i, a in enumerate(order)]
    out["mu_int"] = [[MU_INT] * n for _ in range(n)]
    out["mu_int_Q"] = [[0.0] * n for _ in range(n)]
    out["order_parameters"] = order
    out["notes"] = {
        "source": f"generate_system.py: AMMBER_python TemperatureDependentQuadraticSystem fitted at "
                  f"{', '.join(f'{T:.2f}' for T in temperatures)} K; T_e = {Te:.2f} K",
        "energies": "J/mol of atoms; parameter(T) = value + value_1 * T with T in K",
        "c0": "liquid at the eutectic composition, solids at the FCC_A1/AL2CU tangent at T_e",
        "sigma, mu_int": "placeholders: solid-liquid 0.16 J/m^2, alpha-theta 0.3 J/m^2, mobility 1e-8 m^4/(J s)",
        "Q, mu_int_Q": "activation energies (J/mol); 0: no temperature dependence",
    }
    with open(args.out, "w") as f:
        json.dump(out, f, indent=2)
        f.write("\n")
    print(f"Saved {args.out}: phases {order}")


if __name__ == "__main__":
    main()
