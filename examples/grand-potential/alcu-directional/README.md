# Al-Cu eutectic directional solidification

Lamellar eutectic growth, LIQUID -> alpha-Al (FCC_A1) + theta (Al2Cu), in a
moving temperature gradient, with the grand-potential model and
`TemperatureDependentQuadraticSystem`: every phase's quadratic free energy has
parameters linear in temperature, evaluated at the local temperature.

## Files

- `generate_system.py`: builds `system.json` from an Al-Cu TDB with
  [AMMBER_python](https://github.com/UMThorntonGroup/AMMBER_python)
  (`TemperatureDependentQuadraticSystem`, branch `temperature-dependent-systems`
  until it is released).
- `system.json`: the generated system (from AMMBER_python's
  `test/databases/AlCu.TDB`).
- `custom_pde.h`: temperature field and lamellar initial condition.
- `main.cc`: reads `system.json`, nondimensionalizes, picks the time step.
- `parameters.prm`: domain, mesh, temperature field and seed.

## Thermodynamics (`generate_system.py`)

```bash
python generate_system.py --tdb /path/to/AMMBER_python/test/databases/AlCu.TDB
```

1. Finds the eutectic temperature, where the liquid touches the FCC_A1/AL2CU
   common tangent: T_e = 818.99 K, eutectic liquid x_Cu = 0.177, alpha 0.026,
   theta 0.3257.
2. At T_e - 10, T_e - 5 and T_e (`--dT`), samples the three phases on a
   site-fraction grid and fits quadratics against the FCC_A1/AL2CU tangent: the
   solids near their tangent compositions, the liquid near the eutectic
   composition. Using the same tangent at every temperature keeps the
   coefficients close to linear in T (largest deviation from the lines:
   B 0.24 J/mol, C 7 J/mol).
3. Fits each parameter as a line in T and writes `system.json`, adding the
   phase-field parameters set at the top of the script: `Vm`, `l_int`, `D`,
   and the activation energies `Q` and `mu_int_Q` (all 0, so D and the
   interface mobility do not depend on T). The interface energies
   (solid-liquid 0.16 J/m^2, alpha-theta 0.3 J/m^2) and mobility
   (1e-8 m^4/(J s)) are placeholders.

A linear-in-T fit is accurate near the fit temperatures; the default range
covers the temperatures in the domain (within a few K of T_e).

## Temperature and initial condition (`custom_pde.h`)

The frozen-temperature approximation along y:

    T(y, t) = interface_temperature + temperature_gradient * (y - y_front - pulling_velocity * t)

with y_front the initial top of the seed. The seed is a lamellar array along
the bottom, each period mirror-symmetric (| alpha/2 | theta | alpha/2 |) with
the lever-rule widths for the liquid's composition (theta fraction 0.504);
the liquid above has the eutectic composition. With zero-flux boundaries and
an x size of a whole number of spacings, the side walls are symmetry planes of
an infinite array.

Defaults (`parameters.prm`): one spacing of 0.2 um wide, 1.2 um tall, seed
0.2 um, front at 817 K (2 K undercooling), gradient 1e7 K/m, pulling velocity
2.5 mm/s. The spacing and velocity are a small, fast pair (spacing^2 x
velocity of order 1e-16 m^3/s, as for Jackson-Hunt growth of Al-Al2Cu), so a
run takes minutes. The mesh has four elements across the interface width
(25 nm).

## Running

```bash
cmake . -DAMMBER_DIR=/path/to/ammber-install/lib/cmake/AMMBER
make
mpirun -n 4 ./main -i parameters.prm
```

The time step comes from `stability_factor` (6.5e-10 s with the defaults);
the default 400,000 steps (2.6e-4 s, the isotherms move 0.65 um) took about
15 minutes on 4 MPI processes.

## What the default run shows

- The seed's lamellae grow together for about 50 us, but theta widens and
  covers the alpha lamellae; the front then nearly stops under the theta cap.
- At about 110 us single-phase theta grows rapidly (about 0.3 um in 15 us,
  faster than the pulling velocity), then follows the isotherms at the pulling
  velocity (2.52 mm/s measured), about 0.6 K above the 817 K isotherm.
- The total Cu content rises by 36% over the run, most of it during that
  rapid growth. Theta (x_Cu = 0.33) cannot grow that fast from a liquid at
  x_Cu = 0.18 while conserving Cu, so the burst is a conservation error, not
  physics. The same, slower drift appears in an isothermal run.
- With a gentler gradient (5e5 K/m) the front cannot keep up: it settles at
  about 1.8e-4 m/s at 2 K undercooling, and theta overgrows alpha in the same
  way, as expected when the spacing is far below the one the actual growth
  rate selects.

So the example runs and tracks the moving temperature field, but it does not
yet show steady coupled eutectic growth, and solute conservation has to be
fixed before its results mean anything quantitatively.

## Notes

- The temperature changes in time wherever the pulling velocity and gradient
  are nonzero; the chemical-potential equation includes the resulting
  dc/dT dT/dt term.
- The total Cu content (integral of `c_CU`) is not conserved: it rises by
  about 0.6% in the first few hundred steps as the initial interfaces relax,
  then by about 0.02% per 1000 steps while the interfaces move slowly, and much
  faster when they move fast (above). The slow drift is the same in an
  isothermal run, so it does not come from the temperature field.
- The sigma and mu_int values are placeholders; sigma_alpha-theta (0.3 J/m^2)
  is close to twice the solid-liquid value (0.16 J/m^2), which makes the
  triple-junction grooves shallow.
