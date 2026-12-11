# Solute trapping test for the anti-trapping current

A planar alpha-Al (FCC_A1) front grows isothermally at 815 K into supersaturated
Al-Cu liquid (x_Cu = 0.10; the FCC/liquid equilibrium is 0.0276/0.1821), in a strip
four cells wide. The solid barely diffuses (D = 1e-15 m^2/s), so the composition
each slice of solid takes as the front passes stays frozen behind it.

With a diffuse interface, the solid traps solute: it forms richer in Cu than local
equilibrium with the liquid at the front allows, by an amount proportional to the
interface Peclet number V l_int / D_L. The anti-trapping current
(`"antitrapping"` in `system.json`, see the main README) removes this error to first
order.

## Files

- `system.json`: LIQUID and FCC_A1_0 from the Al-Cu system of the
  `alcu-directional` example (AMMBER_python fit, parameters linear in T), with
  anti-trapping on. sigma = 1 J/m^2 keeps the well barrier (6 sigma / l_int) above
  the liquid's driving force for FCC (737 J/mol), so the bulk liquid stays stable;
  a flat front has no capillarity.
- `parameters.prm`: 12.5 nm x 1.2 um, 3.125 nm cells (8 across l_int = 25 nm),
  80,000 steps (20 us).
- `custom_pde.h`, `main.cc`: uniform temperature, FCC seed below y = 0.2 um.
- `analyze.py`: the trapping measurement.

## Running

```bash
cmake . -DAMMBER_DIR=$AMMBER_DIR/lib/cmake/AMMBER
make
mpirun -n 4 ./main -i parameters.prm
python analyze.py .
```

Each run takes a few minutes on 4 MPI processes. To compare, run copies with the
`"antitrapping"` key removed, and with `l_int` = 50 nm (then use `x size = 25e-9`,
`y subdivisions = 48` and the same 80,000 steps).

## Measurement (`analyze.py`)

For each output, the front is where eta_FCC = 0.5. The liquid's chemical potential
is extrapolated to the front with a quadratic through 1.5-4.5 l_int ahead of it,
which gives the solid composition of local equilibrium, c_s(mu_ext). The composition
the solid actually took at that position is read from the last output. The trapping
error is

    E = (c_frozen - c_s(mu_ext)) / (c_L(mu_ext) - c_s(mu_ext)),

0 for local equilibrium and 1 for complete trapping. Extrapolate with a quadratic,
not a line: mu decays over D/V = l_int / Pe ahead of the front, and a line through
it misses the front value by O(Pe), which here is about 0.12 Pe in E.

## Results

![Trapping error against the interface Peclet number](trapping.png)

| l_int | cells across l_int | anti-trapping | E / Pe (median) | total Cu change |
|---|---|---|---|---|
| 25 nm | 8 | off | +0.233 | +0.32% |
| 25 nm | 8 | on | -0.012 | +0.29% |
| 50 nm | 8 | off | +0.231 | +0.71% |
| 50 nm | 8 | on | -0.015 | +0.68% |
| 25 nm | 16 | off | +0.228 | +0.43% |
| 25 nm | 16 | on | -0.011 | +0.43% |

- Without anti-trapping, E grows linearly with Pe, with the same slope at both
  interface widths and both resolutions: it is the thin-interface error.
- With anti-trapping, the first-order error is gone: E is within 0.002 of zero for
  Pe < 0.15 and grows as Pe^2 above.
- The anti-trapping current does not change the total Cu, which drifts by the same
  amount with and without it.
