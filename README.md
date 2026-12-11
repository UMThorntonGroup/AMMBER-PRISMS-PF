# What is AMMBER?

The AI-assisted Microstructure Model BuildER (AMMBER) is an ongoing project at the University of Michigan.

AMMBER-PRISMS-PF is a phase-field simulation code.

Phase-field models, which incorporate thermodynamic and kinetic data from atomistic calculations and experiments, have become a key computational tool for understanding microstructural evolution and providing a path to control and optimize morphologies and topologies of structures from nanoscale to microscales. However, due to the complexity of interactions between multiple species, these models are difficult to parameterize. In this project, we developed algorithms and software that automate and optimize the selection of thermodynamic and kinetic parameters for phase-field simulations of microstructure evolution in multicomponent systems.

The framework consists of two modules:

- [AMMBER_python](https://github.com/UMThorntonGroup/AMMBER_python) - Extract phase-field usable free energies from general data sources
- [AMMBER-PRISMS-PF](https://github.com/UMThorntonGroup/AMMBER-PRISMS-PF) - Simple, flexible interface for multi-component, multi-phase-field models

## AMMBER-PRISMS-PF

Features:

- Open-source
- Multi-component
- Multi-phase
- Simple, flexible input file
- Automatic parameter selection
- High-performance code
- Adaptive mesh refinement (AMR)

## Quick Start Guide

### Install

AMMBER-PRISMS-PF can be installed on Linux and MacOS.

#### Install [PRISMS-PF](https://github.com/prisms-center/phaseField)

For more information on installing PRISMS-PF and its dependencies, see the [PRISMS-PF Manual](https://prisms-center.github.io/phaseField/doxygen/).

#### Install AMMBER-PRISMS-PF

First, set an installation path.

```bash
# In your .bashrc or .profile file
export AMMBER_DIR='/path/to/where/to/install'
```

In the terminal, clone this repository, navigate inside, and install with cmake.

```bash
git clone https://github.com/UMThorntonGroup/AMMBER-PRISMS-PF.git
cd AMMBER-PRISMS-PF
cmake -B build
cmake --install build --prefix=$AMMBER_DIR
```

#### Recommended: Install [AMMBER_python](https://github.com/UMThorntonGroup/AMMBER_python)

```bash
pip install ammber
```

### Running an application

Each application in this suite has a more detailed README, explaining how to use each model. PRISMS-PF also has [documentation](https://prisms-center.github.io/phaseField/doxygen/) explaining the requirements of an app. To run an application without any modifications, you just need to navigate to the application directory and compile first. For example,

```bash
cd examples/grand-potential/paraboloid
cmake -B release -DCMAKE_BUILD_TYPE=Release
cmake --build release
```

Next, you can run the simulation in parallel using,

```bash
mpirun -n <nprocs> release/main
```

(nprocs=8 for most desktops) or just `./main` for serial.

### Anti-trapping current

For solidification with solid diffusivities much smaller than the liquid's, a
diffuse interface traps solute: the solid forms with a composition that depends on
the interface width and velocity. The quadratic grand-potential model can add an
anti-trapping current that removes this error to first order in the interface
Peclet number V l_int / D_L. Turn it on in `system.json` by naming the liquid phase:

```json
"antitrapping": {"liquid_phase": "LIQUID", "coefficient": 1.0}
```

`coefficient` is optional (default 1). Each solid order parameter alpha contributes

    J_at = k (l_int / 4) (c_L - c_alpha) (d eta_alpha / dt) n_alpha w,   n_alpha = -grad eta_alpha / |grad eta_alpha|,

to the solute flux, with `w = eta_L / sum(eta^2)`. At a solid-liquid interface `w`
is `h_L / eta_L`; it vanishes where there is no liquid, so solid-solid interfaces are
unaffected. With the model's interpolation `h = eta^2 / sum(eta^2)` and the
equilibrium profile, `k = 1` makes the chemical potential continuous across the
interface (`tools/antitrapping_coefficient.py`; Karma's form without `w` does not).
The current is a flux divergence, so it conserves solute like diffusion does.
`examples/grand-potential/antitrapping-1d` measures the trapping with and without it.

### Visualization

Output of the fields is in standard vtk
format (parallel:_.pvtu, serial:_.vtu files) which can be visualized with the
following open source applications:

1. [VisIt](https://visit-dav.github.io/visit-website/)
2. [Paraview](http://www.paraview.org/download/)

## License

GNU Lesser General Public License (LGPL). Please see [LICENSE](LICENSE) for details.

## Acknowledgement

This project is made possible by funding from the National Science Foundation (NSF) [Award No. OAC-2209423](https://www.nsf.gov/awardsearch/show-award/?AWD_ID=2209423)

## Links

[AMMBER-PRISMS-PF Repository](https://github.com/UMThorntonGroup/AMMBER-PRISMS-PF)

[AMMBER_python Repository](https://github.com/UMThorntonGroup/AMMBER_python)

[PRISMS-PF Homepage](https://prisms-center.github.io/phaseField/)

[PRISMS-PF Repository](https://github.com/prisms-center/phaseField)

[PRISMS-PF Discussions](https://github.com/prisms-center/phaseField/discussions)
