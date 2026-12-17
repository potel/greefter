# greefter

Green's Function Transfer (GFT) code for inclusive one-nucleon transfer reactions
of the type a(=x+b) + A → b + (x+A)*, e.g. (d,p). It computes, as a function of
the energy of the detected fragment b:

- the non-elastic-breakup ("absorption") cross section, i.e. the population of the
  x+A system, decomposed in partial waves (transferred orbital angular momentum ℓ);
- the elastic-breakup cross section;
- the "direct" (bound + continuum) contribution;
- spin-parity (J^π) population distributions of x+A for statistical-decay codes
  (YAHFC `input.pop` format and TALYS format).

Optical potentials can be given in the input or taken from Koning–Delaroche;
the remnant term can be switched on/off.

Author: Gregory Potel (Universidad de Sevilla).

## Formalism

- G. Potel, F. M. Nunes, I. J. Thompson, Phys. Rev. C 92, 034611 (2015)
- G. Potel et al., Eur. Phys. J. A 53, 178 (2017) ("Toward a complete theory for predicting inclusive deuteron breakup away from stability")
- G. Potel, Varenna School lectures (GFT chapter)

## Build

Requires a C++14 compiler, [GSL](https://www.gnu.org/software/gsl/) and
[Armadillo](https://arma.sourceforge.net/).

```bash
# macOS:          brew install gsl armadillo
# Debian/Ubuntu:  sudo apt install libgsl-dev libarmadillo-dev
make                       # uses Homebrew prefix if available, else /usr
make PREFIX=/path/to/libs  # if GSL/Armadillo live elsewhere
```

## Run

```bash
./greefter <parameters file>
```

Example: ⁹⁵Mo(d,p) at E_d = 12.5 MeV (takes a few seconds):

```bash
cd examples/d_Mo95
mkdir -p results
../../greefter parameters.dat > log.txt
```

The input file `parameters.dat` is self-documented (numerical parameters, output
file names, a = x+b and target description, beam energy, energy grid of b, and
the potentials: 0 = a+A optical, 1 = b+A optical, 2 = x+A optical,
3 = x–b binding, ...). Reference output from this example is in
`examples/d_Mo95/reference/`:

| file | content |
|---|---|
| `cross_3.txt` (`fl_cross_dE`) | E_b, E_x, σ_NEB (mb/MeV) |
| `cross_eb_3.txt` (`fl_cross_eb`) | elastic breakup (mb/MeV) |
| `fl_cross_total.txt` | total |
| `yahfc-distribution.txt` | J^π population, YAHFC `input.pop` format |
| `spectral_function.txt` | spectral function |
| `log.txt` | standard output |

Note: elastic breakup prints `nan` for E_x < 0 (below the x+A threshold), where
it is not defined.

## Source files

| file | content |
|---|---|
| `greefter.cpp` | `main`, input reading, `GFT` driver, TALYS/YAHFC output |
| `greens.cpp` | Green's functions, Lagrange mesh, scattering/bound states, potentials |
| `capture.cpp` | neutron capture (not called from `main` in the current version) |
| `inelastic.cpp` | inelastic channels (not called from `main` in the current version) |
| `phonons.cpp` | particle–vibration coupling |
| `racah_algebra.cpp` | angular-momentum algebra |
| `cwfcomp.*`, `complex_functions.H` | Coulomb wave functions for complex arguments (Michel) |
| `structs.h`, `declarations.h`, `greefter.h`, `selfe.h` | data structures and prototypes |
