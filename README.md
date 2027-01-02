# engineeringkit

| | |
|:--|:-:|
| Package | [![PyPI version](https://badgen.net/pypi/v/engineeringkit)](https://pypi.org/project/engineeringkit/) [![Python versions](https://badgen.net/pypi/python/engineeringkit)](https://pypi.org/project/engineeringkit/) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23795071.svg)](https://doi.org/10.5281/zenodo.23795071) |
| Quality | [![License](https://img.shields.io/github/license/cpoli/engineeringkit)](https://github.com/cpoli/engineeringkit/blob/main/LICENSE) [![CI](https://github.com/cpoli/engineeringkit/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/cpoli/engineeringkit/actions/workflows/ci.yml) [![Coverage](https://badgen.net/badge/coverage/100%25/green)](#coverage) |
| Documentation | [![Docs](https://badgen.net/badge/docs/cpoli.github.io%2Fengineeringkit/blue)](https://cpoli.github.io/engineeringkit/) |
| Code style | [![Ruff](https://badgen.net/badge/code%20style/ruff/purple)](https://github.com/astral-sh/ruff) |
| Downloads | [![Downloads](https://static.pepy.tech/badge/engineeringkit)](https://pepy.tech/project/engineeringkit) [![Downloads/Month](https://static.pepy.tech/badge/engineeringkit/month)](https://pepy.tech/project/engineeringkit) |
| Community | [![GitHub Stars](https://img.shields.io/github/stars/cpoli/engineeringkit)](https://github.com/cpoli/engineeringkit) [![GitHub Forks](https://img.shields.io/github/forks/cpoli/engineeringkit)](https://github.com/cpoli/engineeringkit) [![Contributors](https://img.shields.io/github/contributors/cpoli/engineeringkit)](https://github.com/cpoli/engineeringkit/graphs/contributors) [![Last Commit](https://img.shields.io/github/last-commit/cpoli/engineeringkit/main)](https://github.com/cpoli/engineeringkit/commits/main) |
| Try it online | [![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/cpoli/engineeringkit/blob/main/notebooks/quickstart.ipynb) [![JupyterLite](https://jupyterlite.rtfd.io/en/latest/_static/badge.svg)](https://cpoli.github.io/engineeringkit/lite/lab/) |

**Engineering concepts made computable → inspectable → visualizable → understandable.**
engineeringkit is a Python toolkit for learning and teaching engineering:
structures and machines, thermodynamics, fluids and heat transfer,
aerodynamics, circuits, signals, control, communications, materials and
reliability. Every solver returns an inspectable result with `.summary()`
and `.plot()`, every public function takes and returns plain SI numbers,
and each domain's docs walk through the field's breakthroughs in historical
order, more than 300 of them in all, each linked to a gallery example that
reproduces it.

![Panel-method streamlines over a NACA 2412, two chaotic double pendulums released 0.001 rad apart, and the Van der Pol limit cycle computed with EngineeringKit](https://raw.githubusercontent.com/cpoli/engineeringkit/main/docs/source/_static/images/readme_hero.png)

- **For students:** solve a beam, tune a PID loop, read a friction factor
  off the Moody diagram, and draw an Otto cycle, in a few lines each.
- **For instructors:** 12 domains, one consistent API, over 300 gallery
  examples (each downloadable as a notebook or runnable in the browser),
  exercise sets with worked solutions, and cross-domain tutorials.
- **Honest about its limits:** every domain validates its inputs and has a
  model guide stating its assumptions;
  [Limitations](https://cpoli.github.io/engineeringkit/limitations.html) lists what
  is still open. This is teaching software, not a design or certification
  tool.

## Install

```bash
pip install engineeringkit   # Python 3.10+
```

The only runtime dependencies are NumPy, SciPy and Matplotlib. Then
`import engineeringkit as ek`. For development: `pip install -e ".[dev]"` (see
[CONTRIBUTING.md](CONTRIBUTING.md)).

## Quick start

```python
from scipy import signal
import engineeringkit as ek

# A 5 m steel beam with a 10 kN load at midspan
beam = ek.structural_engineering.SimplySupportedBeam(5.0, 200e9, 8e-6)
print(beam.solve_point_load(10_000).summary())  # max moment 12500 N m, deflection 16.3 mm

# Turbulent water in a 50 mm pipe
Re = ek.fluid_engineering.reynolds_number(998, 2, 0.05, 1.002e-3)
print(ek.fluid_engineering.colebrook_friction_factor(Re, 1e-4))  # 0.0185

# An Otto cycle with compression ratio 10
print(ek.thermodynamics.OttoCycle(10).summary())  # efficiency 0.602

# A PID loop around a second-order plant
plant = signal.TransferFunction([1], [1, 2, 1])
ek.control_systems.PID(3, 1, 0.2).simulate(plant).plot()
```

Numerical methods show their work the same way:

```python
import numpy as np
from engineeringkit.integrators import integrate_ode

result = integrate_ode(lambda t, y: -y, [1.0], np.linspace(0, 2, 101), "rk4")
print(result.summary())  # method, samples, evaluations, final_state
```

The [quickstart notebook](https://github.com/cpoli/engineeringkit/blob/main/notebooks/quickstart.ipynb)
tours six domains in a few minutes. Open it in Colab using the badge above,
or in the browser with JupyterLite.

## Subpackages

Domain subpackages, each with runnable examples linked below:

- [`engineeringkit.aerodynamics`](https://cpoli.github.io/engineeringkit/api/gallery/aerodynamics/) -- Airfoil and wing baselines, drag polars and compressible flow.

  ![Panel-method pressure distribution on a NACA 2412, lifting-line spanwise loading, and the oblique-shock theta-beta-Mach chart](https://raw.githubusercontent.com/cpoli/engineeringkit/main/docs/source/_static/images/readme_aerodynamics.png)

- [`engineeringkit.communications`](https://cpoli.github.io/engineeringkit/api/gallery/communications/) -- Modulation and pulse shaping, noise, capacity, detection, PCM, source and channel coding, fading and link budgets.

  ![A noisy 16-QAM constellation, a raised-cosine eye diagram, and bit error rate curves](https://raw.githubusercontent.com/cpoli/engineeringkit/main/docs/source/_static/images/readme_communications.png)

- [`engineeringkit.control_systems`](https://cpoli.github.io/engineeringkit/api/gallery/control_systems/) -- Classical stability, compensator design, PID with anti-windup, nonlinear loops, state feedback, LQR and estimation.

  ![PID step responses, a root locus, and a Nyquist plot](https://raw.githubusercontent.com/cpoli/engineeringkit/main/docs/source/_static/images/readme_control_systems.png)

- [`engineeringkit.electrical_engineering`](https://cpoli.github.io/engineeringkit/api/gallery/electrical_engineering/) -- DC and AC circuits, transients, electronics, machines and power systems.

  ![Series RLC step responses, a Smith chart, and induction motor torque-speed curves](https://raw.githubusercontent.com/cpoli/engineeringkit/main/docs/source/_static/images/readme_electrical_engineering.png)

- [`engineeringkit.fluid_engineering`](https://cpoli.github.io/engineeringkit/api/gallery/fluid_engineering/) -- Hydrostatics, flow measurement, momentum, pipe friction, drag, similarity, open channels, pumps and networks.

  ![The Moody diagram, pump operating points, and open-channel specific energy curves](https://raw.githubusercontent.com/cpoli/engineeringkit/main/docs/source/_static/images/readme_fluid_engineering.png)

- [`engineeringkit.heat_transfer`](https://cpoli.github.io/engineeringkit/api/gallery/heat_transfer/) -- Conduction, convection, radiation, fins and heat exchangers.

  ![Steady 2-D conduction in a plate, Planck blackbody spectra, and heat exchanger effectiveness-NTU curves](https://raw.githubusercontent.com/cpoli/engineeringkit/main/docs/source/_static/images/readme_heat_transfer.png)

- [`engineeringkit.materials`](https://cpoli.github.io/engineeringkit/api/gallery/materials/) -- Crystals and diffusion, elastic constants, hardness, yield criteria, composites and laminates, fatigue and notches, fracture, creep and dislocation plasticity.

  ![Ramberg-Osgood stress-strain curves, Tresca and von Mises yield surfaces, and Paris-law fatigue crack growth](https://raw.githubusercontent.com/cpoli/engineeringkit/main/docs/source/_static/images/readme_materials.png)

- [`engineeringkit.mechanical_engineering`](https://cpoli.github.io/engineeringkit/api/gallery/mechanical_engineering/) -- Rigid-body motion, Lagrange's equations, machine elements, mechanisms, cams and multi-degree-of-freedom vibration.

  ![Vibration transmissibility, normal modes of a five-mass chain, and a four-bar coupler curve](https://raw.githubusercontent.com/cpoli/engineeringkit/main/docs/source/_static/images/readme_mechanical_engineering.png)

- [`engineeringkit.reliability`](https://cpoli.github.io/engineeringkit/api/gallery/reliability/) -- Lifetimes and life data, accelerated testing, networks, structural reliability, FMEA, fault trees and maintenance.

  ![The bathtub hazard curve, a Weibull probability plot, and a Kaplan-Meier survival estimate](https://raw.githubusercontent.com/cpoli/engineeringkit/main/docs/source/_static/images/readme_reliability.png)

- [`engineeringkit.signal_processing`](https://cpoli.github.io/engineeringkit/api/gallery/signal_processing/) -- Sampling and rate conversion, the FFT and DCT, spectra and AR models, IIR and FIR design, adaptive filters.

  ![The Gibbs phenomenon, Butterworth, Chebyshev and elliptic low-pass filters, and an STFT spectrogram of a chirp](https://raw.githubusercontent.com/cpoli/engineeringkit/main/docs/source/_static/images/readme_signal_processing.png)

- [`engineeringkit.structural_engineering`](https://cpoli.github.io/engineeringkit/api/gallery/structural_engineering/) -- Members, sections, beams on any supports, columns, stress and strain at a point, pressure vessels, energy methods, trusses, frames, cables and arches.

  ![Pratt truss member forces, a two-span continuous beam's moment and deflection, and portal frame sway](https://raw.githubusercontent.com/cpoli/engineeringkit/main/docs/source/_static/images/readme_structural_engineering.png)

- [`engineeringkit.thermodynamics`](https://cpoli.github.io/engineeringkit/api/gallery/thermodynamics/) -- Ideal and real gases, mixtures, the two laws, steady-flow devices, engine and refrigeration cycles, exergy, steam properties, psychrometrics and combustion.

  ![An ideal Rankine cycle on the steam dome, a dual-cycle p-v diagram, and air-standard cycle efficiencies](https://raw.githubusercontent.com/cpoli/engineeringkit/main/docs/source/_static/images/readme_thermodynamics.png)

Shared infrastructure, used across the subpackages above rather than
standalone toolkits:

- `engineeringkit.integrators` -- shared ODE integrators with inspectable results.
- `engineeringkit.units` -- explicit SI conversion; nothing is converted implicitly.
- `engineeringkit.constants` -- engineering constants in SI units (standard
  gravity and atmosphere, the gas constant, ...).
- `engineeringkit.visualizers` -- solver-independent plotting and animation helpers.

## Learn

- [Tutorials](https://cpoli.github.io/engineeringkit/tutorials/index.html): one
  problem through several domains -- a beam from load to fatigue life, a
  feedback loop in the time and frequency domains, a power plant from cycle
  to cooling tower, and a radio link from antenna to bit errors.
- [Exercises](https://cpoli.github.io/engineeringkit/exercises/index.html): one set
  per domain, with worked solutions run by every documentation build and
  checked by the test suite.
- [History](https://cpoli.github.io/engineeringkit/history/index.html): each domain's
  breakthroughs, from Stevin's hydrostatic paradox (1586) onward, each with its own
  gallery example.
- [Validation](https://cpoli.github.io/engineeringkit/validation.html): the analytical
  values, conservation balances and benchmarks every domain is tested
  against, and how to rerun them.

## Design

engineeringkit calls NumPy/SciPy for mature numerics (linear algebra, root
finding, ODE solvers, filter design, statistics) and hand-writes a formula
or algorithm where seeing its mechanics is the lesson. Public APIs take and
return plain numbers and arrays in SI units, with no unit-carrying types;
every public function validates its own inputs, and each docstring states
the unit of every argument and return value. Solver outputs are frozen
dataclasses with `.summary()` (scalar diagnostics) and `.plot()`.

## Test

Tests live alongside each subpackage, at `engineeringkit/<name>/tests/`, with
cross-domain contracts in `engineeringkit/tests/`.

```bash
MPLBACKEND=Agg python -m pytest -n auto --dist worksteal          # everything
MPLBACKEND=Agg python -m pytest engineeringkit/heat_transfer/tests   # a single subpackage
python -m ruff check . && python -m ruff format --check .
python -m mypy
python -m build
```

All of these run in CI on every PR (`.github/workflows/ci.yml`) across
Python 3.10 and 3.15. On Linux, a PR runs only the tests that its changes
affect (`docs/affected_tests.py`); every test runs nightly and before a
release, on macOS too. Pytest treats every warning as an error. See
[CONTRIBUTING.md](CONTRIBUTING.md) before opening a PR.

### Coverage

```bash
MPLBACKEND=Agg python -m pytest -n auto --dist worksteal --cov=engineeringkit --cov-report=term-missing
```

1878 tests, with 100% statement and branch coverage enforced: every
statement runs, and every `if` and loop is seen taking each way out. Test
modules are excluded from the denominator; all production modules,
including validation helpers, constants, units, plotting and integration
code, are included, and no production code carries a coverage-ignore
pragma. Coverage measures execution, not scientific correctness.

## Docs

Built docs are hosted at <https://cpoli.github.io/engineeringkit/>, served from the
`gh-pages` branch. To build locally:

```bash
pip install -e ".[docs]"
make -C docs html
```

The build executes the gallery scripts in `examples/<domain>/` that are new or
whose code changed since the last build, and treats warnings as errors. Each
domain hub links its history, examples, API and model guide; see `docs/README.md` for the map. The subpackage figures in
this README are regenerated with
`python docs/make_readme_subpackage_figures.py`.

## Related toolkits

engineeringkit belongs to a family of Python toolkits for learning and teaching,
built the same way:

- [blockchainkit](https://github.com/cpoli/blockchainkit) -- cryptography, consensus and blockchain systems
- [chemistrykit](https://github.com/cpoli/chemistrykit) -- computational chemistry
- [cybersecuritykit](https://github.com/cpoli/cybersecuritykit) -- cybersecurity
- [earthsciencekit](https://github.com/cpoli/earthsciencekit) -- Earth-system science
- [financialkit](https://github.com/cpoli/financialkit) -- quantitative finance
- [generativeaikit](https://github.com/cpoli/generativeaikit) -- language models and generative AI
- [mathematicskit](https://github.com/cpoli/mathematicskit) -- computational mathematics
- [physicskit](https://github.com/cpoli/physicskit) -- computational physics
- [tbkit](https://github.com/cpoli/tbkit) -- tight-binding models, band topology and quantum transport

## Citation

If you use engineeringkit in your research, please cite it; see
[CITATION.cff](CITATION.cff). Each release is archived on Zenodo with its own
DOI; version 0.2.0 is
[10.5281/zenodo.23795071](https://doi.org/10.5281/zenodo.23795071).

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md). Please note that this project
follows the [Contributor Covenant](CODE_OF_CONDUCT.md).

## License

MIT -- see [LICENSE](LICENSE).
