# Modeling non-Markovian dynamics in controlled open quantum systems with tensor networks

**MSc thesis — Aurélie Mutschler (2026)**  
MSc in Quantum Computing and Quantum Technologies, Democritus University of Thrace  
Supervisor: Prof. Emmanuel Paspalakis, University of Patras

[Read the full thesis (PDF)](MSc_Thesis_Mutschler_Aurelie_with_cover.pdf) · [Requirements](requirements.txt) · [License](LICENSE)

## Abstract

The accurate description of open quantum systems is a central challenge in quantum physics, particularly in regimes where environmental effects cannot be neglected. While Markovian approximations often provide tractable models, many realistic systems exhibit non-Markovian dynamics characterized by memory effects. Capturing such dynamics requires theoretical and numerical tools capable of handling long temporal correlations while avoiding prohibitive computational costs.

Tensor network techniques provide an efficient framework for simulating open quantum systems beyond the Markovian regime. In particular, the OQuPy library implements the Time Evolving Matrix Product Operator (TEMPO) algorithm and the process tensor formalism, enabling numerically converged simulations of non-Markovian dynamics. These methods make it possible to assess the robustness of quantum control protocols in realistic settings where system–environment interactions are non-negligible.

As an application, this thesis investigates entanglement generation in a laser-driven system of coupled quantum dots. The numerical study compares transitionless quantum driving (TQD), rapid adiabatic passage (RAP), and a constant π-pulse, examining how environmental interactions, bath temperature and control pulse duration affect population transfer. The results highlight the importance of accounting for non-Markovian effects in the design and validation of quantum control protocols.

**Keywords:** open quantum systems, non-Markovian dynamics, tensor networks, TEMPO, process tensors, shortcuts to adiabaticity, counterdiabatic driving, quantum control, coupled quantum dots.

## Scientific and numerical approach

- **Physical system:** laser-driven coupled quantum dots, with the control problem expressed in an effective two-level basis.
- **Environment:** a bosonic bath modeled using a super-Ohmic spectral density (exponent ζ = 3) with a Gaussian cutoff, coupled to the effective system through the Pauli Z operator.
- **Quantum control:** TQD (a shortcut to adiabaticity based on counterdiabatic driving), RAP using a chirped Gaussian pulse, and resonant constant π-pulse driving.
- **Numerical methods:** direct integration of the Schrödinger equation for the isolated system using SciPy, and tensor network-based TEMPO simulations using OQuPy for the open system. Additional examples illustrate the process tensor approach (PT-TEMPO).
- **Observable:** time-dependent state populations, in particular the final target-state population P₁(T), used to assess the efficiency of population transfer as a function of pulse duration and bath temperature.

The manuscript provides the physical model, theoretical derivations, numerical methodology and analysis of the results. The notebooks and Python scripts implement the numerical experiments.

## Repository contents

### Main simulation code

| File | Description |
| --- | --- |
| [`TQD_isolated_system.ipynb`](TQD_isolated_system.ipynb) | TQD in the absence of the environment. Solves the time-dependent Schrödinger equation and illustrates the control parameters and population dynamics of the isolated system. |
| [`TQD_TEMPO_fixed_parameters.ipynb`](TQD_TEMPO_fixed_parameters.ipynb) / [`.py`](TQD_TEMPO_fixed_parameters.py) | TEMPO simulation for a single set of control and bath parameters. Extracts populations from the reduced density matrices and plots the population dynamics and time-dependent control parameters. |
| [`TQD_TEMPO_loop.ipynb`](TQD_TEMPO_loop.ipynb) / [`.py`](TQD_TEMPO_loop.py) | Two-dimensional parameter sweep over pulse duration and bath temperature. Computes the final target-state population for each parameter combination and generates a heatmap of the transfer efficiency. |
| [`TQD_RAP_TEMPO_loop.ipynb`](TQD_RAP_TEMPO_loop.ipynb) / [`.py`](TQD_RAP_TEMPO_loop.py) | Comparison of TQD, RAP and constant π-pulse driving in the presence of the bath. Sweeps the pulse duration at a specified temperature and plots the final target-state population for the three protocols. |

The notebooks allow interactive exploration of the calculations; the standalone Python scripts allow simulations to be launched from the command line without Jupyter.

### Manuscript, examples and figures

| File or directory | Description |
| --- | --- |
| [`MSc_Thesis_Mutschler_Aurelie_with_cover.pdf`](MSc_Thesis_Mutschler_Aurelie_with_cover.pdf) | Complete MSc thesis, including the theoretical background, derivations, numerical results and bibliography. |
| [`examples/`](examples/) | Supplementary notebooks illustrating OQuPy and its tensor network methods. |
| [`examples/quickstart.ipynb`](examples/quickstart.ipynb) | Introductory OQuPy example. |
| [`examples/pt_tempo.ipynb`](examples/pt_tempo.ipynb) | Illustration of the process tensor / PT-TEMPO approach. |
| [`examples/Surtitha_Biswas_Exp1.ipynb`](examples/Surtitha_Biswas_Exp1.ipynb) | Example of using a precomputed process tensor to evaluate dynamics for different chirped Gaussian pulses. |
| [`figures/`](figures/) | Population dynamics and control-parameter plots for the isolated system. |
| [`figures_tempo/`](figures_tempo/) | Generated open-system simulation figures: fixed-parameter results, parameter-sweep heatmaps, and comparisons between protocols. |
| [`requirements.txt`](requirements.txt) | Version-pinned Python environment, including simulation, visualization and Jupyter dependencies. |
| [`LICENSE`](LICENSE) | Apache License 2.0. |

## Requirements and installation

A Python 3 environment is required. **Python 3.11** is a recommended starting point for the pinned dependencies.

The main packages specified in [`requirements.txt`](requirements.txt) are:

| Package | Version | Purpose |
| --- | --- | --- |
| OQuPy | 0.5.0 | Non-Markovian dynamics, TEMPO and process tensors |
| NumPy | 1.26.4 | Numerical arrays and linear algebra |
| SciPy | 1.16.3 | Differential equation integration and scientific computing |
| TensorNetwork | 0.4.3 | Tensor network operations |
| Matplotlib | 3.10.7 | Scientific visualization |
| pandas | 2.2.2 | Data handling |
| tqdm | 4.66.0 | Progress reporting for parameter sweeps |
| JupyterLab | 4.4.10 | Interactive notebook execution |

The requirements file also pins the supporting dependencies. To install them in an isolated virtual environment:

```bash
git clone https://github.com/Aurelie-Mutschler/Master_thesis.git
cd Master_thesis

python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

On Windows, use `py -3.11 -m venv .venv` and activate the environment with `.venv\Scripts\Activate.ps1` in PowerShell instead.

The pinned environment contains the macOS-specific package `appnope`. If installation on another operating system fails because of this dependency, use a copy of the requirements file with that entry removed. Keep the numerical package versions unchanged wherever possible.

## Running the simulations

Run all commands from the repository root, as the scripts use relative paths for saving figures.

### Interactive execution

Launch JupyterLab from the activated environment:

```bash
jupyter lab
```

A suggested reading and execution order is:

1. `TQD_isolated_system.ipynb` — establish the closed-system reference.
2. `TQD_TEMPO_fixed_parameters.ipynb` — introduce the bath and inspect population dynamics.
3. `TQD_TEMPO_loop.ipynb` — investigate the influence of pulse duration and temperature.
4. `TQD_RAP_TEMPO_loop.ipynb` — compare the three control strategies.

Open each notebook and run its cells in order. The supplementary notebooks in `examples/` are useful for exploring OQuPy and PT-TEMPO independently.

### Command-line execution

```bash
# Single TEMPO simulation
python TQD_TEMPO_fixed_parameters.py

# Pulse-duration / temperature sweep
python TQD_TEMPO_loop.py

# Comparison of TQD, RAP and the constant pi-pulse
python TQD_RAP_TEMPO_loop.py
```

The Python scripts define their parameters directly in the source files, near the beginning. They do not require external datasets or command-line arguments.

## Simulation parameters and reproducibility

The main physical and numerical parameters can be adjusted in the corresponding parameter sections:

| Parameter | Meaning |
| --- | --- |
| `T`, `T_list` | Control pulse duration(s), in ps |
| `e` | Energy scale of the TQD protocol, in ps⁻¹ |
| `temp`, `temp_list` | Bath temperature (pay attention to the units in each script) |
| `omega_cutoff` | Bath spectral cutoff frequency, by default 3.04 ps⁻¹ |
| `alpha` | System–bath coupling parameter, by default 0.126 |
| `dt` | TEMPO time step |
| `tcut` | Bath memory cutoff time |
| `epsrel` | Relative tensor network truncation tolerance |

The scripts use the conversion factor `0.1309` to express bath temperatures supplied in kelvin in OQuPy's units of 1/(ps·kB). In the fixed-parameter script, the temperature is specified directly in these simulation units.

The default fixed-parameter run uses a pulse duration of 0.5 ps, an energy scale of 1 ps⁻¹, and a bath temperature of 1 K. It is the recommended starting point before running larger sweeps.

The TQD parameter sweep evaluates 21 pulse durations and 21 temperatures (441 simulations with the current defaults). The protocol-comparison script evaluates each of the three protocols for 21 pulse durations at a fixed bath temperature (63 simulations). The parameter grids, memory cutoff and truncation tolerance are adjustable.

> **Computational cost:** TEMPO runtime and memory usage depend strongly on the time step, bath memory, truncation tolerance and physical parameters. Start with a single simulation or a smaller grid before launching a full parameter sweep. When altering numerical settings, check convergence of the populations with respect to `dt`, `tcut` and `epsrel`.

The TQD detuning expression can also produce a division-by-zero warning at a pulse endpoint when plotted directly. Endpoint values should be treated with care; see the control-protocol derivation in the thesis.

## Results and figures

The repository includes previously generated figures, so the results can be inspected without repeating the simulations.

- [Isolated-system population dynamics](figures/population.png) and [control parameters](figures/control_parameters.png).
- [Fixed-parameter TEMPO simulations](figures_tempo/fixed_parameters/).
- [Temperature and pulse-duration sweeps](figures_tempo/varying_parameters/) and [additional sweeps](figures_tempo/varying_parameters_new/).
- [Comparison of TQD, RAP and constant π-pulse](figures_tempo/TQD_RAP/) and [TQD / π-pulse results](figures_tempo/TQD_pipulse/).

The scripts save PNG figures in the corresponding `figures_tempo/` subdirectories and display plots using Matplotlib. Rerunning a script with the same output filename may overwrite an existing figure.

## Citation

If you use this work in your research, please cite the thesis:

> Mutschler, A. (2026). *Modeling non-Markovian dynamics in controlled open quantum systems with tensor networks*. MSc thesis, Democritus University of Thrace.

Repository: https://github.com/Aurelie-Mutschler/Master_thesis

For references on TEMPO, process tensors and quantum control, see the bibliography of the [manuscript](MSc_Thesis_Mutschler_Aurelie_with_cover.pdf). Please also cite OQuPy and its underlying methods when using the library in research.

## License

This repository is distributed under the [Apache License 2.0](LICENSE). Please retain the appropriate attribution and notices when reusing the code, including any relevant upstream notices for supplementary examples.
