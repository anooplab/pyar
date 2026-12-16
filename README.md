# PyAR

**PyAR (Python program for Aggregation and Reaction) automates the search for molecular structures and reactions.** Give it one or more molecules and it generates many trial arrangements, hands each to a quantum-chemistry program for optimization, and then clusters, deduplicates and ranks the results. One command, `pyar`, covers conformers, molecular clusters, explicit solvation shells, reaction discovery, bond scans and reaction-path searches (NEB/TS/IRC).

It is written in Python on top of NumPy, SciPy and NetworkX. External engines such as [xTB](https://github.com/grimme-lab/xtb) and ORCA do the quantum chemistry through pluggable backends.

![PyAR and xTB generate optimised water clusters](docs/_static/demo.png)

<!-- Add a demo GIF or figure here, e.g. docs/_static/demo.gif -->

Python 3.11–3.13 is the supported range, tested in CI. The distribution is `pyar-chem`; the Python namespace is `pyar`.

> **Version note:** this README and the documentation describe **PyAR 1.6**, which has a new command-line interface. `pip install pyar-chem` from PyPI currently gives an older release (1.5.x) with different commands. Until 1.6 is published, install from GitHub as shown below. Keep your existing environment for work done with older versions; older runs are not migrated automatically.

## Quick start

1. Install PyAR in a fresh environment:

```bash
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install "pyar-chem[selection,xtb,conformer] @ git+https://github.com/anooplab/pyar.git@master"
pyar --help
pyar doctor
```

2. Install a backend. The Python extras do not install external programs. The examples use xTB, which you can install from conda-forge:

```bash
conda install -c conda-forge xtb
xtb --version
```

3. Run a first calculation on water:

```bash
curl -O https://raw.githubusercontent.com/anooplab/pyar/master/docs/examples/water.xyz
pyar energy water.xyz --backend xtb --check
pyar optimize water.xyz --backend xtb
pyar frequency job_water/result_water.xyz --backend xtb
```

`--check` validates inputs and the backend route without running a calculation. `pyar doctor` lists which optional packages and programs it can find. For reproducible work, pin a commit instead of `master`.

## Documentation

The [documentation](https://pyar.readthedocs.io/) covers installation and a full worked first calculation. The user guide covers conformers, aggregates, growth, explicit microsolvation, reaction exploration, scans, NEB/TS/IRC and analysis. Developer and API details are in a separate section.

A successful optimization does not by itself establish a minimum, saddle point or reaction connection. Keep raw backend outputs, settings, units and scientific qualification with any reported results.

## Development

```bash
python -m pip install -e ".[selection,xtb]" --group dev
python -m pytest -q tests/test_optimizer_input_state.py tests/test_backend_trial_input.py
python tools/check_documentation.py
python -m sphinx -E -b html -W --keep-going docs docs/_build/html
```

Tests that need the OpenBabel `obabel` program are skipped when it is not on `PATH`; CI installs it and runs them. See [CONTRIBUTING.md](CONTRIBUTING.md), the developer guide and `AGENTS.md` for contribution and release procedures. Issues and pull requests are welcome.

PyAR is distributed under GPLv3; retain component licences and consult the publication references in the documentation when citing its chemistry workflows.
