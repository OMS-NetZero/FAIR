# Contributing to FaIR

Thanks for helping to improve FaIR. Bug reports, questions, documentation fixes and
new features are all welcome.

## Questions, bugs and ideas

For questions and help using FaIR, start a
[Q&A discussion](https://github.com/OMS-NetZero/FAIR/discussions/categories/q-a).
Search the existing discussions and issues first.

For bugs and feature requests, open an
[issue](https://github.com/OMS-NetZero/FAIR/issues/new/choose) using the matching
template.

For questions and bugs, include:

- the version of `fair` (`python -c "import fair; print(fair.__version__)"`) and of
  Python
- a short script that reproduces the problem, including how you fill in the inputs
- what you expected to happen and what happened instead, with any error message

Before starting on a large change, please open an issue to discuss it.

## Setting up a development environment

1. Fork the repository on GitHub and clone your fork. Fetch the tags from the main
   repository too, as the package version is worked out from them:

   ```bash
   git clone https://github.com/<your-username>/FAIR.git
   cd FAIR
   git remote add upstream https://github.com/OMS-NetZero/FAIR.git
   git fetch upstream --tags
   ```

2. Create a virtual environment in `./venv` with `fair` installed in editable mode,
   along with the development tools:

   ```bash
   make virtual-environment
   ```

   This uses `python3.15`. To use another supported version (3.11 or later), create
   the environment yourself:

   ```bash
   python3 -m venv venv
   venv/bin/pip install --upgrade pip wheel
   venv/bin/pip install -e ".[dev]"
   ```

   The `make` commands below use the tools in `./venv`.

3. Create a branch for your change:

   ```bash
   git switch -c <branch-name>
   ```

## Where things live

| Path | Contents |
| --- | --- |
| `src/fair/fair.py` | The `FAIR` class and the model time loop |
| `src/fair/forcing/`, `src/fair/gas_cycle/` | Forcing and gas cycle calculations |
| `src/fair/energy_balance_model.py` | Temperature response |
| `src/fair/io/` | Reading species properties and filling in data |
| `src/fair/structure/` | Species types, config variables and units |
| `src/fair/defaults/` | Default species properties and configs |
| `tests/` | Unit, integration and reproduction tests |
| `examples/` | Example notebooks |
| `docs/` | Documentation, built with Sphinx |

## Making a change

### First things first

FaIR is designed to be minimal. Before you propose new features or changes, ask
yourself whether this would be a benefit to the community as a whole, or a niche
feature that would only be used by you. If the latter, consider whether it really
needs to be part of the upstream code and if you can develop it on your own fork.

Please do not suggest features that substantially increase runtime. On the other
hand, code changes that reduce it will be greatly accepted!

### Tests

Add a test for any new feature, and for any bug fix a test that fails without the
fix. Tests go in `tests/`, in files named `*_test.py`. Run them with:

```bash
make test
```

Some tests download the RCMIP datasets the first time they run, so you need an
internet connection. Test coverage must be 100%: any new code you introduce must
be covered by a test.

The reproduction tests compare against saved results. If your change is meant to
alter model results, say so in the pull request and explain why, generating a new
set of expected outputs.

### Code style

Format your code and then run the checks:

```bash
make format
make checks
venv/bin/pydocstyle src
```

`make checks` runs `bandit`, `black`, `isort` and `flake8`. It reports a failing tool
and carries on, so read the whole output. Docstrings follow the NumPy style.

### Documentation and examples

Update the docstrings and the relevant pages in `docs/` when behaviour changes. For a
new feature, consider adding it to an existing notebook in `examples/`, or adding a
new one. Check that the notebooks still run, and build the documentation, with:

```bash
make test_notebooks
make docs
```

The pages in `docs/examples/` are generated from the notebooks by `make docs`, so edit
the notebooks rather than those files. `make docs` also strips the outputs from the
notebooks.

### Changelog

Add a line under the upcoming version in `CHANGELOG.rst`, linking the pull request and
any issue it fixes. You will know the pull request number once you have opened it.

```rst
(`#XX <https://github.com/OMS-NetZero/FAIR/pull/XX>`_) Fixed something (`#YY <https://github.com/OMS-NetZero/FAIR/issues/YY>`_)
```

## Opening a pull request

Push your branch and open a pull request against `master`, or against the development
branch for the next release (named like `dev-2.4.0`) if there is one. Fill in the
checklist in the pull request template.

Automated checks on GitHub run the linters and tests on each supported Python version
for pull requests into `master` or a development branch. Once they pass, a maintainer
will review your change.

## Licence

FaIR is distributed under the [Apache 2.0 licence](LICENSE). By contributing, you agree
that your contributions are licensed under the same terms.
