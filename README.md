# SwirlCFD-Verification

[![CI](https://github.com/SwirlCFD/SwirlCFD-Verification/actions/workflows/CI.yml/badge.svg)](https://github.com/SwirlCFD/SwirlCFD-Verification/actions/workflows/CI.yml)

Verification and validation of [SwirlCFD-Core](https://github.com/SwirlCFD/SwirlCFD-Core), a Julia package for
incompressible flow. It answers two questions about every version of the solver:

- **Does it solve its equations correctly?** [convergence/](convergence/) measures orders of accuracy
  on manufactured and exact solutions, and the stability limits of the time steps.
- **Do its flows agree with published ones?** [validation/](validation/) compares 23 flows, from the
  lid-driven cavity to turbulent channels and rising bubbles, with theory, experiments and other codes.

[results/](results/) records the tables every study prints, with the version of SwirlCFD they come
from. A new run is compared with them number by number, so a change of the solver that changes a
result shows.

This repository is one of the three parts of the [SwirlCFD project](https://github.com/SwirlCFD):

| | |
|---|---|
| [SwirlCFD-Core](https://github.com/SwirlCFD/SwirlCFD-Core) | the solver, a Julia package, with its [documentation](https://swirlcfd.github.io/SwirlCFD-Core/dev/) |
| [SwirlCFD-equations](https://github.com/SwirlCFD/SwirlCFD-equations) | the app: the equations and the Julia script of a flow you pick, and a gallery of results, [in the browser](https://swirlcfd.github.io/SwirlCFD-equations/) |
| **SwirlCFD-Verification** | the evidence: orders of accuracy, and 23 flows against theory, experiments and other codes |

## Results

The tables of [validation/README.md](validation/README.md) and
[convergence/README.md](convergence/README.md) summarise every study, and each case's README gives its
setup, references and results in full.

## How it runs

| | What | When | Where |
|---|---|---|---|
| Quick checks | a coarse version of each case in `validation/`, a few minutes altogether | every pull request and push, and weekly | [CI.yml](.github/workflows/CI.yml) |
| Full studies | everything in [cases.toml](cases.toml), many hours of computing | on demand, such as before a release of SwirlCFD | [Verify.yml](.github/workflows/Verify.yml) |

The full studies run in parallel, one job each. GitHub stops a job after six hours, so the longest are
split into runs, one Reynolds number on one grid for example, that jobs of their own compute and store.
A last job prints the split studies' tables from the stored runs and compares everything with
`results/`:

```bash
gh workflow run Verify.yml                                         # every study, on SwirlCFD's master
gh workflow run Verify.yml -f swirlcfd=v0.9.0 -f cases='cavity'    # a version, and the studies whose name matches
```

If a change of the results is intended, take the new tables from the run's artifact and commit them:

```bash
gh run download <run> -n tables -D output
julia verify.jl accept
```

## Running it yourself

With Julia 1.10 or later:

```bash
git clone https://github.com/SwirlCFD/SwirlCFD-Verification
cd SwirlCFD-Verification
julia --project=. -e 'using Pkg; Pkg.add(url = "https://github.com/SwirlCFD/SwirlCFD-Core"); Pkg.instantiate()'

julia --project=. validation/lid_driven_cavity/ghia_re100.jl       # one study, its figures in output/
julia verify.jl run lid_driven_cavity_re100                        # the same, keeping its tables
julia verify.jl compare lid_driven_cavity_re100                    # and comparing them with results/
```

To check a copy of SwirlCFD that you are changing, install it with
`Pkg.develop(path = "path/to/SwirlCFD")` instead. `julia verify.jl` lists the other commands.

### Tests

The quick checks have an environment without Plots:

```bash
julia --project=test -e 'using Pkg; Pkg.develop(url = "https://github.com/SwirlCFD/SwirlCFD-Core"); Pkg.instantiate()'
julia --project=test test/runtests.jl                              # all of them
julia --project=test validation/lid_driven_cavity/test.jl          # one
```

## Licence

MIT ([LICENSE](LICENSE)). The reference data in the `data/` folders come from the publications each
case's README names; data that may not be redistributed are downloaded when a study first needs them.
