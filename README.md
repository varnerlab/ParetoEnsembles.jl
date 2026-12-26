## ParetoEnsembles.jl - Pareto Optimal Ensemble Techniques

[![CI](https://github.com/varnerlab/ParetoEnsembles.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/varnerlab/ParetoEnsembles.jl/actions/workflows/CI.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

ParetoEnsembles.jl is a [Julia](https://julialang.org) package that implements the Pareto Optimal Ensemble Techniques (POETs) method for multiobjective optimization using simulated annealing with Pareto ranking.

### References

- [Song S, Chakrabarti A, and J. Varner (2010) Identifying ensembles of signal transduction models using Pareto Optimal Ensemble Techniques (POETs). Biotechnology Journal DOI: 10.1002/biot.201000059](http://www.ncbi.nlm.nih.gov/pmc/articles/PMC3021968/)
- [Bassen D, Vilkhovoy M, Minot M, Butcher J and J. Varner (2016) JuPOETs: A Constrained Multiobjective Optimization Approach to Estimate Biochemical Model Ensembles in the Julia Programming Language. bioArXiv doi: http://dx.doi.org/10.1101/056044](http://biorxiv.org/content/early/2016/05/30/056044)

## Installation

```julia
using Pkg
Pkg.add(url="https://github.com/varnerlab/ParetoEnsembles.jl")
```

## Usage

```julia
using ParetoEnsembles
```

Supply four callbacks to define the search.

| Function | Signature | Purpose |
|----------|-----------|---------|
| `objective_function` | `(x) -> errors` | Returns a finite vector or single-column matrix of objectives to minimize |
| `neighbor_function` | `(x) -> candidate` or `(rng, x) -> candidate` | Proposes a new point of the same dimension |
| `acceptance_probability_function` | `(rank_array, temperature) -> Float64` | Computes probability of accepting a new solution |
| `cooling_function` | `(temperature) -> new_temperature` | Decreases temperature for the annealing schedule |

For seeded proposals, define only the two-argument neighbor and use `randn(rng, length(x))` inside it. The one-argument method takes precedence when both apply. A call to `randn(length(x))` draws from the task's default generator.

### Running the optimizer

```julia
using Random  # Use a dedicated generator for this run.

# Run the four callbacks from the problem definition.
(error_cache, parameter_cache, rank_array) = estimate_ensemble(
    objective_function,
    neighbor_function,
    acceptance_probability_function,
    cooling_function,
    initial_parameter_array;
    rank_cutoff=4.0,
    maximum_number_of_iterations=20,
    temperature_min=0.0001,
    rng=MersenneTwister(42),
    show_trace=true
)
```

Each retained solution has three matching entries.

- `error_cache` - objective values for retained solutions (`n_objectives × n_solutions`)
- `parameter_cache` - parameter vectors for retained solutions (`n_params × n_solutions`)
- `rank_array` - Pareto rank of each retained solution (0 = Pareto optimal)

### Pareto ranking

```julia
ranks = rank_function(error_cache)
```

Computes the Pareto rank for each column in the error cache. A rank of 0 means the solution is on the Pareto front (not dominated by any other solution).

## Examples

The [Binh-Korn tutorial](docs/src/tutorial.md) covers serial and parallel searches. See the [algorithm](docs/src/algorithm.md) for pruning, traces and reproducibility, and the [0.1.2 release notes](CHANGELOG.md) for the corrected evaluation count.

## Testing

```julia
using Pkg
Pkg.test("ParetoEnsembles")
```
