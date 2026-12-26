# ParetoEnsembles.jl

**Pareto Optimal Ensemble Techniques for multiobjective optimization in Julia.**

ParetoEnsembles.jl combines simulated annealing and Pareto ranking to find tradeoffs among several objectives. Each run returns the retained solutions, their scores and the number of solutions that dominate each one.

## Installation

```julia
using Pkg
Pkg.add(url="https://github.com/varnerlab/ParetoEnsembles.jl")
```

## Quick Start

The [tutorial](tutorial.md) develops a constrained example. This smaller problem minimizes squared distances to two targets.

```julia
using ParetoEnsembles  # Estimate and filter an archive.
using Random           # Seed both proposal and acceptance draws.

# Define the two objectives and annealing rules.
objective_function(x) = [sum(abs2, x), sum(abs2, x .- 1)]
neighbor_function(rng, x) = x .+ 0.1 .* randn(rng, length(x))
acceptance_probability_function(ranks, t) = exp(-last(ranks) / t)
cooling_function(t) = 0.9t

# Retain the paired scores and parameters on the estimated front.
archive = estimate_ensemble(
    objective_function, neighbor_function, acceptance_probability_function,
    cooling_function, [0.5]; rng=MersenneTwister(42), show_trace=false
)
front_errors, front_parameters = pareto_front(archive...)
```

### Parallel execution

Start Julia with multiple threads to run chains concurrently. The returned ranks describe the combined archive.

```julia
# Start one chain at each target.
errors, parameters, ranks = estimate_ensemble_parallel(
    objective_function, neighbor_function, acceptance_probability_function,
    cooling_function, [[0.0], [1.0]]; rng_seed=42, show_trace=false
)
```

## References

- Song S, Chakrabarti A, and J. Varner (2010). Identifying ensembles of signal transduction models using Pareto Optimal Ensemble Techniques (POETs). *Biotechnology Journal*. DOI: [10.1002/biot.201000059](http://www.ncbi.nlm.nih.gov/pmc/articles/PMC3021968/)
- Bassen D, Vilkhovoy M, Minot M, Butcher J and J. Varner (2016). JuPOETs: A Constrained Multiobjective Optimization Approach to Estimate Biochemical Model Ensembles in the Julia Programming Language. *bioRxiv*. DOI: [10.1101/056044](http://biorxiv.org/content/early/2016/05/30/056044)
