# Tutorial: Binh-Korn Benchmark

This tutorial walks through solving the Binh-Korn constrained multiobjective optimization problem using ParetoEnsembles.jl.

## Problem Definition

The Binh-Korn problem has two objectives and two constraints:

**Objectives** (minimize):
- ``f_1(x, y) = 4x^2 + 4y^2``
- ``f_2(x, y) = (x - 5)^2 + (y - 5)^2``

**Constraints**:
- ``(x - 5)^2 + y^2 \leq 25``
- ``(x - 8)^2 + (y - 3)^2 \geq 7.7``

**Bounds**: ``0 \leq x \leq 5``, ``0 \leq y \leq 3``

## Step 1: Define the Objective Function

The objective function returns an `n_objectives × 1` matrix. Constraint violations are handled via penalty terms:

```julia
# Compute penalized objectives for the two decision variables.
function objective_function(parameter_array)

    # Evaluate the two squared distances before adding penalties.
    x, y = parameter_array
    obj_array = zeros(2, 1)
    obj_array[1] = 4.0 * (x^2) + 4.0 * (y^2)
    obj_array[2] = (x - 5)^2 + (y - 5)^2

    # Penalize the negative part of each constraint margin.
    lambda_value = 100.0
    v1 = 25 - (x - 5.0)^2 - y^2
    v2 = (x - 8.0)^2 + (y - 3.0)^2 - 7.7
    penalty = zeros(2)
    penalty[1] = lambda_value * (min(0, v1))^2
    penalty[2] = lambda_value * (min(0, v2))^2

    return obj_array + penalty
end
```

## Step 2: Define the Neighbor Function

Each proposal uses the chain's generator and respects the coordinate bounds.

```julia
# Accept the chain generator as the first argument.
function neighbor_function(rng, parameter_array)

    # Scale each coordinate by an independent relative perturbation.
    SIGMA = 0.05
    n = length(parameter_array)
    new_params = parameter_array .* (1 .+ SIGMA .* randn(rng, n))

    # Enforce the coordinate bounds before scoring the proposal.
    lower = [0.0, 0.0]
    upper = [5.0, 3.0]
    return clamp.(new_params, lower, upper)
end
```

## Step 3: Define Acceptance and Cooling Functions

```julia
# Use the tentative rank of the proposed point, which is appended last.
acceptance_probability_function(ranks, temperature) = exp(-last(ranks) / temperature)

# Decrease the temperature by ten percent per level.
cooling_function(temperature) = 0.9 * temperature
```

## Step 4: Run the Optimization

Cooling by a factor of 0.9 from 1.0 to the default threshold of 0.0001 gives 88 active levels. Ten attempts per level plus initialization yield 881 evaluations per chain. Even if every point survives, the archive stays below its default cap of 1,000. This avoids discarding later tradeoffs solely because the archive is full.

```julia
using ParetoEnsembles  # Run the optimizer.
using Random           # Create a repeatable generator for this example.

# Start the chain at an interior point.
initial_state = [2.5, 1.5]

(EC, PC, RA) = estimate_ensemble(
    objective_function,
    neighbor_function,
    acceptance_probability_function,
    cooling_function,
    initial_state;
    rank_cutoff = 4.0,
    maximum_number_of_iterations = 10,
    show_trace = false,
    rng = MersenneTwister(42)
)
```

## Step 5: Analyze Results

```julia
# How many solutions in the archive?
println("Solutions retained: ", size(EC, 2))

# Find Pareto-optimal solutions (rank 0)
pareto_idx = findall(RA .== 0)
println("Pareto-optimal solutions: ", length(pareto_idx))

# Extract the Pareto front
pareto_f1 = EC[1, pareto_idx]
pareto_f2 = EC[2, pareto_idx]

# Extract corresponding parameters
pareto_params = PC[:, pareto_idx]
```

## Step 6: Enable Threaded Ranking

Set `parallel_evaluation=true` to distribute dominance comparisons across threads. Use the same seed to compare with the serial result.

```julia
# Repeat the serial calculation using threaded rank updates.
(EC, PC, RA) = estimate_ensemble(
    objective_function,
    neighbor_function,
    acceptance_probability_function,
    cooling_function,
    initial_state;
    rank_cutoff = 4.0,
    maximum_number_of_iterations = 10,
    show_trace = false,
    rng = MersenneTwister(42),
    parallel_evaluation = true  # use julia -t N for multiple threads
)
```

## Step 7: Multi-Chain Parallel Search

Use [`estimate_ensemble_parallel`](@ref) to explore four starting points. Each chain gets its own generator.

```julia
# Preserve the order of the starting points when comparing seeded runs.
initial_states = [[2.5, 1.5], [0.5, 2.5], [4.0, 0.5], [1.0, 1.0]]

(EC, PC, RA) = estimate_ensemble_parallel(
    objective_function,
    neighbor_function,
    acceptance_probability_function,
    cooling_function,
    initial_states;
    rank_cutoff = 4.0,
    maximum_number_of_iterations = 10,
    show_trace = false,
    rng_seed = 42  # base seed for reproducibility
)

# Count retained and globally undominated solutions after merging.
println("Solutions from $(length(initial_states)) chains: ", size(EC, 2))
pareto_idx = findall(RA .== 0)
println("Pareto-optimal: ", length(pareto_idx))
```

The rank cutoff and size limit apply within each chain. After merging, `RA` counts dominators across all four archives. Select `RA .== 0` to analyze the combined front.
