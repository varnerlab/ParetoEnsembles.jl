#=
 * Copyright (c) 2016. Varnerlab,
 * School of Chemical and Biomolecular Engineering,
 * Cornell University, Ithaca NY 14853
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
 * THE SOFTWARE.
 *
 * Created by jeffreyvarner on 5/4/2016
 =#

# Validate public array inputs before comparing or selecting their columns.
function _check_finite(values, name)

  # Missing values and invalid solver outputs have no Pareto ordering.
  all(x -> x isa Real && isfinite(x), values) ||
    throw(ArgumentError("$name must contain finite real values"))
end

# Take ownership of callback output, including views and reusable work buffers.
function _snapshot(values, name, expected_length=nothing)

  # Keep a single parameter or objective vector per archive column.
  values isa AbstractVector || throw(ArgumentError("$name must be a vector"))
  isempty(values) && throw(ArgumentError("$name cannot be empty"))

  # Reject changes in dimension before a candidate reaches incremental ranking.
  if !isnothing(expected_length) && length(values) != expected_length
    throw(DimensionMismatch("$name has length $(length(values)), expected $expected_length"))
  end

  # Catch overflow during conversion to the archive's storage type.
  all(x -> x isa Real, values) || throw(ArgumentError("$name must contain real values"))
  column = collect(Float64, values)
  _check_finite(column, name)
  return column
end

# Evaluate a private parameter copy so callbacks cannot modify the recorded state.
function _evaluate(objective, parameters, n_objectives=nothing)

  # A score for a modified input cannot safely be paired with the original point.
  input = copy(parameters)
  result = objective(input)
  isequal(input, parameters) || throw(ArgumentError("objective_function modified its input"))

  # Accept both vector results and the original single-column matrix interface.
  if result isa AbstractMatrix
    size(result, 2) == 1 || throw(DimensionMismatch("objective_function must return one column"))
    result = vec(result)
  end
  return _snapshot(result, "objective_function result", n_objectives)
end

"""
    estimate_ensemble(objective_function, neighbor_function, acceptance_probability_function, cooling_function, initial_state; kwargs...)

Estimate an archive of parameter vectors by minimizing several objectives with simulated annealing.

# Callbacks and initial state
- `objective_function(x)` returns a nonempty vector or a single-column matrix. Keep the number
  of objectives fixed and leave `x` unchanged. The optimizer copies the result before the next call.
- `neighbor_function(x)` receives a private copy of the current state. It may edit and return
  this vector. For seeded proposals, define `neighbor_function(rng, x)` and draw from `rng`.
  The one-argument method takes precedence when both signatures apply.
- `acceptance_probability_function(ranks, temperature)` returns a probability in [0, 1].
  The candidate's tentative rank is the last element of `ranks`.
- `cooling_function(temperature)` returns a finite, strictly lower temperature.
- `initial_state` is a nonempty vector. Parameters and objectives must remain finite after
  conversion to `Float64`. Each proposal must have the same length as the initial state.

# Keyword arguments
- `maximum_number_of_iterations=20` counts attempts per active temperature, including rejections.
  Zero evaluates only the initial state.
- `rank_cutoff=5.0` retains ranks strictly below this positive threshold.
- `maximum_archive_size=1000` limits retained columns after pruning. Lower ranks come first
  when truncating, with ties resolved in current archive order.
- `temperature_min=0.0001` sets a finite nonnegative threshold. The chain starts at 1.0
  and makes proposals only while the temperature exceeds the threshold.
- `show_trace=true` prints the iteration and temperature at each accepted move.
- `rng=Random.default_rng()` controls acceptance draws and is passed to two-argument neighbors.
- `parallel_evaluation=false` selects serial ranking. Set it to `true` to thread the comparisons.
- `trace=false` controls collection of one diagnostic entry per completed temperature level.
- `trace_reference_point=nothing` optionally supplies two finite upper bounds for hypervolume.

# Returns
The first three outputs are objective and parameter matrices, each with one column per retained
solution, and a vector of dominance counts. All three arrays store `Float64` values.

With `trace=true`, a fourth output contains the `temperature` used, final `archive_size` at
that level and `hypervolume` for each level. Hypervolume is `NaN` unless there are exactly
two objectives and a reference point is supplied.

# Example
```julia
using Random  # Seed the proposal and acceptance draws.

# Minimize squared distances to two targets.
errors, parameters, ranks = estimate_ensemble(
    x -> [sum(abs2, x), sum(abs2, x .- 1)],
    (rng, x) -> x .+ 0.1 .* randn(rng, length(x)),
    (r, t) -> exp(-last(r) / t), t -> 0.9t, [0.5];
    rng=MersenneTwister(42), show_trace=false
)
```

See also [`rank_function`](@ref).
"""
function estimate_ensemble(objective_function::Function, neighbor_function::Function,
  acceptance_probability_function::Function, cooling_function::Function,
  initial_state::AbstractVector{<:Real}; maximum_number_of_iterations::Integer = 20,
  rank_cutoff::Real = 5.0, temperature_min::Real = 0.0001, show_trace::Bool = true,
  rng::AbstractRNG = Random.default_rng(), maximum_archive_size::Integer = 1000,
  parallel_evaluation::Bool = false, trace::Bool = false,
  trace_reference_point::Union{Nothing,AbstractVector} = nothing)

  # Check the run settings before spending an objective evaluation.
  maximum_number_of_iterations >= 0 || throw(ArgumentError("maximum_number_of_iterations must be nonnegative"))
  maximum_archive_size > 0 || throw(ArgumentError("maximum_archive_size must be positive"))
  rank_cutoff > 0 || throw(ArgumentError("rank_cutoff must be positive"))
  isfinite(temperature_min) && temperature_min >= 0 ||
    throw(ArgumentError("temperature_min must be finite and nonnegative"))

  # Prefer the original signature for neighbors that also accept optional arguments.
  current = _snapshot(initial_state, "initial_state")
  use_rng = !applicable(neighbor_function, current)
  insert_rank! = parallel_evaluation ? _rank_insert_threaded! : _rank_insert!

  # Initialize the archive with one undominated solution.
  first_error = _evaluate(objective_function, current)
  n_objectives = length(first_error)
  error_cols = [first_error]
  param_cols = [current]
  rank_array = zeros(1)

  # A missing reference leaves hypervolume undefined, including for two objectives.
  trace_log = NamedTuple{(:temperature,:archive_size,:hypervolume),Tuple{Float64,Int,Float64}}[]
  compute_hv = trace && n_objectives == 2 && !isnothing(trace_reference_point)

  # Check the reference before the first proposal.
  if compute_hv
    _check_reference(trace_reference_point)
  end

  # Visit each active temperature once, with no cooling needed for a zero-step run.
  temperature = 1.0
  while maximum_number_of_iterations > 0 && temperature > temperature_min

    # Attempt exactly the requested number of proposals, including rejections.
    for iteration_index in 1:maximum_number_of_iterations

      # An in-place proposal must leave the last accepted state intact.
      input = copy(current)
      proposed = use_rng ? neighbor_function(rng, input) : neighbor_function(input)
      candidate = _snapshot(proposed, "neighbor_function result", length(current))
      errors = _evaluate(objective_function, candidate, n_objectives)

      # Compute tentative ranks on a copy so rejection requires no rank repair.
      push!(error_cols, errors)
      ranks = insert_rank!(error_cols, copy(rank_array))
      probability = acceptance_probability_function(copy(ranks), temperature)
      probability isa Real && 0 <= probability <= 1 ||
        throw(ArgumentError("acceptance probability must be a real number in [0, 1]"))

      # Discard rejected scores before changing the state or the parameter archive.
      if rand(rng) >= probability
        pop!(error_cols)
        continue
      end

      # The next move starts at the accepted candidate even if pruning removes it.
      current = candidate
      push!(param_cols, candidate)
      keep = findall(<(rank_cutoff), ranks)  # rank strictly below the cutoff

      # Break ties at the cap in current archive order, as in the original stable sort.
      if length(keep) > maximum_archive_size
        order = sortperm(ranks[keep])
        keep = keep[order[1:maximum_archive_size]]
      end

      # Each dominator has lower rank and survives whenever its dominated point does.
      error_cols = error_cols[keep]
      param_cols = param_cols[keep]
      rank_array = ranks[keep]

      # Report only accepted moves at the current temperature.
      if show_trace
        @show iteration_index, temperature
      end
    end

    # Associate diagnostics with the temperature used for these proposals.
    if trace
      hv = compute_hv ? hypervolume(reduce(hcat, error_cols), trace_reference_point) : NaN
      push!(trace_log, (temperature=temperature, archive_size=length(error_cols), hypervolume=hv))
    end

    # Enforce progress in the representation used for the next temperature.
    cooled = cooling_function(temperature)
    cooled isa Real || throw(ArgumentError("cooling_function must return a real temperature"))
    next_temperature = Float64(cooled)
    isfinite(next_temperature) && next_temperature < temperature ||
      throw(ArgumentError("cooling_function must return a finite temperature below $temperature"))
    temperature = next_temperature
  end

  # Materialize paired matrices only once for the return value.
  archive = (reduce(hcat, error_cols), reduce(hcat, param_cols), rank_array)
  return trace ? (archive..., trace_log) : archive
end

# Compare two solutions under minimization, counting ties in neither direction.
@inline function _dominance(a, b)

  # A tradeoff in any two coordinates rules out dominance in both directions.
  better_a = false
  better_b = false
  for k in eachindex(a, b)

    # Track strict improvements separately so equal points receive equal ranks.
    better_a |= a[k] < b[k]
    better_b |= b[k] < a[k]
    better_a && better_b && return (false, false)
  end
  return (better_a, better_b)
end

# Count all dominators, including distinct archive entries with identical scores.
function _rank_column(cols, i)

  # The point itself contributes zero because the comparison is strict.
  count = 0
  for other in cols
    dominates, _ = _dominance(other, cols[i])
    count += dominates
  end
  return Float64(count)
end

# Compute full ranks for the public matrix interface and merged archives.
_rank_columns(cols) = [_rank_column(cols, i) for i in eachindex(cols)]

# Assign one independent full rank to each output slot.
function _rank_columns_threaded(cols)

  # Each iteration writes only its own count.
  ranks = zeros(length(cols))
  Threads.@threads for i in eachindex(cols)
    ranks[i] = _rank_column(cols, i)
  end
  return ranks
end

# Update one existing rank and return its contribution to the candidate's rank.
@inline function _compare_candidate!(cols, ranks, i)

  # Only the new column can change an existing solution's count.
  candidate_wins, existing_wins = _dominance(last(cols), cols[i])
  ranks[i] += candidate_wins
  return existing_wins
end

# Insert a candidate in one pass over the previous archive.
function _rank_insert!(cols, ranks)

  # The old ranks cover every column except the new candidate.
  new_rank = 0
  for i in eachindex(ranks)
    new_rank += _compare_candidate!(cols, ranks, i)
  end
  return push!(ranks, new_rank)
end

# Share only the candidate's count across threads.
function _rank_insert_threaded!(cols, ranks)

  # Each previous rank has one writer and the candidate count is atomic.
  new_rank = Threads.Atomic{Int}(0)
  Threads.@threads for i in eachindex(ranks)
    _compare_candidate!(cols, ranks, i) && Threads.atomic_add!(new_rank, 1)
  end
  return push!(ranks, new_rank[])
end

"""
    rank_function(error_cache) -> Vector{Float64}

Compute the Pareto rank for each solution (column) in `error_cache`.

The Pareto rank of a solution is the number of other solutions in the archive that dominate it
(i.e., are better or equal in all objectives and strictly better in at least one). A rank of 0
means the solution lies on the Pareto front.

# Arguments
- `error_cache::AbstractMatrix`: an `n_objectives × n_solutions` matrix of objective values (lower is better).

# Returns
- `rank_array::Vector{Float64}`: Pareto rank for each solution.

# Example
```julia
# Each column trades a lower score in one objective for a higher score in the other.
errors = [1.0 2.0 1.5; 2.0 1.0 1.5]
ranks = rank_function(errors)  # [0.0, 0.0, 0.0]
```

See also [`estimate_ensemble`](@ref).
"""
function rank_function(error_cache::AbstractMatrix)

  # Reject invalid objective values before comparing any pair of solutions.
  Base.require_one_based_indexing(error_cache)
  size(error_cache, 1) > 0 || throw(ArgumentError("at least one objective is required"))
  _check_finite(error_cache, "error_cache")
  return _rank_columns(eachcol(error_cache))
end

# Validate the two upper bounds shared by the direct and traced hypervolume calls.
function _check_reference(reference_point)

  # The two coordinates must refer to the same axes as the objective matrix.
  Base.require_one_based_indexing(reference_point)
  length(reference_point) == 2 || throw(DimensionMismatch("expected two reference coordinates"))
  _check_finite(reference_point, "reference_point")
end

# Subtract integer endpoints exactly before rounding, even across signed limits.
_span(upper::Integer, lower::Integer) = Float64(big(upper) - big(lower))

# Promote narrow floating coordinates before computing a strip width or height.
function _span(upper, lower)

  # Preserve wider floating types until the final conversion.
  T = promote_type(Float64, typeof(upper), typeof(lower))
  return Float64(T(upper) - T(lower))
end

"""
    hypervolume(error_cache::AbstractMatrix, reference_point::AbstractVector) -> Float64

Compute the hypervolume indicator for a 2D Pareto front.

The hypervolume is the area of objective space that is dominated by the Pareto front and bounded
above by the `reference_point`. Larger values indicate better front quality.

# Arguments
- `error_cache::AbstractMatrix`: `2 × n_solutions` matrix of objective values (lower is better).
- `reference_point::AbstractVector`: `[ref1, ref2]` upper bound in each objective.

# Returns
- `Float64`: hypervolume indicator value.

# Example
```julia
# Compute the union of the two rectangles that end at the reference point.
errors = [1.0 3.0; 3.0 1.0]
hv = hypervolume(errors, [5.0, 5.0])
```

See also [`rank_function`](@ref), [`pareto_front`](@ref).
"""
function hypervolume(error_cache::AbstractMatrix, reference_point::AbstractVector)

  # Only two-dimensional finite objective values define this area calculation.
  Base.require_one_based_indexing(error_cache)
  size(error_cache, 1) == 2 || throw(DimensionMismatch("hypervolume requires two objectives"))
  _check_reference(reference_point)
  _check_finite(error_cache, "error_cache")

  # Sweep by increasing first objective, skipping points outside the reference box.
  ref_x, best_y = reference_point
  area = 0.0
  for i in sortperm(view(error_cache, 1, :))

    # Stop once the remaining points have no width inside the reference box.
    x, y = error_cache[1, i], error_cache[2, i]
    x >= ref_x && break

    # Each improvement adds a disjoint horizontal strip extending to the right.
    if y < best_y
      area += _span(ref_x, x) * _span(best_y, y)
      best_y = y
    end
  end
  return area
end

"""
    pareto_front(error_cache, parameter_cache, rank_array) -> (front_errors, front_params)

Extract Pareto-optimal (rank = 0) solutions from the archive.

# Arguments
- `error_cache::AbstractMatrix`: `n_objectives × n_solutions` objective values.
- `parameter_cache::AbstractMatrix`: `n_params × n_solutions` parameter vectors.
- `rank_array::AbstractVector`: Pareto rank for each solution.

# Returns
A tuple `(front_errors, front_params)` containing only the rank-0 solutions.

# Example
```julia
# Select matching parameters for the two undominated solutions.
errors = [1 2 3; 2 1 3]
parameters = [10 20 30]
front_E, front_P = pareto_front(errors, parameters, rank_function(errors))
```

See also [`rank_function`](@ref), [`hypervolume`](@ref).
"""
function pareto_front(error_cache::AbstractMatrix, parameter_cache::AbstractMatrix,
                      rank_array::AbstractVector)

  # All three arrays must describe exactly the same set of solution columns.
  Base.require_one_based_indexing(error_cache, parameter_cache, rank_array)
  size(error_cache, 2) == size(parameter_cache, 2) == length(rank_array) ||
    throw(DimensionMismatch("each solution needs one error column, parameter column and rank"))
  size(error_cache, 1) > 0 || throw(ArgumentError("at least one objective is required"))
  _check_finite(error_cache, "error_cache")
  _check_finite(parameter_cache, "parameter_cache")
  _check_finite(rank_array, "rank_array")
  all(r -> isinteger(r) && 0 <= r < length(rank_array), rank_array) ||
    throw(ArgumentError("ranks must be nonnegative counts below the archive size"))

  # Apply a single mask to preserve the objective and parameter pairing.
  idx = findall(iszero, rank_array)
  return error_cache[:, idx], parameter_cache[:, idx]
end

"""
    estimate_ensemble_parallel(objective_function, neighbor_function, acceptance_probability_function, cooling_function, initial_states; kwargs...)

Run one chain per starting vector and merge the archives in input order. Use `julia -t N`
to run multiple chains concurrently. The callbacks must be safe to call concurrently.
Keep mutable work buffers private to each chain.

All starting vectors must have the same length. Each chain uses the settings of
[`estimate_ensemble`](@ref), including `rank_cutoff` and `maximum_archive_size`.
The merged archive keeps every surviving column and recomputes ranks across chains.
Its size and ranks can exceed the limits used within a single chain.

The `rng_seed=42` keyword determines each chain's generator from the seed and input index.
The serial `rng` keyword is ignored. For reproducibility in the same Julia environment,
use a two-argument neighbor that draws from the supplied generator and deterministic
objective, acceptance and cooling functions.

The three outputs are merged objective values, parameters and ranks. With `trace=true`,
the fourth output holds one diagnostic log per chain in starting-vector order.

# Example
```julia
# Start two independent chains and retain their separate diagnostics.
errors, parameters, ranks, logs = estimate_ensemble_parallel(
    x -> [sum(abs2, x), sum(abs2, x .- 1)],
    (rng, x) -> x .+ 0.1 .* randn(rng, length(x)),
    (r, t) -> exp(-last(r) / t), t -> 0.9t, [[0.0], [1.0]];
    trace=true, trace_reference_point=[5.0, 5.0], show_trace=false
)
```
"""
function estimate_ensemble_parallel(objective_function::Function,
  neighbor_function::Function,
  acceptance_probability_function::Function,
  cooling_function::Function,
  initial_states::AbstractVector{<:AbstractVector{<:Real}};
  rng_seed::Integer = 42, trace::Bool = false, parallel_evaluation::Bool = false,
  rng = nothing, kwargs...)

  # Validate the dimensions shared by every chain before starting any worker.
  Base.require_one_based_indexing(initial_states)
  isempty(initial_states) && throw(ArgumentError("at least one initial state is required"))
  n_params = length(first(initial_states))
  starts = [_snapshot(x, "initial state", n_params) for x in initial_states]

  # Seed by chain index so assignment to worker threads cannot change the streams.
  results = Vector{Any}(undef, length(starts))
  Threads.@threads for c in eachindex(starts)
    chain_rng = MersenneTwister(hash((rng_seed, c)))
    results[c] = estimate_ensemble(
      objective_function, neighbor_function,
      acceptance_probability_function, cooling_function,
      starts[c]; rng=chain_rng, trace=trace, parallel_evaluation=parallel_evaluation, kwargs...
    )
  end

  # Concatenate in input order. Dominance across chains requires one full ranking.
  all_errors = reduce(hcat, [result[1] for result in results])
  all_params = reduce(hcat, [result[2] for result in results])
  columns = eachcol(all_errors)
  merged_ranks = parallel_evaluation ? _rank_columns_threaded(columns) : _rank_columns(columns)
  archive = (all_errors, all_params, merged_ranks)

  # Trace lengths may differ, so retain a separate log per chain.
  return trace ? (archive..., [result[4] for result in results]) : archive
end
