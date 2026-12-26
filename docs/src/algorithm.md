# Algorithm

## One chain

ParetoEnsembles minimizes a fixed set of objectives. A chain starts at temperature 1.0 and evaluates its initial parameter vector once. This first solution has rank zero.

Each temperature above `temperature_min` gets exactly `maximum_number_of_iterations` attempts. A zero budget returns just the starting solution. For a completed run with a positive budget, the objective runs once plus the number of attempts per level times the number of active levels.

1. The neighbor proposes a parameter vector from a private copy of the current state.
2. The optimizer evaluates the proposal and temporarily adds its scores to the archive.
3. The acceptance function receives tentative ranks, with the candidate last, and the current temperature. The optimizer accepts when a uniform draw in [0, 1) falls below the returned probability.
4. Rejection restores the previous archive and leaves the chain in place. Acceptance moves the chain to the candidate and prunes the archive. The chain can move through points that pruning removes.

With `trace=true`, the optimizer records the temperature just used and the retained archive size after each level. For two objectives, supply `trace_reference_point` to include the area dominated by the archive up to that point. The hypervolume field is `NaN` when the area is unavailable. Cooling must return a finite lower temperature. The chain stops at or below the threshold.

## Ranking and pruning

A solution dominates another if it is at least as good in every objective and strictly better in at least one. A solution's rank counts its dominators in the current archive. Rank zero identifies the Pareto front. Equal objective vectors do not dominate each other, but both count when they dominate a third solution.

The optimizer keeps ranks strictly below `rank_cutoff` and then enforces `maximum_archive_size`. If truncation is necessary, the optimizer prefers lower ranks and resolves ties in current archive order. When the archive is full of rank-zero solutions, this rule can exclude new tradeoffs. Check whether the cap binds before interpreting coverage or the frequency of retained parameters. An optimization archive alone does not establish posterior probabilities.

For an archive with `n` solutions and `m` objectives, adding one candidate takes at most `n × m` coordinate comparisons in each direction. If A dominates B, every dominator of A also dominates B, and A itself adds another dominator of B. Thus A has lower rank. Pruning can never remove a dominator of a retained point, so the retained ranks stay valid.

## Callbacks and reproducibility

- Return one finite objective vector or single-column matrix of constant length. Leave the input parameters unchanged. Handle failed evaluations explicitly, for example by returning a scientifically justified finite penalty for infeasible parameters.
- A neighbor may update and return the private parameter copy. To control proposal draws, define `neighbor_function(rng, x)` and use the supplied generator for all randomness. A method accepting just `x` takes precedence if both signatures apply. Draws from the task's default generator remain outside an explicitly supplied generator's control.
- Return a finite acceptance probability in [0, 1]. A common rule is `exp(-last(ranks) / temperature)`, which always accepts a rank-zero candidate.
- A geometric schedule such as `t -> 0.9t` works with a positive stopping threshold.

## Parallel execution

Use `julia -t N` to enable multiple threads. Setting `parallel_evaluation=true` distributes dominance checks across threads. The objective for an individual proposal runs once.

[`estimate_ensemble_parallel`](@ref) runs one chain per starting vector. Each generator depends on `rng_seed` and the starting vector's index. Keep the starting order and Julia environment fixed for repeatable comparisons. Use deterministic scoring, acceptance probabilities and cooling. Callbacks run concurrently and must keep mutable working storage private.

The optimizer concatenates the surviving solutions in chain order and recomputes ranks across the merged archive. The cutoff and size limit apply per chain. A point may gain dominators from other chains. Use [`pareto_front`](@ref) to select the globally undominated points in the merged archive. When tracing is enabled, the fourth output contains the individual logs in chain order.
