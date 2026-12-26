# Release notes

## 0.1.2

### Reproducing earlier runs

Each temperature now gets exactly `maximum_number_of_iterations` proposals. Version 0.1.1 attempted one extra proposal per level. To match the previous evaluation budget, increase the old setting by one. For example, use 21 to match the former default of 20. The initial evaluation is separate. A setting of zero now returns only the initial state.

Existing `neighbor_function(x)` callbacks still work. For reproducible stochastic proposals, define `neighbor_function(rng, x)` and draw from `rng`. Keep the same Julia environment, initial states and chain order. Set `rng` for one chain or `rng_seed` for multiple chains. A one-argument method takes precedence when both apply.

### Archive integrity

- In-place neighbors and reused callback buffers can no longer overwrite saved parameters or objectives. Rejection leaves the previous state intact.
- The optimizer checks callback dimensions, finiteness, acceptance probabilities and cooling progress. An objective that modifies its parameter input raises an error.
- The optimizer reuses exact dominance counts after pruning. The existing archive cap still resolves ties in current archive order. Parallel runs apply limits per chain before merging and recomputing ranks.

### Diagnostics

The package now exports `pareto_front` and two-objective `hypervolume`. The latter preserves small differences between large integer coordinates. Both estimators accept `trace=true` to return a fourth result. A single chain reports a log of temperatures used, archive sizes and hypervolumes. A parallel run returns one log per chain in input order. Supply `trace_reference_point` for two-objective hypervolume. Without a suitable reference and two objectives, the log records `NaN` for that diagnostic.
