# Use a direct mathematical definition independent of the package's ranking code.
function reference_ranks(errors)

    # Each column counts every weakly better solution with a strict improvement.
    columns = eachcol(errors)
    return [count(y -> all(y .<= x) && any(y .< x), columns) for x in columns]
end

# Exercise a single level with deterministic defaults and optional overrides.
function one_level(objective, neighbor, accept = (r, t) -> 1.0;
                   initial = [0.0], cool = t -> t/2, kwargs...)

    # A threshold above the second temperature isolates the proposal budget.
    return estimate_ensemble(objective, neighbor, accept, cool, initial;
        maximum_number_of_iterations=2, temperature_min=0.75, show_trace=false, kwargs...)
end

# Check that no callback can change a previously evaluated point.
@testset "Archive ownership and rollback" begin

    # Accept the first and third moves. The second move edits its input and is rejected.
    for threaded in (false, true)
        start = [0.0]
        seen = Float64[]
        decisions = [1.0, 0.0, 1.0]
        buffer = zeros(2, 1)

        # Return the same objective buffer for every evaluation.
        function score(x)

            # Record opposite objectives to keep all accepted points on the front.
            buffer[:, 1] .= (only(x), -only(x))
            return buffer
        end

        # Modify and return the parameter vector supplied by the optimizer.
        function advance!(x)

            # Record the starting point of every proposal to detect state drift.
            push!(seen, only(x))
            x[1] += 1
            return x
        end

        # Deliberately edit the ranks to detect aliases used in pruning.
        function accept!(ranks, temperature)

            # Emptying a private copy must leave all optimizer state intact.
            empty!(ranks)
            return popfirst!(decisions)
        end

        # Change the callback's buffer again after the call has returned.
        E, P, R = one_level(score, advance!, accept!; initial=start,
            maximum_number_of_iterations=3, parallel_evaluation=threaded)
        fill!(buffer, 100)
        @test start == [0.0]
        @test seen == [0.0, 1.0, 1.0]
        @test P == [0.0 1.0 2.0]
        @test E == [P; -P]
        @test R == zeros(3)
    end

    # A reused proposal buffer must also be copied before the next move.
    proposal = zeros(1)
    E, P, _ = one_level(identity, x -> (proposal .= x .+ 1))
    @test E == P == [0.0 1.0 2.0]
    @test_throws ArgumentError one_level(x -> fill!(x, 8.0), identity)
end

# Check failures at the callback boundary and in each public analysis function.
@testset "Invalid values and inconsistent columns" begin

    # Invalid solver outputs must never become undominated solutions.
    for bad in (NaN, Inf, -Inf)
        @test_throws ArgumentError one_level(identity, identity; initial=[bad])
        @test_throws ArgumentError one_level(identity, x -> [bad])
        @test_throws ArgumentError one_level(x -> [bad], identity)
        @test_throws ArgumentError one_level(x -> iszero(only(x)) ? x : [bad], x -> x .+ 1)
        @test_throws ArgumentError rank_function([bad 1.0; 0.0 1.0])
        @test_throws ArgumentError hypervolume([bad 1.0; 0.0 1.0], [2.0, 2.0])
        @test_throws ArgumentError hypervolume(zeros(2, 1), [bad, 2.0])
        @test_throws ArgumentError pareto_front(zeros(2, 1), zeros(1, 1), [bad])
    end

    # Both ranking implementations require fixed dimensions throughout the run.
    for threaded in (false, true)
        @test_throws DimensionMismatch one_level(identity, x -> [0, 1]; parallel_evaluation=threaded)
        @test_throws DimensionMismatch one_level(x -> iszero(only(x)) ? [1, 2] : [1],
            x -> x .+ 1; parallel_evaluation=threaded)
    end

    # Distinguish an empty archive from a problem with no objectives.
    @test rank_function(zeros(2, 0)) == Float64[]
    @test_throws ArgumentError rank_function(zeros(0, 2))
    @test_throws ArgumentError one_level(identity, identity; initial=Float64[])
    @test_throws ArgumentError one_level(x -> Float64[], identity)
    @test_throws DimensionMismatch one_level(x -> zeros(2, 2), identity)
    @test_throws DimensionMismatch one_level(x -> [1, 2], identity;
        trace=true, trace_reference_point=[2.0])
    @test_throws DimensionMismatch hypervolume(zeros(3, 2), [2, 2])
    @test_throws DimensionMismatch pareto_front(zeros(2, 2), zeros(1, 2), [0.0])
    @test_throws DimensionMismatch pareto_front(zeros(2, 2), zeros(1, 1), [0, 0])
    @test_throws ArgumentError pareto_front(zeros(2, 2), zeros(1, 2), [0, -1])
    @test_throws ArgumentError estimate_ensemble_parallel(identity, identity,
        (r,t) -> 1, identity, Vector{Float64}[])
    @test_throws DimensionMismatch estimate_ensemble_parallel(identity, identity,
        (r,t) -> 1, identity, [[1.0], [1.0, 2.0]])
end

# Verify evaluation budgets, trace alignment and termination independently of rank.
@testset "Annealing controls and diagnostics" begin

    # Exercise both acceptance extremes and the initialization-only case.
    for steps in (0, 1, 4), probability in (0.0, 1.0)
        calls = Ref(0)
        temperatures = Float64[]

        # Count all evaluations, including the initial point.
        function evaluate(x)

            # The two objectives improve in opposite directions.
            calls[] += 1
            return [only(x), -only(x)]
        end

        # Record the temperatures actually passed to the acceptance rule.
        function decide(r, t)

            # Compare with the trace after the run.
            push!(temperatures, t)
            return probability
        end

        # Stop exactly at 0.25 after visiting 1.0 and 0.5 for positive budgets.
        E, P, R, log = one_level(evaluate, x -> x .+ 1, decide; temperature_min=0.25,
            maximum_number_of_iterations=steps, trace=true, trace_reference_point=[10, 10])
        levels = steps == 0 ? Float64[] : [1.0, 0.5]
        @test calls[] == 1 + 2 * steps
        @test temperatures == repeat(levels, inner=steps)
        @test [entry.temperature for entry in log] == levels
        @test size(P, 2) == 1 + 2 * steps * probability
        @test E == [P; -P]
        @test R == zeros(size(E, 2))

        # Check the terminal diagnostic against the final returned archive.
        if steps > 0
            @test last(log).archive_size == size(P, 2)
            @test last(log).hypervolume == hypervolume(E, [10, 10])
        end
    end

    # Reject invalid settings and callbacks without an unbounded test loop.
    @test_throws ArgumentError one_level(identity, identity; maximum_number_of_iterations=-1)
    @test_throws ArgumentError one_level(identity, identity; maximum_archive_size=0)
    @test_throws ArgumentError one_level(identity, identity; rank_cutoff=0)
    @test_throws ArgumentError one_level(identity, identity; temperature_min=NaN)
    @test_throws ArgumentError one_level(identity, identity; temperature_min=-1)

    # A second cooling call would force a stop even if the guard regressed.
    for bad in (NaN, Inf, -Inf, 1.0, 2.0)
        sequence = [bad, 0.0]
        @test_throws ArgumentError one_level(identity, identity; cool=t -> popfirst!(sequence))
    end

    # Invalid probabilities cannot silently accept or reject a proposal.
    for bad in (NaN, Inf, -0.1, 1.1)
        @test_throws ArgumentError one_level(identity, identity, (r,t) -> bad)
    end
end

# Verify every rank presented to acceptance against a fresh pairwise calculation.
@testset "Independent archive and hypervolume checks" begin

    # Small integer objectives produce frequent ties as well as strict dominance.
    rng = MersenneTwister(814)
    for nobj in (1, 2, 4), cutoff in (1, 3, Inf), cap in (1, 6, 50), threaded in (false, true)
        scores = rand(rng, -2:2, nobj, 41)
        accepted = rand(rng, Bool, 40)
        state = Ref(1)
        step = Ref(0)
        retained = [1]

        # Store a score-table column number as each solution's single parameter.
        function propose(x)

            # Even a pruned acceptance advances the chain, while rejection leaves it alone.
            @test only(x) == state[]
            step[] += 1
            return [step[] + 1]  # column one belongs to initialization
        end

        # Reconstruct the archive independently using only the score table.
        function check_decision(ranks, temperature)

            # Check all tentative ranks, including candidates that will be rejected.
            ids = [retained; step[] + 1]
            full = reference_ranks(scores[:, ids])
            @test ranks == full
            accepted[step[]] || return 0.0

            # Apply cutoff first, then rank and current archive order at the size limit.
            state[] = last(ids)
            valid = [j for j in eachindex(ids) if full[j] < cutoff]

            # Sort only when the cap binds, preserving the order in smaller archives.
            if length(valid) > cap
                sort!(valid, by=j -> (full[j], j))
                resize!(valid, cap)
            end

            # Keep the ordered parameter indices for the next reference calculation.
            empty!(retained)
            append!(retained, ids[valid])
            return 1.0
        end

        # Compare the final parameter ordering and scores as well as the ranks.
        E, P, R = one_level(x -> view(scores, :, Int(only(x))), propose, check_decision;
            initial=[1], maximum_number_of_iterations=length(accepted),
            maximum_archive_size=cap, rank_cutoff=cutoff, parallel_evaluation=threaded)
        @test vec(P) == retained
        @test E == scores[:, retained]
        @test R == reference_ranks(E) == rank_function(E)
    end

    # A translation beyond the exact Float64 integer range preserves unit area.
    offset = Int64(2)^53
    translated = reshape([offset, offset], 2, 1)
    @test hypervolume(translated, [offset + 1, offset + 1]) == 1.0

    # Widen the two endpoints before subtracting across the full signed range.
    low = reshape([typemin(Int64), 0], 2, 1)
    @test hypervolume(low, [typemax(Int64), 1]) == Float64(typemax(UInt64))

    # Count unit squares in a bounded integer grid as an independent area check.
    for trial in 1:60
        points = rand(rng, -3:5, 2, 15)
        covered = count(Iterators.product(-3:2, -3:2)) do (x, y)

            # A point covers a square if both coordinates are at or below its lower-left corner.
            any(p -> p[1] <= x && p[2] <= y, eachcol(points))
        end
        @test hypervolume(points, [3, 3]) == covered
    end
end

# Reproduce all parameters, scores, ranks and diagnostics with seeded proposals.
@testset "Seeded chains and per-chain traces" begin

    # The tradeoff keeps every accepted point within the archive limit.
    objective = x -> [only(x), -only(x)]
    neighbor = (rng, x) -> x .+ randn(rng)
    accept = (r, t) -> 0.75
    cool = t -> t/2
    opts = (maximum_number_of_iterations=12, temperature_min=0.25, show_trace=false,
            trace=true, trace_reference_point=[100, 100])
    starts = [[0.0], [0.0], [5.0]]

    # Perturb the task generator between runs to detect accidental global draws.
    serial = seed -> estimate_ensemble(objective, neighbor, accept, cool, first(starts);
        opts..., rng=MersenneTwister(seed))
    result = serial(42)
    randn(10)
    @test result == serial(42)
    @test result[2] != serial(43)[2]

    # Preserve the original one-argument behavior when optional parameters exist.
    optional = (x, step=1) -> x .+ step
    @test one_level(objective, optional)[2] == [0.0 1.0 2.0]

    # Compare merged outputs with the independently executed chains in input order.
    run_chains = (seed, threaded) -> estimate_ensemble_parallel(objective, neighbor,
        accept, cool, starts; opts..., rng_seed=seed, parallel_evaluation=threaded)
    combined = run_chains(42, false)
    @test combined == run_chains(42, true)
    @test combined[2] != run_chains(43, false)[2]
    chains = [estimate_ensemble(objective, neighbor, accept, cool, starts[i];
        opts..., rng=MersenneTwister(hash((42, i)))) for i in eachindex(starts)]
    @test chains[1][2] != chains[2][2]
    @test combined[1] == reduce(hcat, first.(chains))
    @test combined[2] == reduce(hcat, getindex.(chains, 2))
    @test combined[3] == reference_ranks(combined[1])
    @test combined[4] == last.(chains)

    # A merge can add dominators even when each chain retains only rank zero.
    merged = estimate_ensemble_parallel(identity, identity, accept, cool, [[2.0], [1.0]];
        maximum_number_of_iterations=0, rank_cutoff=1, maximum_archive_size=1)
    @test length(merged) == 3
    @test merged[3] == [1.0, 0.0]
end
