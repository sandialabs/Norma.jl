# Norma: Copyright 2025 National Technology & Engineering Solutions of
# Sandia, LLC (NTESS). Under the terms of Contract DE-NA0003525 with NTESS,
# the U.S. Government retains certain rights in this software. This software
# is released under the BSD license detailed in the file LICENSE.md in the
# top-level Norma.jl directory.

# History truncation of Anderson acceleration on a multi-domain example:
#   julia --project=.. anderson-truncation.jl <example dir> <controller yaml> [depth ...]
# e.g.
#   julia --project=.. anderson-truncation.jl \
#       ../examples/nonoverlap/static-same-step/matrix-inclusion-split inclusion.yaml 10 20 50
# Runs the example under `relaxation: anderson` with the condition-number
# truncation (Norma's default, cond ≤ 1e10), the SVD truncation of
# Sambataro and Tezaur at ϵ = 1e-6 and 1e-10, and the SVD cut at ϵ = 1e-6
# followed by the condition check (svd+condition), for each depth (default: the
# depth of the input), keeping the other controller keys of the input. Each
# run works in a temporary copy of the example directory. Prints one line per
# run (columns: mean/max differences solved with) and writes anderson-truncation.csv in the current directory with:
# Schwarz iterations (total over the stops, and the largest stop), whether
# every stop converged, wall time, peak history memory, and over the Anderson
# steps the mean and largest number of differences solved with, the largest
# condition number of the matrix solved with, and the number of steps that
# shortened the history (Table 5 of the report reports the peak condition
# number and the mean history length).
using Norma, Printf, Statistics, YAML

length(ARGS) >= 2 || error("usage: anderson-truncation.jl <example dir> <controller yaml> [depth ...]")
example_dir = abspath(ARGS[1])
main = ARGS[2]
base = YAML.load_file(joinpath(example_dir, main); dicttype=Norma.Parameters)
depths = length(ARGS) > 2 ? parse.(Int, ARGS[3:end]) : [Int(get(base, "anderson depth", 10))]
variants = [("condition", nothing), ("svd", 1.0e-6), ("svd", 1.0e-10), ("svd+condition", 1.0e-6)]

function run_variant(truncation, threshold, depth)
    tmp = mktempdir()
    cp(example_dir, joinpath(tmp, "case"))
    case = joinpath(tmp, "case")
    params = YAML.load_file(joinpath(case, main); dicttype=Norma.Parameters)
    params["name"] = main
    params["relaxation"] = "anderson"
    params["anderson depth"] = depth
    params["anderson truncation"] = truncation
    threshold === nothing ? delete!(params, "anderson svd threshold") : (params["anderson svd threshold"] = threshold)
    empty!(Norma.ANDERSON_DIAGNOSTIC_LOG)
    Norma.ANDERSON_DIAGNOSTICS[] = true
    sim = nothing
    seconds = NaN
    aborted = false
    # A run that aborts (divergence, inverted element, unconverged step) is
    # reported as failed instead of ending the study.
    Norma.NORMA_TEST_MODE[] = true
    try
        cd(case) do
            seconds = @elapsed sim = Norma.run(params)
        end
    catch e
        e isa Norma.NormaAbortException || rethrow()
        aborted = true
    finally
        Norma.NORMA_TEST_MODE[] = false
        Norma.ANDERSON_DIAGNOSTICS[] = false
        rm(tmp; recursive=true, force=true)
    end
    log = copy(Norma.ANDERSON_DIAGNOSTIC_LOG)
    columns = [entry.columns for entry in log]
    conds = [entry.cond for entry in log if entry.columns > 0]
    iters = aborted ? Int[] : sim.controller.schwarz_iters
    return (
        truncation=threshold === nothing ? truncation : @sprintf("%s %.0e", truncation, threshold),
        depth=depth,
        iterations=sum(iters),
        max_stop_iterations=maximum(iters; init=0),
        converged=!aborted && !sim.failed && sim.controller.converged,
        seconds=seconds,
        peak_kb=aborted ? NaN : maximum(sim.controller.anderson_peak_bytes; init=0) / 1024,
        mean_columns=isempty(columns) ? 0.0 : mean(columns),
        max_columns=maximum(columns; init=0),
        max_cond=maximum(conds; init=1.0),
        cuts=count(entry -> entry.cut, log),
    )
end

rows = []
for depth in depths, (truncation, threshold) in variants
    row = run_variant(truncation, threshold, depth)
    push!(rows, row)
    @printf(
        "%-20s m=%-3d iters %4d (stop max %3d) %s %7.2f s %8.1f KB cols %5.2f/%3d cond %.2e cuts %d\n",
        row.truncation,
        row.depth,
        row.iterations,
        row.max_stop_iterations,
        row.converged ? "converged" : "FAILED   ",
        row.seconds,
        row.peak_kb,
        row.mean_columns,
        row.max_columns,
        row.max_cond,
        row.cuts,
    )
end

open("anderson-truncation.csv", "w") do io
    println(io, join(string.(keys(rows[1])), ","))
    for row in rows
        println(io, join(string.(values(row)), ","))
    end
end
