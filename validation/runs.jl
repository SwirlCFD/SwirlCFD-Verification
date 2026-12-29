# Runs of a long study, one at a time: `stored` wraps each, and GitHub Actions computes them in
# parallel jobs, each storing its own, before a last one reads them all and prints the tables
# (verify.jl). Run by itself a script computes everything in one go, as without them. The
# environment variables:
#
#   RUNS_DIR   where the runs are stored and looked up (nowhere if not set)
#   RUN        the runs to compute and store before exiting, by name ("625-256 625-512"), or
#              "stored" to read every run and compute none
using Serialization

const RUNS_IN_MEMORY = Dict{String,Any}()

# f()'s result, computed once: the run of the study `case` that `key`, joined by dashes, names.
function stored(f, case, key...)
    name = join((case, key...), "-")
    return get!(RUNS_IN_MEMORY, name) do
        dir = get(ENV, "RUNS_DIR", "")
        file = joinpath(dir, name * ".jls")
        !isempty(dir) && isfile(file) && return deserialize(file)
        get(ENV, "RUN", "") == "stored" && error("the run $name is not stored: do cases.toml's runs include it?")
        r = f()
        isempty(dir) || (mkpath(dir); serialize(file, r))
        return r
    end
end

# With RUN naming some of `runs`, the keys of all the study's runs, calls f(key...) for each of
# them and exits.
function only_named_runs(f, runs)
    names = split(get(ENV, "RUN", ""))
    (isempty(names) || names == ["stored"]) && return
    for name in names
        k = findfirst(key -> join(key, "-") == name, runs)
        k === nothing && error("RUN names $name, which is none of the runs $(join(join.(runs, "-"), ", "))")
        t = @elapsed f(runs[k]...)
        println("$name: $(round(Int, t)) s")
    end
    exit()
end
