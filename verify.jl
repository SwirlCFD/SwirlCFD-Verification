# Runs the studies of cases.toml and compares their tables with those in results/. It needs no
# packages itself; the studies run in this folder's environment.
#
#   julia verify.jl list [names]          the studies, those whose name matches the regular expression
#   julia verify.jl run <name>            runs one and writes its tables to output/tables/<name>.txt
#   julia verify.jl run <name> <runs>     only computes the named runs and stores them in output/runs/
#   julia verify.jl tables [names]        prints the tables of the studies with stored runs
#   julia verify.jl compare [names]       compares output/tables/ with results/, and fails if they differ
#   julia verify.jl accept [names]        copies output/tables/ into results/
#   julia verify.jl plan [names]          the jobs of .github/workflows/Verify.yml, as JSON
using TOML, Dates

const ROOT = @__DIR__
const CASES = TOML.parsefile(joinpath(ROOT, "cases.toml"))
const TABLES = joinpath(ROOT, "output", "tables")
const RUNS = joinpath(ROOT, "output", "runs")
const RESULTS = joinpath(ROOT, "results")

matching(pattern) = sort!([name for name in keys(CASES) if occursin(Regex(pattern), name)])
in_runs(name) = haskey(CASES[name], "runs")

# The command that runs a study.
function command(name)
    case = CASES[name]
    julia = `$(Base.julia_cmd()[1]) --project=$ROOT`
    return addenv(`$julia $(joinpath(ROOT, case["script"])) $(get(case, "args", String[]))`, "GKSwstype" => "100")
end

# The versions of SwirlCFD, with its commit where it is known, and of Julia: the tables' first line.
function versions()
    code = """using SwirlCFD; d = pkgdir(SwirlCFD); print("SwirlCFD ", pkgversion(SwirlCFD));
              isdir(joinpath(d, ".git")) && print(" (", readchomp(`git -C \$d rev-parse --short=7 HEAD`), ")")"""
    return "# " * readchomp(`$(Base.julia_cmd()[1]) --project=$ROOT -e $code`) * ", Julia $VERSION, $(today())"
end

# Runs a study, showing what it prints as it comes and writing it to its table (<name>.part until
# the study ends without an error).
function print_tables(cmd, name)
    mkpath(TABLES)
    head = versions()
    path = joinpath(TABLES, name)
    rm(path * ".txt"; force = true)
    open(path * ".part", "w") do file
        println(file, head)
        open(cmd) do io
            for line in eachline(io; keep = true)
                print(line); flush(stdout)
                write(file, line); flush(file)
            end
        end
    end
    mv(path * ".part", path * ".txt"; force = true)
end

function run_case(name, runs = "")
    haskey(CASES, name) || error("cases.toml has no study $name")
    isempty(runs) && return print_tables(command(name), name)
    run(addenv(command(name), "RUNS_DIR" => RUNS, "RUN" => runs))
end

# ---- comparison

const NUMBER = r"(?<![\w.])[-+]?\d+(?:\.\d+)?(?:e[-+]?\d+)?"
const SECONDS = r"\d+(?:\.\d+)? ?s\b"                    # wall times

# The unit of a printed number's last digit.
function unit(s)
    m = match(r"^[-+]?\d+(?:\.(\d+))?(?:e([-+]?\d+))?$", s)
    return 10.0^((m[2] === nothing ? 0 : parse(Int, m[2])) - (m[1] === nothing ? 0 : length(m[1])))
end

function agree(a, b; rtol, atol)
    x, y = parse(Float64, a), parse(Float64, b)
    return abs(x - y) <= max(1.01 * max(unit(a), unit(b)), rtol * max(abs(x), abs(y)), atol)
end

# A table's lines without the versions, the wall times, what a case ignores and trailing blanks.
lines(file, ignore = nothing) = [rstrip(replace(l, SECONDS => "(time)", something(ignore, r"(?!)") => "(ignored)"))
                                 for l in eachline(file) if !startswith(l, "# SwirlCFD")]
words(line) = split(replace(line, NUMBER => " # "))                  # the text around the numbers

# The lines of two tables that differ, as pairs of the recorded one and the new one.
function differences(old, new; rtol = 1e-3, atol = 1e-9, ignore = nothing)
    a, b = lines(old, ignore), lines(new, ignore)
    length(a) == length(b) || return ["$(length(a)) lines" => "$(length(b)) lines"]
    return [x => y for (x, y) in zip(a, b) if x != y && !(words(x) == words(y) &&
            all(((p, q),) -> agree(p.match, q.match; rtol, atol), zip(eachmatch(NUMBER, x), eachmatch(NUMBER, y))))]
end

function compare(names)
    failed = 0
    for name in names
        old, new = joinpath(RESULTS, "$name.txt"), joinpath(TABLES, "$name.txt")
        case = CASES[name]
        if !isfile(new)
            println("- ❌ $name: no tables, its run failed or did not start")
        elseif !isfile(old)
            println("- 🆕 $name: nothing recorded yet")
            continue
        else
            ignore = haskey(case, "ignore") ? Regex(case["ignore"]) : nothing
            d = differences(old, new; rtol = get(case, "rtol", 1e-3), atol = get(case, "atol", 1e-9), ignore)
            isempty(d) && (println("- ✅ $name"); continue)
            println("- ❌ $name: $(length(d)) line(s) differ\n\n```diff")
            foreach(((x, y),) -> println("- ", x, "\n+ ", y), d)
            println("```")
        end
        failed += 1
        println()
    end
    println("\n$(length(names)) studies, $failed of them failed or with differences")
    return failed == 0
end

# ---- the workflow's jobs: those that run first and those that start from their runs

json(jobs) = "[" * join(("{\"name\":\"$name\",\"runs\":\"$runs\"}" for (name, runs) in jobs), ",") * "]"
function plan(names)
    first_jobs = [(name, runs) for name in names for runs in get(CASES[name], "runs", [""])]
    then_jobs = [(name, runs) for name in names for runs in get(CASES[name], "then", String[])]
    println("first=", json(first_jobs), "\nthen=", json(then_jobs))
end

function main(args)
    isempty(args) && (print(join(Iterators.takewhile(startswith("#"), eachline(@__FILE__)), "\n"), "\n"); return)
    task, rest = args[1], args[2:end]
    task == "run" && return run_case(rest...)
    names = matching(isempty(rest) ? "" : rest[1])
    isempty(names) && error("no study's name matches $(rest[1])")
    if task == "list"
        foreach(println, names)
    elseif task == "plan"
        plan(names)
    elseif task == "tables"
        failed = false
        for name in filter(in_runs, names)
            println("\n==== $name")
            try
                print_tables(addenv(command(name), "RUNS_DIR" => RUNS, "RUN" => "stored"), name)
            catch err
                err isa ProcessFailedException || rethrow()
                failed = true
            end
        end
        failed && exit(1)
    elseif task == "compare"
        compare(names) || exit(1)
    elseif task == "accept"
        mkpath(RESULTS)
        for name in names
            new = joinpath(TABLES, "$name.txt")
            isfile(new) && cp(new, joinpath(RESULTS, "$name.txt"); force = true)
        end
    else
        error("$task is none of list, run, tables, compare, accept and plan")
    end
end

abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS)
