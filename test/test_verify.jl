# verify.jl's comparison of tables, and cases.toml.
@testset "agreement of numbers" begin
    tight = (rtol = 0.0, atol = 0.0)
    @test unit("12") == 1 && unit("-0.25") ≈ 0.01 && unit("1.5e-3") ≈ 1e-4
    @test agree("1.234", "1.235"; tight...) && !agree("1.234", "1.236"; tight...)
    @test agree("3.18e-3", "3.19e-3"; tight...) && !agree("3.18e-3", "3.21e-3"; tight...)
    @test agree("1000.00", "1000.90"; rtol = 1e-3, atol = 0.0)
    @test agree("1.2e-14", "4.4e-14"; rtol = 0.0, atol = 1e-9)
    @test agree("-0.00", "0.00"; tight...)
end

@testset "comparison of tables" begin
    mktempdir() do dir
        file(name, text) = (path = joinpath(dir, name); write(path, text); path)
        old = file("old", "# SwirlCFD 0.9.0, Julia 1.12.3, 2026-12-29\nRe = 100  u 0.1234 x1 (12 s)\nN = 32   –   1.0e-3\n")
        new = file("new", "# SwirlCFD 0.10.0, Julia 1.12.3, 2027-01-01\nRe = 100  u 0.1235 x1 (340 s)  \nN = 32   –   1.0e-3\n")
        @test isempty(differences(old, new))
        @test isempty(differences(old, old))
        worse = file("worse", replace(read(new, String), "0.1235" => "0.1243"))
        @test length(differences(old, worse)) == 1
        @test isempty(differences(old, worse; rtol = 0.01))
        @test length(differences(old, file("nan", replace(read(new, String), "1.0e-3" => "NaN")))) == 1
        @test length(differences(old, file("short", "Re = 100\n"))) == 1
    end
end

@testset "cases.toml" begin
    scripts = [case["script"] for case in values(CASES)]
    @test all(isfile(joinpath(ROOT, s)) for s in scripts)
    @test all(issubset(keys(case), ("script", "args", "runs", "then", "rtol", "atol", "ignore")) for case in values(CASES))
    # every study is in it, but for the one that measures times
    studies = [relpath(joinpath(dir, f), ROOT) for top in ("validation", "convergence") for (dir, _, files) in walkdir(joinpath(ROOT, top))
               for f in files if endswith(f, ".jl") && !(f in ("helpers.jl", "test.jl", "common.jl", "dgsem.jl", "runs.jl"))]
    @test setdiff(studies, scripts) == [joinpath("convergence", "time_schemes.jl")]
    @test all(in(first.(splitext.(readdir(RESULTS)))), matching("")) broken = isempty(filter(endswith(".txt"), readdir(RESULTS)))
end

# The READMEs' links to files and figures here; the figures a script writes to output/ are not kept.
@testset "the READMEs' links" begin
    readmes = [joinpath(dir, "README.md") for (dir, _, files) in walkdir(ROOT) if "README.md" in files &&
               first(splitpath(relpath(dir, ROOT))) in (".", "validation", "convergence")]
    links = [(file, first(split(m[1], '#'))) for file in readmes
             for m in eachmatch(r"\]\((?!https?:|#)([^)\s]+)\)", read(file, String))]
    @test length(readmes) >= 26 && length(links) >= 50
    for (file, link) in links
        path = relpath(normpath(joinpath(dirname(file), link)), ROOT)
        @test ispath(joinpath(ROOT, path)) && first(splitpath(path)) != "output"
    end
end

# What a case ignores is not compared; the rest still is.
@testset "what is ignored" begin
    old, new, worse = (joinpath(mktempdir(), "t.txt") for _ in 1:3)
    write(old, "U 15.08  -3.8%\n")
    write(new, "U 15.10  +0.2%\n")
    write(worse, "U 19.10  +0.2%\n")
    ignore = r"[-+]?\d+\.\d+%"
    @test !isempty(differences(old, new; rtol = 0.15)) && isempty(differences(old, new; rtol = 0.15, ignore))
    @test length(differences(old, worse; rtol = 0.15, ignore)) == 1
end
