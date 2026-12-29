# The quick checks: every folder of validation/ has a README.md and a test.jl, a coarse version of its
# study that takes seconds, not hours. Each runs in a module of its own, so that the cases' helper
# functions cannot collide, and in a test set that counts what it records, so that a check that runs
# no tests fails. verify.jl's comparison and cases.toml are tested too.
#
#   julia --project=test test/runtests.jl              every check
#   TEST_PART=1/4 julia --project=test test/runtests.jl   the first of four parts that take about as long
#   THOROUGH=1 ...                                     with the longer comparisons some checks have
using Test, SwirlCFD
include(joinpath(@__DIR__, "..", "verify.jl"))

const VALIDATION = joinpath(ROOT, "validation")
validation_cases() = filter(c -> isdir(joinpath(VALIDATION, c)), sort(readdir(VALIDATION)))

# The seconds each takes on CI's Linux runners, to balance the parts; one not listed counts as 30.
const SECONDS_TAKEN = Dict("backward_facing_step" => 24, "capillary_wave" => 40, "cavity_hopf" => 7, "cubic_cavity" => 14,
    "cylinder_channel" => 25, "dam_break" => 20, "differentially_heated_cavity" => 28, "dipole_wall" => 7,
    "exact_solutions" => 46, "free_shear_flows" => 10, "interface_advection" => 17, "les_channel" => 18,
    "lid_driven_cavity" => 30, "mixed_convection" => 31, "non_newtonian_cavity" => 20, "rayleigh_benard" => 34,
    "rayleigh_taylor" => 10, "rising_bubble" => 125, "static_drop" => 100, "tall_cavity" => 23,
    "turbulent_backward_step" => 18, "turbulent_channel" => 50, "turbulent_tall_cavity" => 25)

# The cases of part k of n: each, the longest first, goes to the part with the least to do so far.
function part(k, n)
    parts, totals = [String[] for _ in 1:n], zeros(n)
    for c in sort(validation_cases(); by = c -> (-get(SECONDS_TAKEN, c, 30), c))
        j = argmin(totals)
        push!(parts[j], c)
        totals[j] += get(SECONDS_TAKEN, c, 30)
    end
    return parts[k]
end
const PART, PARTS = parse.(Int, split(get(ENV, "TEST_PART", "1/1"), '/'))

mutable struct CountingTestSet <: Test.AbstractTestSet
    inner::Test.DefaultTestSet
    count::Int
end
CountingTestSet(desc; kw...) = CountingTestSet(Test.DefaultTestSet(desc; kw...), 0)
Test.record(ts::CountingTestSet, t) = (ts.count += 1; Test.record(ts.inner, t))
Test.finish(ts::CountingTestSet) = Test.finish(ts.inner)

@testset verbose = true "SwirlCFD-Verification" begin
    PART == 1 && include("test_verify.jl")
    @test sort(reduce(vcat, (part(k, PARTS) for k in 1:PARTS))) == validation_cases()
    @testset CountingTestSet verbose = true "$case" for case in part(PART, PARTS)
        @test isfile(joinpath(VALIDATION, case, "README.md"))
        ts = Test.get_testset()
        before = ts.count
        m = Core.eval(Main, :(module $(Symbol("Case_", case)) end))
        Base.include(m, joinpath(VALIDATION, case, "test.jl"))
        @test ts.count > before                       # the check ran tests of its own
    end
end
