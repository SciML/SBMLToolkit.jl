using CSV: CSV
using DataFrames: DataFrame
using Downloads: Downloads
using ModelingToolkit: is_parameter, mtkcompile
using OrdinaryDiffEq: ODEProblem, ReturnCode, Rodas5P, SciMLBase, solve, successful_retcode
using SBMLToolkit: SBMLToolkit, ODESystem, readSBMLFromString
using Sundials: CVODE_BDF
using Test

const case_ids = [
    7,  # boundary_condition
    22,  # non-integer stoichiometry
    23,  # species with constant=boundaryCondition="true"
    26,  # single event and a successful report row
    38,  # assignment-rule observable
    41,  # events
    140,  # compartment size overridden with assignmentRule
    170,  # Model using parameters and rules only
    172,  # Rate rule and event assignment on the same parameter
    325,  # One reactions and two rate rules with four species in a 2D compartment
    679,  # Initial value calculated by assignmentRule in compartment of non-unit size    # 1208, # Non-hOSU species with rateRule in variable compartment -> require MTK fix.
    944,  # Non-constant parameter as target of event_assignment
]

const fixture_revision = "bbcbc80c4daec79fea301299f981746408a1742b"

function read_semantic_fixture(case; download = Downloads.download)
    base = "https://raw.githubusercontent.com/sbmlteam/sbml-test-suite/$fixture_revision/cases/semantic/$case/$case"
    xml = joinpath(@__DIR__, "data", "$case-sbml-l3v2.xml")
    sbml = if isfile(xml)
        read(xml, String)
    else
        String(take!(download("$base-sbml-l3v2.xml", IOBuffer())))
    end
    settings = download("$base-settings.txt", IOBuffer())
    reference = CSV.read(seekstart(download("$base-results.csv", IOBuffer())), DataFrame)
    fields = Dict{String, String}()
    for line in eachline(seekstart(settings))
        occursin(':', line) || continue
        key, value = split(line, ':'; limit = 2)
        fields[strip(key)] = strip(value)
    end
    return sbml, fields, reference
end

function semantic_trajectory(sol, system, model, expected, concentrations)
    # Callback saves can add points and repeat timestamps. The last value is post-event.
    indices = [searchsortedlast(sol.t, time) for time in expected.time]
    all(i -> i > 0, indices) && sol.t[indices] == expected.time ||
        error("The solution did not save every reference time")

    function sample(name)
        symbol = Symbol(name)
        return is_parameter(system, symbol) ? fill(sol.ps[symbol], length(indices)) :
            sol[symbol, indices]
    end

    actual = DataFrame()
    for name in names(expected)
        if name == "time"
            actual[!, name] = sol.t[indices]
            continue
        end
        values = sample(name)
        if name in concentrations
            values = values ./ sample(model.species[name].compartment)
        end
        actual[!, name] = values
    end
    return actual
end

function matches_semantic_reference(actual, expected, absolute, relative)
    names(actual) == names(expected) && actual.time == expected.time || return false
    return all(names(expected)) do name
        name == "time" && return true
        all(zip(actual[!, name], expected[!, name])) do (value, reference)
            isfinite(value) && isfinite(reference) &&
                abs(value - reference) <= absolute + relative * abs(reference)
        end
    end
end

function verify_semantic_case(case, logdir; download = Downloads.download, solver = solve)
    sbml, settings, reference = read_semantic_fixture(case; download)
    SBMLToolkit.checksupport_string(sbml)
    model = readSBMLFromString(sbml, SBMLToolkit.importdefaults)
    system = mtkcompile(ODESystem(model))
    prob = ODEProblem(
        system, Pair[], (parse(Float64, settings["start"]), reference.time[end]);
        saveat = reference.time
    )
    algorithm = case in ("00170", "00325") ? Rodas5P() : CVODE_BDF()
    absolute = parse(Float64, settings["absolute"])
    relative = parse(Float64, settings["relative"])
    # Event localization and accumulated error need headroom below the fixture tolerances.
    sol = solver(prob, algorithm; abstol = absolute / 1000, reltol = relative / 1000)
    retcode = string(sol.retcode)
    successful_retcode(sol) || return (; case, res = false, diffeq_retcode = retcode)

    concentrations = strip.(split(settings["concentration"], ','; keepempty = false))
    actual = semantic_trajectory(sol, system, model, reference, concentrations)
    CSV.write(joinpath(logdir, "SBMLTk_$case.csv"), actual)
    res = matches_semantic_reference(actual, reference, absolute, relative)
    return (; case, res, diffeq_retcode = retcode)
end

function verify_semantic_cases(cases, logdir; download = Downloads.download, solver = solve)
    report = DataFrame(case = String[], res = Bool[], diffeq_retcode = String[])
    for case in cases
        push!(report, verify_semantic_case(case, logdir; download, solver))
    end
    CSV.write(joinpath(logdir, "test_suite_$(first(cases))-$(last(cases)).csv"), report)
    return report
end

@testset "Semantic cases" begin
    cases = lpad.(string.(case_ids), 5, '0')
    logdir = mktempdir(mkpath(joinpath(@__DIR__, "logs")); prefix = "semantic-", cleanup = false)
    @info "Semantic test reports" logdir
    report = verify_semantic_cases(cases, logdir)
    for row in eachrow(report)
        @testset "Case $(row.case)" begin
            @test row.res
        end
    end

    written = CSV.read(joinpath(logdir, "test_suite_00007-00944.csv"), DataFrame; types = String)
    @test only(written.diffeq_retcode[written.case .== "00026"]) == "Success"
    @test only(report.res[report.case .== "00038"])
    observable = CSV.read(joinpath(logdir, "SBMLTk_00038.csv"), DataFrame)
    @test "S3" in names(observable)

    unsuccessful(args...; kwargs...) =
        SciMLBase.solution_new_retcode(solve(args...; kwargs...), ReturnCode.MaxIters)
    mktempdir() do failure_logdir
        failed = only(eachrow(verify_semantic_cases(["00026"], failure_logdir; solver = unsuccessful)))
        @test !failed.res
        @test failed.diffeq_retcode == "MaxIters"
        filename = "test_suite_00026-00026.csv"
        @test readdir(failure_logdir) == [filename]
        written_failure = CSV.read(joinpath(failure_logdir, filename), DataFrame; types = String)
        @test Tuple(only(eachrow(written_failure))) == ("00026", "false", "MaxIters")
    end
end

@testset "Semantic reference validation" begin
    expected = DataFrame(time = [0.0, 1000.0], S1 = [1.0, 2.0], S3 = [0.0, 0.0])
    wrong = DataFrame(time = expected.time, S1 = [0.0, 0.0], S3 = expected.S3)
    @test !matches_semantic_reference(wrong, expected, 1.0e-9, 3.0e-2)
    @test !matches_semantic_reference(expected[:, ["time", "S1"]], expected, 1.0e-9, 3.0e-2)
    @test !matches_semantic_reference(expected[[2, 1], :], expected, 1.0e-9, 3.0e-2)
    wrong_observable = copy(expected)
    wrong_observable.S3[2] = 1.0
    @test !matches_semantic_reference(wrong_observable, expected, 1.0e-9, 3.0e-2)
    wrong_time = copy(expected)
    wrong_time.time[2] += 1.0e-6
    @test !matches_semantic_reference(wrong_time, expected, 1.0e-9, 3.0e-2)
    reordered = expected[:, ["S1", "time", "S3"]]
    @test matches_semantic_reference(reordered, reordered, 1.0e-9, 3.0e-2)
    @test !matches_semantic_reference(wrong[:, names(reordered)], reordered, 1.0e-9, 3.0e-2)

    negative_reference = DataFrame(time = [0.0], S1 = [-4.0])
    at_limit = DataFrame(time = [0.0], S1 = [-3.5])
    outside_limit = DataFrame(time = [0.0], S1 = [-3.375])
    @test matches_semantic_reference(at_limit, negative_reference, 0.25, 0.0625)
    @test !matches_semantic_reference(outside_limit, negative_reference, 0.25, 0.0625)

    for (case, suffix) in (("00007", "-sbml-l3v2.xml"), ("00026", "-settings.txt"), ("00026", "-results.csv"))
        function unavailable(url, io)
            @test occursin("/$fixture_revision/", url)
            if endswith(url, suffix)
                response = Downloads.Response(nothing, url, 0, "", Pair{String, String}[])
                throw(Downloads.RequestError(url, 6, "Could not resolve host", response))
            end
            write(io, "start: 0\nabsolute: 0.0001\nrelative: 0.0001\nconcentration:\n")
            return io
        end

        mktempdir() do logdir
            @test_throws Downloads.RequestError verify_semantic_cases([case], logdir; download = unavailable)
            @test isempty(readdir(logdir))
        end
    end
end
