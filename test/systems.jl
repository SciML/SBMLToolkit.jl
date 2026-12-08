using SBMLToolkit
using Catalyst, ModelingToolkit, SBML
using OrdinaryDiffEq
import Symbolics
using Test

cd(@__DIR__)
sbmlfile = joinpath("data", "reactionsystem_01.xml")
const IV = default_t()
@parameters k1, c1
@species s1(IV), s2(IV), s1s2(IV)

COMP1 = SBML.Compartment(
    "c1", true, 3, 2.0, "nl", nothing, nothing, nothing, nothing,
    SBML.CVTerm[]
)
SPECIES1 = SBML.Species(
    name = "s1", compartment = "c1", initial_amount = 1.0,
    substance_units = "substance", only_substance_units = true,
    boundary_condition = false, constant = false
)  # Todo: Maybe not support units in initial_concentration?
SPECIES2 = SBML.Species(
    name = "s2", compartment = "c1", initial_amount = 1.0,
    substance_units = "substance/nl", only_substance_units = false
)
KINETICMATH1 = SBML.MathIdent("k1")
KINETICMATH2 = SBML.MathApply("*", SBML.Math[SBML.MathIdent("k1"), SBML.MathIdent("s2")])
KINETICMATH3 = SBML.MathApply(
    "-",
    SBML.Math[
        SBML.MathApply(
            "*",
            SBML.Math[
                SBML.MathIdent("k1"),
                SBML.MathIdent("s1"),
            ]
        ),
        KINETICMATH1,
    ]
)
REACTION1 = SBML.Reaction(
    products = [
        SBML.SpeciesReference(species = "s1", stoichiometry = 1.0),
    ],
    kinetic_math = KINETICMATH1,
    reversible = false
)
REACTION2 = SBML.Reaction(
    reactants = [
        SBML.SpeciesReference(species = "s1", stoichiometry = 1.0),
    ],
    kinetic_math = KINETICMATH3,
    reversible = true
)
PARAM1 = SBML.Parameter(name = "k1", value = 1.0, constant = true)
MODEL1 = SBML.Model(
    parameters = Dict("k1" => PARAM1),
    compartments = Dict("c1" => COMP1),
    species = Dict("s1" => SPECIES1),
    reactions = Dict("r1" => REACTION1)
)  # PL: For instance in the compartments dict, we may want to enforce that key and compartment.name are identical
MODEL2 = SBML.Model(
    parameters = Dict("k1" => PARAM1),
    compartments = Dict("c1" => COMP1),
    species = Dict("s1" => SPECIES1),
    reactions = Dict("r3" => REACTION2)
)

# Test ReactionSystem constructor
rs = ReactionSystem(MODEL1)
@test isequal(
    Catalyst.get_eqs(rs),
    Catalyst.Reaction[Catalyst.Reaction(k1, nothing, [s1], nothing, [1.0])]
)
@test isequal(Catalyst.get_iv(rs), IV)
@test isequal(Catalyst.get_species(rs), [s1])
@test issetequal(Catalyst.get_ps(rs), [k1, c1])
@named rs = ReactionSystem(MODEL1)
isequal(nameof(rs), :rs)

rs = ReactionSystem(readSBML(sbmlfile))
@test isequal(
    Catalyst.get_eqs(rs),
    Catalyst.Reaction[
        Catalyst.Reaction(
            k1 / c1, [s1, s2], [s1s2], [1.0, 1.0],
            [1.0]
        ),
    ]
)
@test isequal(Catalyst.get_iv(rs), IV)
@test isequal(Catalyst.get_species(rs), [s1, s1s2, s2])
@test issetequal(Catalyst.get_ps(rs), [k1, c1])
@named rs = ReactionSystem(MODEL1)
isequal(nameof(rs), :rs)

rs = ReactionSystem(MODEL2)  # Contains reversible reaction
@test isequal(
    Catalyst.get_eqs(rs),
    Catalyst.Reaction[
        Catalyst.Reaction(
            k1, [s1], nothing,
            [1], nothing
        ),
        Catalyst.Reaction(
            k1, nothing, [s1],
            nothing, [1]
        ),
    ]
)
@test isequal(Catalyst.get_iv(rs), IV)
@test isequal(Catalyst.get_species(rs), [s1])
@test issetequal(Catalyst.get_ps(rs), [k1, c1])

if pkgversion(Catalyst) >= v"16"
    odesys_from_rs = Catalyst.ode_model(rs)
    @test odesys_from_rs isa ODESystem
    @test mtkcompile(odesys_from_rs) isa ODESystem
else
    odesys_from_rs = convert(ModelingToolkit.ODESystem, rs)
    @test odesys_from_rs isa ODESystem
    @test mtkcompile(odesys_from_rs) isa ODESystem
end

# Test ODESystem constructor
odesys = ODESystem(MODEL1)
trueeqs = Equation[default_time_deriv()(s1) ~ k1]
@test isequal(Catalyst.get_eqs(odesys), trueeqs)
@test isequal(Catalyst.get_iv(odesys), IV)
@test isequal(Catalyst.get_unknowns(odesys), [s1])
@test issetequal(ModelingToolkit.parameters_toplevel(odesys), [k1, c1])
u0 = [s1 => 1.0]
par = [k1 => 1.0, c1 => 2.0]
testdef = merge(Dict(u0), Dict(par))
if pkgversion(ModelingToolkit) >= v"11"
    initial_conditions = ModelingToolkit.initial_conditions(odesys)
    bindings = ModelingToolkit.bindings(odesys)
    @test all(
        isequal(Symbolics.wrap(initial_conditions[Symbolics.unwrap(k)]), v)
            for (k, v) in testdef
    )
    @test isempty(bindings)
else
    @test issubset(testdef, ModelingToolkit.defaults(odesys))
end
@named odesys = ODESystem(MODEL1)
isequal(nameof(odesys), :odesys)
@test mtkcompile(odesys) isa ODESystem

odesys = ODESystem(readSBML(sbmlfile))
m = readSBML(sbmlfile)
trueeqs = Equation[
    default_time_deriv()(s1) ~ -((k1 * s1 * s2) / c1),
    default_time_deriv()(s1s2) ~ (k1 * s1 * s2) / c1,
    default_time_deriv()(s2) ~ -((k1 * s1 * s2) / c1),
]
@test isequal(Catalyst.get_eqs(odesys), trueeqs)
@test isequal(Catalyst.get_iv(odesys), IV)
@test isequal(Catalyst.get_unknowns(odesys), [s1, s1s2, s2])
@test issetequal(ModelingToolkit.parameters_toplevel(odesys), [k1, c1])
u0 = [s1 => 2 * 1.0, s2 => 2 * 1.0, s1s2 => 2 * 1.0]
par = [k1 => 1.0, c1 => 2.0]
testdef = merge(Dict(u0), Dict(par))
if pkgversion(ModelingToolkit) >= v"11"
    initial_conditions = ModelingToolkit.initial_conditions(odesys)
    bindings = ModelingToolkit.bindings(odesys)
    @test all(
        isequal(Symbolics.wrap(initial_conditions[Symbolics.unwrap(k)]), v)
            for (k, v) in testdef
    )
    @test isempty(bindings)
else
    @test issubset(testdef, ModelingToolkit.defaults(odesys))
end
@named odesys = ODESystem(MODEL1)
isequal(nameof(odesys), :odesys)

prob = ODEProblem(odesys, [], [0.0, 1.0])
@test prob isa ODEProblem
override_prob = ODEProblem(odesys, [k1 => 2.0], [0.0, 1.0])
@test override_prob.ps[k1] == 2.0

# # Test ODEProblem
# oprob = ODEProblem(ODESystem(MODEL1), [], [0.0, 1.0], [])
# sol = solve(oprob, Tsit5())
# @test isapprox(sol.u, [[1.0], [2.0]])

# @test_nowarn ODEProblem(ODESystem(readSBML(sbmlfile)), [], [0.0, 1.0], [])

# Test get_mappings
u0map, parammap, initial_assignment_map = SBMLToolkit.get_mappings(MODEL1)
u0map_true = [s1 => 1.0]
parammap_true = [k1 => 1.0, c1 => 2.0]
initial_assignment_map_true = Pair[]
@test isequal(u0map, u0map_true)
@test isequal(parammap, parammap_true)
@test isequal(initial_assignment_map, initial_assignment_map_true)

p = SBML.Parameter(name = "k2", value = 1.0, constant = false)
m = SBML.Model(
    parameters = Dict("k2" => p),
    rules = SBML.Rule[SBML.RateRule("k2", KINETICMATH2)]
)
u0map, parammap, initial_assignment_map = SBMLToolkit.get_mappings(m)
u0map_true = [SBMLToolkit.create_var("k2", IV; isbcspecies = true) => 1.0]
@test isequal(u0map, u0map_true)
@test Catalyst.isbc(first(u0map[1]))

p = SBML.Parameter(name = "k2", value = nothing, constant = true)
ia = Dict("k2" => KINETICMATH1)
m = SBML.Model(
    parameters = Dict("k1" => PARAM1, "k2" => p),
    initial_assignments = ia
)
u0map, parammap, initial_assignment_map = SBMLToolkit.get_mappings(m)
parammap_true = [k1 => 1.0, SBMLToolkit.create_var("k2") => k1]
initial_assignment_map_true = [SBMLToolkit.create_var("k2") => k1]
@test isequal(parammap, parammap_true)
@test isequal(initial_assignment_map, initial_assignment_map_true)
if pkgversion(Catalyst) >= v"16"
    rs = ReactionSystem(m)
    initial_conditions = ModelingToolkit.initial_conditions(rs)
    bindings = ModelingToolkit.bindings(rs)
    k2 = first(parammap_true[2])
    @test isequal(Symbolics.wrap(initial_conditions[Symbolics.unwrap(k1)]), 1.0)
    @test isequal(Symbolics.wrap(bindings[Symbolics.unwrap(k2)]), k1)
end

m = SBML.Model(
    species = Dict("s2" => SPECIES2),
    rules = SBML.Rule[SBML.AlgebraicRule(KINETICMATH2)]
)
u0map, parammap, initial_assignment_map = SBMLToolkit.get_mappings(m)
Catalyst.isbc(first(u0map[1]))

# Test get_netstoich
r = SBML.Reaction(
    reactants = [SBML.SpeciesReference(species = "s1", stoichiometry = 1.0)],
    kinetic_math = KINETICMATH1,
    reversible = false
)
ns = SBMLToolkit.netstoich("s1", r)
@test isequal(ns, -1)

r = SBML.Reaction(
    reactants = [SBML.SpeciesReference(species = "s1", stoichiometry = 1.0)],
    products = [SBML.SpeciesReference(species = "s1", stoichiometry = 2.0)],
    kinetic_math = KINETICMATH1,
    reversible = false
)
ns = SBMLToolkit.netstoich("s1", r)
@test isequal(ns, 1)

# Test checksupport_file
@test_nowarn SBMLToolkit.checksupport_file(sbmlfile)
@test_throws ErrorException SBMLToolkit.checksupport_file(
    joinpath(
        "data",
        "unsupported.sbml"
    )
)

# Test checksupport_string
@test_nowarn SBMLToolkit.checksupport_string("all good <reaction")
@test_throws ErrorException SBMLToolkit.checksupport_string("contains </delay>")

# Test convenience functions
@test readSBML(sbmlfile, DefaultImporter()) isa SBML.Model
@test readSBML(sbmlfile, ReactionSystemImporter()) isa ReactionSystem
@test readSBML(sbmlfile, ODESystemImporter()) isa ODESystem

@testset "Standalone SBML imports" begin
    model = readSBML(sbmlfile, DefaultImporter())
    for sys in (
            ReactionSystem(model), readSBML(sbmlfile, ReactionSystemImporter()),
            ODESystem(model), readSBML(sbmlfile, ODESystemImporter()),
        )
        @test ModelingToolkit.iscomplete(sys)
        @test ODEProblem(sys, [], (0.0, 1.0)) isa ODEProblem
    end
end

@testset "Deferred SBML completion" begin
    rs = readSBML(sbmlfile, ReactionSystemImporter(); name = :child, complete_system = false)
    @test nameof(rs) == :child
    @test !ModelingToolkit.iscomplete(rs)

    xml = replace(read(sbmlfile, String), "size=\"2\"" => "size=\"4\"")
    model = readSBMLFromString(xml)
    left = readSBML(sbmlfile, ODESystemImporter(); name = :left, complete_system = false)
    right = ODESystem(model; name = :right, complete_system = false)
    @test !ModelingToolkit.iscomplete(left)
    @test !ModelingToolkit.iscomplete(right)
    @test !isequal(left.s1, right.s1)

    @variables z(IV) = 0.0
    Dz = default_time_deriv()(z)
    @named coupled = ModelingToolkit.System([Dz ~ right.s1 - left.s1], IV; systems = [left, right])
    sys = mtkcompile(coupled)
    times = 0:0.25:1
    prob = ODEProblem(sys, [], (0.0, 1.0))
    @test prob.ps[left.c1] == 2.0
    @test prob.ps[right.c1] == 4.0
    sol = solve(prob, Tsit5(); saveat = times, abstol = 1.0e-10, reltol = 1.0e-10)
    @test successful_retcode(sol)
    @test sol.t == times
    @test sol[left.s1] ≈ 2 ./ (1 .+ times)
    @test sol[right.s1] ≈ 4 ./ (1 .+ times)
    @test sol[z] ≈ 2 .* log1p.(times)
end

@testset "Optional zero ODEs" begin
    model = SBML.Model(
        parameters = MODEL1.parameters, compartments = MODEL1.compartments,
        species = merge(MODEL1.species, Dict("s2" => SPECIES2)), reactions = MODEL1.reactions
    )
    ds2 = default_time_deriv()(s2)
    @test any(isequal(ds2 ~ 0), equations(ODESystem(model)))
    @test !any(eq -> isequal(eq.lhs, ds2), equations(ODESystem(model; include_zero_odes = false)))
end

@testset "Assignment rule follows initial-value override" begin
    model = SBML.Model(
        compartments = Dict("c1" => SBML.Compartment(size = 1.0, constant = true)),
        species = Dict("s1" => SPECIES1),
        parameters = Dict("lambda" => SBML.Parameter(value = 999.0, constant = false)),
        reactions = Dict(
            "r1" => SBML.Reaction(
                products = [SBML.SpeciesReference(species = "s1", stoichiometry = 1.0)],
                kinetic_math = SBML.MathIdent("lambda"), reversible = false
            )
        ),
        rules = SBML.Rule[
            SBML.AssignmentRule(
                "lambda", SBML.MathApply("*", SBML.Math[SBML.MathVal(2.0), SBML.MathIdent("s1")])
            ),
        ]
    )
    sys = mtkcompile(ODESystem(model))
    prob = ODEProblem(sys, [sys.s1 => 3.0], (0.0, 1.0))
    sol = solve(prob, Rodas5P())
    @test successful_retcode(sol)
    @test sol[sys.lambda][1] == 6.0
end

@testset "Rate rule and event reset preserve the ODE trajectory" begin
    file = joinpath(@__DIR__, "data", "rate_rule_event_reset.xml")
    rs = readSBML(file, ReactionSystemImporter())
    @test length(Catalyst.get_eqs(rs)) == 3
    sys = mtkcompile(readSBML(file, ODESystemImporter()))
    times = [2.2, 2.4, 4.5, 4.7, 5.0]
    prob = ODEProblem(sys, [], (0.0, 5.0))
    sol = solve(prob, Tsit5(); saveat = times, abstol = 1.0e-11, reltol = 1.0e-11)

    @test successful_retcode(sol)
    for t in times
        n = floor(Int, t / log(10))
        s1 = exp(-(t - n * log(10)))
        s2 = 1 + 0.9n - s1
        p = n == 0 ? t : 1 + t - n * log(10)
        @test isapprox(sol(t; idxs = sys.S1), s1; atol = 1.0e-8, rtol = 0)
        @test isapprox(sol(t; idxs = sys.S2), s2; atol = 1.0e-8, rtol = 0)
        @test isapprox(sol(t; idxs = sys.p), p; atol = 1.0e-8, rtol = 0)
    end
end

@testset "Species rate rule in a growing compartment with a reset" begin
    file = joinpath(@__DIR__, "data", "growing_compartment_event_reset.xml")
    sys = mtkcompile(readSBML(file, ODESystemImporter()))
    times = [0.5, 1.5]
    prob = ODEProblem(sys, [], (0.0, 2.0))
    sol = solve(prob, Tsit5(); saveat = times, abstol = 1.0e-11, reltol = 1.0e-11)

    @test successful_retcode(sol)
    @test isapprox(sol(0.5; idxs = sys.cell), 2.5; atol = 1.0e-8, rtol = 0)
    @test isapprox(sol(1.5; idxs = sys.cell), 1.5; atol = 1.0e-8, rtol = 0)
    @test isapprox(sol(0.5; idxs = sys.S), 3.75; atol = 5.0e-12, rtol = 0)
    # The reset preserves amount 6 and raises the concentration from 2 to 6.
    @test isapprox(sol(1.5; idxs = sys.S), 9.75; atol = 5.0e-12, rtol = 0)
end

@testset "Event assignments use the values from before the event" begin
    file = joinpath(@__DIR__, "data", "event_pre_event_values.xml")
    times = [0.5, 1.5, 2.5, 3.0]
    a_before_swap = (10 * exp(-1) + 10) * exp(-1)
    b_before_swap = 4 * exp(-1)
    a_true = [
        10 * exp(-0.5), (10 * exp(-1) + 10) * exp(-0.5),
        b_before_swap * exp(-0.5), b_before_swap * exp(-1),
    ]
    b_true = [
        4 * exp(-0.25), 4 * exp(-0.75),
        a_before_swap * exp(-0.25), a_before_swap * exp(-0.5),
    ]

    for sys in (
            mtkcompile(readSBML(file, ODESystemImporter())),
            mtkcompile(ode_model(readSBML(file, ReactionSystemImporter()))),
        )
        prob = ODEProblem(sys, [], (0.0, 3.0))
        sol = solve(prob, Tsit5(); saveat = times, abstol = 1.0e-11, reltol = 1.0e-11)

        @test successful_retcode(sol)
        for (t, a, b) in zip(times, a_true, b_true)
            @test isapprox(sol(t; idxs = sys.A), a; atol = 1.0e-8, rtol = 0)
            @test isapprox(sol(t; idxs = sys.B), b; atol = 1.0e-8, rtol = 0)
        end
    end
end

@testset "Event assignments use concentrations and the new compartment size" begin
    xml = read(joinpath(@__DIR__, "data", "growing_compartment_event_reset.xml"), String)
    mathml(x) = "<math xmlns=\"http://www.w3.org/1998/Math/MathML\">$x</math>"
    assignment((v, x)) = "<eventAssignment variable=\"$v\">$(mathml(x))</eventAssignment>"
    s_plus_one = "<apply><plus/><ci>S</ci><cn>1</cn></apply>"
    cases = [
        (assignments = [("cell", "<cn>1</cn>"), ("S", "<cn>5</cn>")], cell = 1.5, amount = 8.25),
        (assignments = [("cell", "<ci>S</ci>"), ("S", "<cn>5</cn>")], cell = 2.5, amount = 13.75),
        (assignments = [("cell", "<cn>1</cn>"), ("S", s_plus_one)], cell = 1.5, amount = 5.25),
    ]
    for case in cases, order in (case.assignments, reverse(case.assignments))
        evas = join(assignment.(order))
        file = tempname() * ".xml"
        write(
            file,
            replace(
                xml,
                r"<listOfEventAssignments>.*</listOfEventAssignments>"s =>
                    "<listOfEventAssignments>$evas</listOfEventAssignments>",
            ),
        )
        for sys in (
                mtkcompile(readSBML(file, ODESystemImporter())),
                mtkcompile(ode_model(readSBML(file, ReactionSystemImporter()))),
            )
            prob = ODEProblem(sys, [], (0.0, 2.0))
            sol = solve(prob, Tsit5(); saveat = [1.5], abstol = 1.0e-11, reltol = 1.0e-11)

            @test successful_retcode(sol)
            @test isapprox(sol(1.5; idxs = sys.cell), case.cell; atol = 1.0e-8, rtol = 0)
            @test isapprox(sol(1.5; idxs = sys.S), case.amount; atol = 1.0e-8, rtol = 0)
        end
    end
end

@testset "Events keep unassigned rule inputs at their values" begin
    mathml(x) = "<math xmlns=\"http://www.w3.org/1998/Math/MathML\">$x</math>"
    xml = replace(
        read(joinpath(@__DIR__, "data", "growing_compartment_event_reset.xml"), String),
        "<listOfRules>" =>
            "<listOfParameters><parameter id=\"x\" constant=\"false\"/></listOfParameters><listOfRules>",
        "</listOfRules>" =>
            "<assignmentRule variable=\"x\">$(mathml("<ci>S</ci>"))</assignmentRule></listOfRules>",
        r"<listOfEventAssignments>.*</listOfEventAssignments>"s =>
            "<listOfEventAssignments><eventAssignment variable=\"S\">$(mathml("<cn>5</cn>"))</eventAssignment></listOfEventAssignments>",
    )
    file = tempname() * ".xml"
    write(file, xml)
    for sys in (
            mtkcompile(readSBML(file, ODESystemImporter())),
            mtkcompile(ode_model(readSBML(file, ReactionSystemImporter()))),
        )
        prob = ODEProblem(sys, [], (0.0, 2.0))
        sol = solve(prob, Tsit5(); saveat = [1.5], abstol = 1.0e-11, reltol = 1.0e-11)

        @test successful_retcode(sol)
        @test isapprox(sol(1.5; idxs = sys.cell), 3.5; atol = 1.0e-8, rtol = 0)
        @test isapprox(sol(1.5; idxs = sys.S), 19.25; atol = 1.0e-8, rtol = 0)
        @test isapprox(sol(1.5; idxs = sys.x), 5.5; atol = 1.0e-8, rtol = 0)
    end
end
