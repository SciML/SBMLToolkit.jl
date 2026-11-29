using SBML: SBML, readSBML, readSBMLFromString, set_level_and_version, writeSBML
using SBMLToolkit
using Test

@testset "SimBiology display labels" begin
    @testset "SimBiology export" begin
        path = joinpath(@__DIR__, "data", "simpleModel.sbml")
        model = readSBML(path, set_level_and_version(3, 2))
        labeled = SBMLToolkit.fix_simbio_names(model)
        @test Set(s.name for s in values(labeled.species)) == Set(["unnamed₊A", "unnamed₊B"])
        @test keys(labeled.species) == keys(model.species)
        @test Set(s.name for s in values(model.species)) == Set(["A", "B"])

        reaction_id = only(keys(model.reactions))
        source = model.reactions[reaction_id]
        roundtrip = readSBMLFromString(writeSBML(labeled)).reactions[reaction_id]
        @test keys(roundtrip.kinetic_parameters) == keys(source.kinetic_parameters)
        @test SBML.interpret_math(
            roundtrip.kinetic_math;
            map_ident = x -> haskey(roundtrip.kinetic_parameters, x.id) ?
                roundtrip.kinetic_parameters[x.id].value : model.species[x.id].initial_concentration
        ) == 5.0
    end

    @testset "Duplicate names preserve IDs and references" begin
        species(name) = SBML.Species(;
            name, compartment = "c", initial_amount = 1.0,
            boundary_condition = false, constant = false, only_substance_units = true
        )
        participant(id) = SBML.SpeciesReference(; species = id, stoichiometry = 1.0, constant = true)
        difference = SBML.MathApply("-", SBML.Math[SBML.MathIdent("p2"), SBML.MathIdent("p1")])
        model = SBML.Model(;
            compartments = Dict("c" => SBML.Compartment(; name = "cell", size = 1.0, constant = true)),
            species = Dict("s1" => species("A"), "s2" => species("A")),
            parameters = Dict(
                "p1" => SBML.Parameter(; name = "p", value = 2.0, constant = true),
                "p2" => SBML.Parameter(; name = "p", value = 3.0, constant = true),
                "q" => SBML.Parameter(; name = "balance", value = 1.0, constant = false)
            ),
            reactions = Dict(
                "r" => SBML.Reaction(;
                    name = "conversion", reactants = [participant("s1")], products = [participant("s2")],
                    kinetic_math = difference, reversible = false
                )
            ),
            rules = [SBML.AlgebraicRule(SBML.MathApply("-", SBML.Math[SBML.MathIdent("q"), difference]))]
        )
        source_xml = writeSBML(model)
        labeled = SBMLToolkit.fix_simbio_names(model)
        @test writeSBML(model) == source_xml
        @test labeled.reactions["r"].reactants !== model.reactions["r"].reactants
        @test labeled.reactions["r"].products !== model.reactions["r"].products
        @test labeled.rules !== model.rules
        @test writeSBML(SBMLToolkit.fix_simbio_names(model)) == writeSBML(labeled)

        for checked in (labeled, readSBMLFromString(writeSBML(labeled)))
            @test keys(checked.compartments) == Set(["c"])
            @test keys(checked.species) == Set(["s1", "s2"])
            @test all(s -> s.name == "cell₊A" && s.compartment == "c", values(checked.species))
            @test keys(checked.parameters) == Set(["p1", "p2", "q"])
            @test checked.parameters["p1"].name == checked.parameters["p2"].name == "p"
            @test keys(checked.reactions) == Set(["r"])
            reaction = checked.reactions["r"]
            @test only(reaction.reactants).species == "s1"
            @test only(reaction.products).species == "s2"
            @test reaction.kinetic_math.fn == "-"
            @test [x.id for x in reaction.kinetic_math.args] == ["p2", "p1"]
            value(x) = checked.parameters[x.id].value
            @test SBML.interpret_math(reaction.kinetic_math; map_ident = value) == 1.0
            @test SBML.interpret_math(only(checked.rules).math; map_ident = value) == 0.0
        end
    end
end
