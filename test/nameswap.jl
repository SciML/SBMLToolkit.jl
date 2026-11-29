using SBML: SBML, readSBML, readSBMLFromString, set_level_and_version, writeSBML
using SBMLToolkit
using Test

@testset "SimBiology display labels" begin
    @testset "SimBiology export" begin
        path = joinpath(@__DIR__, "data", "simpleModel.sbml")
        model = readSBML(path, set_level_and_version(3, 2))
        labeled = SBMLToolkit.fix_simbio_names(model)
        expected_labels = Dict(
            "mw31016a43_49a9_41bf_8a3f_346484470a6e" => "unnamed₊A",
            "mw6966d9de_9719_43d5_8fbe_40a117eee9c7" => "unnamed₊B"
        )
        @test Dict(id => species.name for (id, species) in labeled.species) == expected_labels
        @test keys(labeled.species) == keys(model.species)
        @test Set(s.name for s in values(model.species)) == Set(["A", "B"])

        reaction_id = only(keys(model.reactions))
        source = model.reactions[reaction_id]
        roundtrip = readSBMLFromString(writeSBML(labeled))
        @test Dict(id => species.name for (id, species) in roundtrip.species) == expected_labels
        reaction = roundtrip.reactions[reaction_id]
        @test keys(reaction.kinetic_parameters) == keys(source.kinetic_parameters)
        @test SBML.interpret_math(
            reaction.kinetic_math;
            map_ident = x -> haskey(reaction.kinetic_parameters, x.id) ?
                reaction.kinetic_parameters[x.id].value : roundtrip.species[x.id].initial_concentration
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
            rules = [SBML.AlgebraicRule(SBML.MathApply("-", SBML.Math[SBML.MathIdent("q"), difference]))],
            events = [
                "reset" => SBML.Event(;
                    use_values_from_trigger_time = true,
                    trigger = SBML.Trigger(;
                        persistent = true, initial_value = true,
                        math = SBML.MathApply("gt", SBML.Math[SBML.MathIdent("s2"), SBML.MathVal(0.5)])
                    ),
                    event_assignments = [SBML.EventAssignment(; variable = "s2", math = SBML.MathIdent("p2"))]
                ),
            ]
        )
        source_xml = writeSBML(model)
        labeled = SBMLToolkit.fix_simbio_names(model)
        @test writeSBML(model) == source_xml
        @test labeled.reactions["r"].reactants !== model.reactions["r"].reactants
        @test labeled.reactions["r"].products !== model.reactions["r"].products
        @test labeled.rules !== model.rules
        labeled_xml = writeSBML(labeled)
        @testset "Repeated labeling of the source is deterministic" begin
            @test writeSBML(SBMLToolkit.fix_simbio_names(model)) == labeled_xml
        end

        for checked in (labeled, readSBMLFromString(labeled_xml))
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
            event_id, event = only(checked.events)
            @test event_id == "reset"
            @test event.trigger.math.args[1].id == "s2"
            @test SBML.interpret_math(
                event.trigger.math;
                map_ident = x -> checked.species[x.id].initial_amount
            )
            assignment = only(event.event_assignments)
            @test assignment.variable == "s2"
            @test SBML.interpret_math(assignment.math; map_ident = value) == 3.0
        end
    end

    @testset "Missing and empty names" begin
        model = SBML.Model(;
            compartments = Dict(
                "unnamed_cell" => SBML.Compartment(),
                "empty_cell" => SBML.Compartment(; name = "")
            ),
            species = Dict(
                "s1" => SBML.Species(; name = "A", compartment = "unnamed_cell"),
                "s2" => SBML.Species(; name = "B", compartment = "empty_cell"),
                "s3" => SBML.Species(; compartment = "unnamed_cell"),
                "s4" => SBML.Species(; name = "", compartment = "empty_cell")
            )
        )
        labeled = SBMLToolkit.fix_simbio_names(model)
        @test labeled.species["s1"].name == "unnamed_cell₊A"
        @test labeled.species["s2"].name == "empty_cell₊B"
        @test isnothing(labeled.species["s3"].name)
        @test labeled.species["s4"].name == ""
    end
end
