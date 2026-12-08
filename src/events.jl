"""
Creates ContinuousVectorCallbacks
"""
function get_events(model)  # Todo: implement up or downpass and parameters
    subsdict = get_substitutions(model)  # Todo: use SUBSDICT
    evs = model.events
    held = get_rule_inputs(model)
    mtk_evs = Pair{Vector{Equation}, Vector{Equation}}[]
    for (_, e) in evs
        trigger = SBML.extensive_kinetic_math(model, e.trigger.math)
        lhs, rhs = map(
            x -> substitute(Symbolics.unwrap(interpret_as_num(x, model)), subsdict),
            trigger.args,
        )
        trig = [lhs ~ rhs]
        mtk_evas = Equation[]
        assigned = Dict(
            eva.variable => extensive_kinetic_math(model, eva.math)
                for eva in e.event_assignments
        )
        for eva in e.event_assignments
            math = assigned[eva.variable]
            if haskey(model.species, eva.variable)
                vc = get_volume_correction(model, eva.variable)
                if !isnothing(vc)
                    volume = get(assigned, vc, SBML.MathIdent(vc))
                    math = SBML.MathApply("*", [volume, math])
                end
            end
            var = create_var(eva.variable, IV; irreducible = true)
            math = substitute(
                Symbolics.unwrap(interpret_as_num(math, model)),
                subsdict
            )
            effect = var ~ Pre(math)
            push!(mtk_evas, effect)
        end
        for id in sort!(collect(setdiff(held, keys(assigned))))
            var = create_var(id, IV; irreducible = true)
            push!(mtk_evas, var ~ Pre(var))
        end
        push!(mtk_evs, trig => mtk_evas)
    end
    !isempty(evs) &&
        @warn "SBMLToolkit currently fires events regardless of uppass or downpass trigger."
    return isempty(mtk_evs) ? nothing : mtk_evs
end

function get_rule_inputs(model)
    states = Set{String}(id for (id, s) in model.species if s.constant != true)
    for r in model.rules
        r isa SBML.RateRule && push!(states, r.variable)
    end
    for (_, e) in model.events, eva in e.event_assignments
        push!(states, eva.variable)
    end
    inputs = Set{String}()
    targets = Set{String}()
    for r in model.rules
        r isa SBML.AssignmentRule || continue
        push!(targets, r.variable)
        union!(inputs, math_idents(extensive_kinetic_math(model, r.math)))
    end
    return setdiff(intersect(inputs, states), targets)
end

math_idents(x::SBML.MathIdent) = [x.id]
math_idents(x::SBML.MathApply) = reduce(vcat, map(math_idents, x.args); init = String[])
math_idents(::SBML.Math) = String[]
