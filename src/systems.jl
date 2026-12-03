"""
    DefaultImporter()

Select SBMLToolkit's default normalization pipeline for `SBML.readSBML`.

The pipeline checks for unsupported features, upgrades the document to SBML Level 3
Version 2, and promotes local parameters and function definitions.

# Examples

```julia
model = readSBML("model.xml", DefaultImporter())
```
"""
struct DefaultImporter end

"""
    ReactionSystemImporter()

Select conversion of an SBML file to a `Catalyst.ReactionSystem`.

# Examples

```julia
reaction_system = readSBML("model.xml", ReactionSystemImporter())
```
"""
struct ReactionSystemImporter end

"""
    ODESystemImporter()

Select conversion of an SBML file to a `ModelingToolkit.ODESystem`.

# Examples

```julia
ode_system = readSBML("model.xml", ODESystemImporter())
```
"""
struct ODESystemImporter end

"""
    readSBML(sbmlfile::String, ::DefaultImporter) -> SBML.Model

Import and normalize an SBML file for conversion to SciML system types.

# Arguments

- `sbmlfile::String`: path to the SBML XML file.
- `::DefaultImporter`: selects SBMLToolkit's default normalization pipeline.

# Returns

- `SBML.Model`: the normalized SBML model.

# Throws

- `ErrorException`: the file uses an unsupported SBML feature.

# Examples

```julia
model = readSBML("model.xml", DefaultImporter())
```
"""
function SBML.readSBML(sbmlfile::String, ::DefaultImporter)  # Returns an SBML.Model
    SBMLToolkit.checksupport_file(sbmlfile)
    return readSBML(sbmlfile, importdefaults)
end

"""
    readSBML(sbmlfile::String, ::ReactionSystemImporter; complete_system = true, kwargs...)

Import an SBML file as a `Catalyst.ReactionSystem`.

# Arguments

- `sbmlfile::String`: path to the SBML XML file.
- `::ReactionSystemImporter`: selects reaction-system conversion.

# Keywords

- `complete_system::Bool = true`: complete the reaction system. Set to `false` for composition.
- `kwargs...`: forwarded to `Catalyst.ReactionSystem`.

# Returns

- `Catalyst.ReactionSystem`: the imported reaction system.

# Examples

```julia
reaction_system = readSBML("model.xml", ReactionSystemImporter())
```
"""
function SBML.readSBML(sbmlfile::String, ::ReactionSystemImporter; kwargs...)  # Returns a Catalyst.ReactionSystem
    return ReactionSystem(readSBML(sbmlfile, DefaultImporter()); kwargs...)
end

"""
    readSBML(sbmlfile::String, ::ODESystemImporter; include_zero_odes = true, complete_system = true, kwargs...)

Import an SBML file as a `ModelingToolkit.ODESystem`.

# Arguments

- `sbmlfile::String`: path to the SBML XML file.
- `::ODESystemImporter`: selects ODE-system conversion.

# Keywords

- `include_zero_odes::Bool = true`: retain equations with zero right-hand sides.
- `complete_system::Bool = true`: complete the ODE system. Set to `false` for composition.
- `kwargs...`: forwarded while constructing the intermediate reaction system.

# Returns

- `ModelingToolkit.ODESystem`: the imported ODE system.

# Examples

```julia
ode_system = readSBML("model.xml", ODESystemImporter())
```
"""
function SBML.readSBML(sbmlfile::String, ::ODESystemImporter; kwargs...)  # Returns an MTK.ODESystem
    return ODESystem(readSBML(sbmlfile, DefaultImporter()); kwargs...)
end

"""
    ReactionSystem(model::SBML.Model; complete_system = true, kwargs...)

Convert an `SBML.Model` to a `Catalyst.ReactionSystem`.

# Arguments

- `model::SBML.Model`: the normalized SBML model to convert.

# Keywords

- `complete_system::Bool = true`: complete the reaction system. Set to `false` for composition.
- `kwargs...`: forwarded to `Catalyst.ReactionSystem`.

# Returns

- `Catalyst.ReactionSystem`: the imported reaction system.

# Examples

```julia
model = readSBML("model.xml", DefaultImporter())
reaction_system = ReactionSystem(model)
```
"""
function Catalyst.ReactionSystem(model::SBML.Model; complete_system::Bool = true, kwargs...)  # Todo: requires unique parameters (i.e. SBML must have been imported with localParameter promotion in libSBML)
    # length(model.events) > 0 ? error("Model contains events. Please import with `ODESystem(model)`") : nothing  @Anand: how to suppress this when called from ODESystem
    rxs = get_reactions(model)
    u0map, parammap, initial_assignment_map = get_mappings(model)
    defs = Dict{Num, Any}()
    for (k, v) in vcat(u0map, parammap, initial_assignment_map)  # initial_assignments override u0map and parammap
        defs[k] = v
    end
    # defs = ModelingToolkit._merge(Dict(u0map), Dict(parammap))
    algrules, obsrules, raterules = get_rules(model)
    obsrules_rearranged = Equation[]
    for o in obsrules
        rhs = o.rhs
        for r in raterules
            if isequal(rhs, r.lhs)
                rhs = r.rhs
            end
        end
        delete!(defs, Num(o.lhs))
        #  ModelingToolkit._merge(defs,
        #                         Dict(Catalyst.DEFAULT_IV.val => 0)))
        push!(obsrules_rearranged, 0 ~ rhs - o.lhs)
    end
    raterules_subs = []
    for o in raterules
        rhs = o.rhs
        for r in raterules
            if isequal(rhs, r.lhs)
                rhs = r.rhs
            end
        end
        defs[o.lhs] = Symbolics.fixpoint_sub(rhs, defs)
        #  ModelingToolkit._merge(defs,
        #                         Dict(Catalyst.DEFAULT_IV.val => 0)))
        push!(raterules_subs, rhs ~ o.lhs)
    end
    # Event-assigned parameters and compartments are piecewise constant unless a
    # rate rule already defines their derivative. Emitting both overdetermines
    # the ODE (SBML semantic case 00172).
    rate_rule_targets = Set(
        rule.variable for rule in model.rules if rule isa SBML.RateRule
    )
    zero_rates = []
    for (k, v) in merge(model.parameters, model.compartments)
        if is_event_assignment(k, model)
            if v.constant
                ErrorException("$k appears in event assignment but should be constant.")
            end
            k in rate_rule_targets && continue
            push!(zero_rates, D(create_var(k, IV; isbcspecies = true)) ~ 0)
        end
    end
    if haskey(kwargs, :defaults)
        defs = ModelingToolkit._merge(defs, kwargs[:defaults])
        kwargs = filter(x -> !isequal(first(x), :defaults), kwargs)
    end
    unknown_keys = first.(u0map)
    param_keys = first.(parammap)
    rs = _build_reaction_system(
        [rxs..., algrules..., raterules_subs..., obsrules_rearranged..., zero_rates...],
        IV, unknown_keys, param_keys, defs,
        get_events(model);
        kwargs...
    )
    return complete_system ? complete(rs) : rs
end

# Catalyst v16 distinguishes immutable symbolic bindings from overridable initial values.
@static if pkgversion(Catalyst) >= v"16"
    function _build_reaction_system(eqs, iv, unknowns, ps, defs, cevs; kwargs...)
        unknown_set = Set(SymbolicUtils.unwrap(u) for u in unknowns)
        param_set = Set(SymbolicUtils.unwrap(p) for p in ps)
        bindings = Dict{Any, Any}()
        initial_conditions = Dict{Any, Any}()
        for (k, v) in defs
            if SymbolicUtils.unwrap(k) in unknown_set
                initial_conditions[k] = v
            elseif _is_initial_condition(v, param_set)
                initial_conditions[k] = v
            else
                bindings[k] = v
            end
        end
        return ReactionSystem(
            eqs, iv, unknowns, ps;
            bindings = bindings, initial_conditions = initial_conditions,
            name = gensym(:SBML), continuous_events = cevs,
            combinatoric_ratelaws = false, kwargs...
        )
    end

    function _is_initial_condition(v, param_set)
        vars = Symbolics.get_variables(v)
        return isempty(vars) || any(SymbolicUtils.unwrap(var) ∉ param_set for var in vars)
    end
else
    function _build_reaction_system(eqs, iv, unknowns, ps, defs, cevs; kwargs...)
        return ReactionSystem(
            eqs, iv, unknowns, ps;
            defaults = defs, name = gensym(:SBML), continuous_events = cevs,
            combinatoric_ratelaws = false, kwargs...
        )
    end
end

"""
    ODESystem(model::SBML.Model; include_zero_odes = true, complete_system = true, kwargs...)

Convert an `SBML.Model` to a `ModelingToolkit.ODESystem`.

# Arguments

- `model::SBML.Model`: the normalized SBML model to convert.

# Keywords

- `include_zero_odes::Bool = true`: retain equations with zero right-hand sides.
- `complete_system::Bool = true`: complete the ODE system. Set to `false` for composition.
- `kwargs...`: forwarded while constructing the intermediate reaction system.

# Returns

- `ModelingToolkit.ODESystem`: the imported ODE system.

# Examples

```julia
model = readSBML("model.xml", DefaultImporter())
ode_system = ODESystem(model)
```
"""
function ModelingToolkit.ODESystem(
        model::SBML.Model; include_zero_odes::Bool = true,
        complete_system::Bool = true, kwargs...
    )
    rs = ReactionSystem(model; complete_system = false, kwargs...)
    odesys = _rs_to_odesys(complete(rs); include_zero_odes)
    return complete_system ? complete(odesys) : odesys
end

# Catalyst v16 / MTK v11 removed the `convert(ODESystem, rs; ...)` path: ODESystem
# is now an `IntermediateDeprecationSystem` alias and the conversion is done via
# `Catalyst.ode_model`. Older Catalyst still uses the convert path.
@static if pkgversion(Catalyst) >= v"16"
    _rs_to_odesys(rs; kwargs...) = Catalyst.ode_model(rs; kwargs...)
else
    _rs_to_odesys(rs; kwargs...) = convert(ODESystem, rs; kwargs...)
end

function get_mappings(model::SBML.Model)
    inits = Dict(SBML.initial_amounts(model, convert_concentrations = true))
    u0map = Pair[]
    parammap = Pair[]
    initial_assignment_map = Pair[]

    for (k, v) in model.species
        var = create_symbol(k, model)
        if v.constant == true
            push!(parammap, var => inits[k])
        else
            push!(u0map, var => inits[k])
        end
    end

    for (k, v) in model.parameters
        var = create_symbol(k, model)
        if v.constant == false &&
                (SBML.seemsdefined(k, model) || is_event_assignment(k, model))
            push!(u0map, var => v.value)
        elseif v.constant == true && isnothing(v.value)  # Todo: maybe add this branch also to model.compartments
            val = model.initial_assignments[k]
            push!(parammap, var => interpret_as_num(val, model))
        else
            push!(parammap, var => v.value)
        end
    end

    for (k, v) in model.compartments
        var = create_symbol(k, model)
        if v.constant == false && SBML.seemsdefined(k, model)
            push!(u0map, var => v.size)
        else
            push!(parammap, var => v.size)
        end
    end

    for (k, v) in model.initial_assignments
        var = create_symbol(k, model)
        push!(initial_assignment_map, var => interpret_as_num(v, model))
    end
    return u0map, parammap, initial_assignment_map
end

function netstoich(id, reaction)
    netstoich = 0
    rdict = Dict(
        getproperty.(
            reaction.reactants, :species
        ) .=> getproperty.(reaction.reactants, :stoichiometry)
    )
    pdict = Dict(getproperty.(reaction.products, :species) .=> getproperty.(reaction.products, :stoichiometry))
    netstoich -= get(rdict, id, 0)
    return netstoich += get(pdict, id, 0)
end

"""
    checksupport_file(filename::String)

Validate that an SBML file uses features supported by SBMLToolkit.

# Arguments

- `filename::String`: path to the SBML XML file.

# Returns

- `Bool`: `true` when the file does not contain a known unsupported feature.

# Throws

- `ErrorException`: the file uses an unsupported SBML feature.

# Examples

```julia
checksupport_file("model.xml")
```
"""
function checksupport_file(filename::String)
    string = open(filename) do file
        read(file, String)
    end
    return checksupport_string(string)
end

"""
    checksupport_string(filename::String)

Check if SBML passed as string is supported by SBMLToolkit.jl.
"""
function checksupport_string(xml::String)
    not_implemented = [
        "listOfConstraints", "/delay",
        "<priority>",
        "factorial", "id=\"case00387\"",  # Case 00387 requires event directionality
        "id=\"case01071\"",  # require event directionality, I think
        "</eventAssignment>\n          <eventAssignment",
    ]
    for item in not_implemented
        occursin(item, xml) &&
            throw(ErrorException("SBML models with $item are not yet implemented."))
    end
    occursin("<sbml xmlns:fbc=", xml) &&
        throw(ErrorException("This model was designed for constrained-based optimisation. Please use COBREXA.jl instead of SBMLToolkit."))
    occursin("<sbml xmlns:comp=", xml) &&
        throw(ErrorException("This model uses the SBML \"comp\" package, which is not yet implemented."))
    !(occursin("<reaction", xml) || occursin("rateRule", xml)) &&
        throw(ErrorException("Models that contain neither reactions or rateRules will fail in simulation."))
    return true
end
