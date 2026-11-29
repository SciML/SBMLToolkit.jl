"""
    fix_simbio_names(model::SBML.Model)

Return an independent copy of a SimBiology model with named species labeled as
`compartment₊species` in their SBML `name` fields. Use the compartment ID when
its name is missing or empty. SBML IDs, references, and mathematical expressions
are preserved.
"""
function fix_simbio_names(model::SBML.Model)
    labeled = deepcopy(model)
    for (id, species) in labeled.species
        name = species.name
        (isnothing(name) || isempty(name)) && continue
        compartment_name = labeled.compartments[species.compartment].name
        if isnothing(compartment_name) || isempty(compartment_name)
            compartment_name = species.compartment
        end
        labeled.species[id] = @set species.name = string(compartment_name, '₊', name)
    end
    return labeled
end
