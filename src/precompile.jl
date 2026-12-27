using Logging: NullLogger, with_logger
using PrecompileTools: @compile_workload, @setup_workload

function _precompile_workload()
    sbml = """
    <?xml version="1.0" encoding="UTF-8"?>
    <sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
      <model id="precompile_model">
        <listOfCompartments>
          <compartment id="cell" size="1" constant="true"/>
        </listOfCompartments>
        <listOfSpecies>
          <species id="x" compartment="cell" initialAmount="1"
                   hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
        </listOfSpecies>
        <listOfParameters>
          <parameter id="k" value="0.5" constant="true"/>
        </listOfParameters>
        <listOfReactions>
          <reaction id="decay" reversible="false">
            <listOfReactants>
              <speciesReference species="x" stoichiometry="1" constant="true"/>
            </listOfReactants>
            <kineticLaw>
              <math xmlns="http://www.w3.org/1998/Math/MathML">
                <apply><times/><ci>k</ci><ci>x</ci></apply>
              </math>
            </kineticLaw>
          </reaction>
        </listOfReactions>
      </model>
    </sbml>
    """

    # Events, rules and reversible reactions compile separate symbolic code paths.
    features_sbml = """
    <?xml version="1.0" encoding="UTF-8"?>
    <sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
      <model id="precompile_features_model">
        <listOfCompartments>
          <compartment id="cell" size="1" constant="true"/>
        </listOfCompartments>
        <listOfSpecies>
          <species id="x" compartment="cell" initialAmount="1"
                   hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
          <species id="y" compartment="cell" initialAmount="0"
                   hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
        </listOfSpecies>
        <listOfParameters>
          <parameter id="k1" value="0.5" constant="true"/>
          <parameter id="k2" value="0.25" constant="true"/>
          <parameter id="total" constant="false"/>
          <parameter id="elapsed" value="0" constant="false"/>
        </listOfParameters>
        <listOfRules>
          <assignmentRule variable="total">
            <math xmlns="http://www.w3.org/1998/Math/MathML">
              <apply><plus/><ci>x</ci><ci>y</ci></apply>
            </math>
          </assignmentRule>
          <rateRule variable="elapsed">
            <math xmlns="http://www.w3.org/1998/Math/MathML"><ci>k1</ci></math>
          </rateRule>
        </listOfRules>
        <listOfReactions>
          <reaction id="exchange" reversible="true">
            <listOfReactants>
              <speciesReference species="x" stoichiometry="1" constant="true"/>
            </listOfReactants>
            <listOfProducts>
              <speciesReference species="y" stoichiometry="1" constant="true"/>
            </listOfProducts>
            <kineticLaw>
              <math xmlns="http://www.w3.org/1998/Math/MathML">
                <apply><minus/>
                  <apply><times/><ci>k1</ci><ci>x</ci></apply>
                  <apply><times/><ci>k2</ci><ci>y</ci></apply>
                </apply>
              </math>
            </kineticLaw>
          </reaction>
        </listOfReactions>
        <listOfEvents>
          <event id="reset" useValuesFromTriggerTime="true">
            <trigger initialValue="true" persistent="true">
              <math xmlns="http://www.w3.org/1998/Math/MathML">
                <apply><geq/>
                  <csymbol encoding="text"
                           definitionURL="http://www.sbml.org/sbml/symbols/time">t</csymbol>
                  <cn>1</cn>
                </apply>
              </math>
            </trigger>
            <listOfEventAssignments>
              <eventAssignment variable="x">
                <math xmlns="http://www.w3.org/1998/Math/MathML"><cn>1</cn></math>
              </eventAssignment>
            </listOfEventAssignments>
          </event>
        </listOfEvents>
      </model>
    </sbml>
    """

    for document in (sbml, features_sbml)
        checksupport_string(document)
        model = readSBMLFromString(document, importdefaults)
        # Events always warn, which would otherwise print during precompilation.
        with_logger(NullLogger()) do
            ReactionSystem(model)
            ODESystem(model)
        end
    end
    return nothing
end

@setup_workload begin
    @compile_workload begin
        _precompile_workload()
    end
end
