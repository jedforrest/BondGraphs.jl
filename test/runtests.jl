using Pkg; Pkg.activate(".")
using Test
using BondGraphs
using BondGraphs: is_connected, components

using BondGraphs.ComponentLibrary: resistor, capacitor, inductor, voltagesource, currentsource
using BondGraphs.ComponentLibrary: transformer, gyrator, zerojunction, onejunction
using BondGraphs.ComponentLibrary: chemicalspecies, reaction, chemostat

using ModelingToolkit
using ModelingToolkit: t_nounits as t, D_nounits as D
using Graphs
using MetaGraphsNext
using DataStructures
using Catalyst
using DifferentialEquations: Rosenbrock23

@variables e(t) f(t) p(t) q(t)
@parameters R C L

function RCI()
    @named c = capacitor()
    @named r = resistor()
    @named i = inductor()
    @named v = voltagesource()
    @named kvl = onejunction()
    b1 = Bond(v, kvl)
    b2 = Bond(kvl, c)
    b3 = Bond(kvl, r)
    b4 = Bond(kvl, i)
    BondGraph([c, r, i, v, kvl], [b1, b2, b3, b4], name=:RCI)
end

_test_half(a, b) = isequal(Symbolics.value(expand(a - b)), 0)

test_equal_equation(eq1, eq2) = _test_half(eq1.lhs, eq2.lhs) && _test_half(eq1.rhs, eq2.rhs)

function get_ic(comp, var_sym)
    sys = system(comp)
    var = ModelingToolkit.getvar(sys, var_sym; namespace=false)
    ic_dict = ModelingToolkit.get_initial_conditions(sys)
    if !haskey(ic_dict, var)
        error("Variable/parameter $var not found in initial conditions dictionary")
    end
    Symbolics.value(ic_dict[var])
end

@testset begin
    @testset "Construction Tests" include("./construction_tests.jl")
    @testset "Equation Tests" include("./equation_tests.jl")
    @testset "Catalyst Tests" include("./catalyst_tests.jl")
    @testset "Simulation Tests" include("./simulation_tests.jl")
    # @testset "Module Tests" include("./module_tests.jl")
end
