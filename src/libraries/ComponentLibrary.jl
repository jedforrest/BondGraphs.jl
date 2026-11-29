module ComponentLibrary

using ..BondGraphs

using ModelingToolkit
using ModelingToolkit: t_nounits as t, D_nounits as D

const Effort = ModelingToolkit.Equality

include("electrical.jl")
include("mechanical.jl")
include("chemical.jl")
include("junctions.jl")

end
