"""
    Component{T<:AbstractElement}
    Component(type, name=type)
    Component(type, name=type; library=BondGraphs.DEFAULT_LIBRARY, <keyword arguments>)

Construct a Component of a defined (bondgraph) type ∈ {R, C, I, Se, Sf, TF, Ce, Re, SCe}.

Components have a `N` fixed ports when generated. This is usually determined by the bond
graph type. Other properties and equations of available components are defined in
`BondGraphs.DEFAULT_LIBRARY` (see  [`description`](@ref)).
"""
struct Component{T<:AbstractElement}
    element::T
    name::Symbol
    model::System
    efforts::Vector{Num}
    flows::Vector{Num}
    states::Vector{Num}
    ports::Vector{Port}
end

"""Generic Component constructor from a vector of equations"""
function Component(
    element::AbstractElement,
    eqs::Vector{Equation},
    efforts::Vector{Num},
    flows::Vector{Num},
    states::Vector{Num}=Num[];
    name::Symbol,
    kwargs...  # for setting default parameter values
)
    check_num_ports(element, efforts, flows, states)

    # make new port subsystems that expose the effort and flow variables
    ports = [
        Port(i, name, efforts[i], flows[i])
        for i in 1:length(efforts)
    ]

    sys = make_component_system(element, eqs, ports; name, kwargs...)

    Component(element, name, sys, efforts, flows, states, ports)
end

"""Non parameteric junction constructor"""
function Component(element::NonParametricJunction; name::Symbol)
    sys = make_component_system(element, Equation[], Port[]; name)
    Component(element, name, sys, Num[], Num[], Num[], Port[])
end

@component function make_component_system(
    ::AbstractElement,
    eqs::Vector{Equation},
    ports::Vector{Port};
    name::Symbol,
    kwargs...
)
    portsyss = system.(ports, namespaced=false)
    sys = System(eqs, t; name, systems=portsyss)

    # kwargs are used to set default parameter values
    for (key, val) in kwargs
        if hasproperty(sys, key)
            var = ModelingToolkit.getvar(sys, key; namespace=false)
            ModelingToolkit.get_initial_conditions(sys)[var] = val
        end
    end

    return sys
end

@component function make_component_system(
    ::NonParametricJunction,
    eqs::Vector{Equation},
    ::Vector{Port};
    name::Symbol
)
    return System(eqs, t; name)
end


############################################################
function check_num_ports(::BondElement, efforts, flows, states)
    nports = length(efforts)
    nports >= 1 || error("Must have at least 1 port ($nports)")
    (nports == length(efforts) == length(flows)) ||
        error("Number of efforts and flows don't match ($nports)")
    return nothing
end
function check_num_ports(::StorageElement, efforts, flows, states)
    nports = length(efforts)
    nports >= 1 || error("Must have at least 1 port ($nports)")
    (nports == length(efforts) == length(flows) == length(states)) ||
        error("Number of efforts, flows, and states don't match ($nports)")
    return nothing
end
function check_num_ports(::SourceElement, efforts, flows, states)
    nports = length(efforts)
    (nports == 1) ||
        error("Must have exactly 1 port ($nports)")
    return nothing
end
function check_num_ports(::ParametricJunction, efforts, flows, states)
    nports = length(efforts)
    nports >= 2 || error("Must have at least 2 ports ($nports)")
    (nports == length(efforts) == length(flows)) ||
        error("Number of efforts and flows don't match ($nports)")
    return nothing
end
function check_num_ports(::NonParametricJunction, efforts, flows, states)
    # nothing to check
    return nothing
end

############################################################
# PROPERTIES
elementtype(::Component{T}) where {T} = T
element(comp::Component) = comp.element

name(comp::Component) = comp.name

symbol(comp::Component) = symbol(comp.element)

system(comp::Component) = comp.model
# System construction for junction components
# Since the number of ports can change, these systems are composed each time they are called
function system(junc0::Component{ZeroJunction})
    isempty(junc0.ports) && return junc0.model

    _ports = ports(junc0)
    es = effort.(_ports)
    fs = flow.(_ports)

    # e_in = -e_out
    # Σ f_in = Σ f_out
    eqs = [
        [es[1] ~ e for e in es[2:end]];
        sum(fs; init=0) ~ 0
    ]
    System(eqs, t; systems=system.(_ports), name=name(junc0))
end
function system(junc1::Component{OneJunction})
    isempty(junc1.ports) && return junc1.model

    _ports = ports(junc1)
    W = portweight.(_ports)
    es = W .* effort.(_ports)
    fs = W .* flow.(_ports)

    # Σ e_in = Σ e_out
    # f_in = -f_out
    eqs = [
        sum(es; init=0) ~ 0;
        [fs[1] ~ f for f in fs[2:end]]
    ]
    System(eqs, t; systems=system.(_ports), name=name(junc1))
end

variables(comp::Component) = ModelingToolkit.unknowns_toplevel(system(comp))
parameters(comp::Component) = ModelingToolkit.parameters_toplevel(system(comp))
equations(comp::Component) = ModelingToolkit.equations(system(comp))
constitutive_relations(comp::Component) = ModelingToolkit.equations_toplevel(system(comp))

efforts(comp::Component) = comp.efforts
flows(comp::Component) = comp.flows
states(comp::Component) = comp.states

ports(comp::Component) = comp.ports

##############################
# BASE FUNCTIONS

function Base.show(io::IO, comp::Component)
    print(io, "$(numports(comp))-port $(symbol(comp))-Component $(name(comp))")
end

function Base.show(io::IO, comp::Component{<:NonParametricJunction})
    print(io, "$(symbol(comp))-Junction $(name(comp))")
end

# Easier referencing systems using a.b notation
function Base.getproperty(comp::Component, name::Symbol)
    if isdefined(comp, name)
        return getfield(comp, name)
    else
        # get variable/parameter if it exists
        return ModelingToolkit.getvar(comp.model, name; namespace=true)
    end
end

function Base.setproperty!(comp::Component{<:BondElement}, name::Symbol, val)
    setproperty!(system(comp), name, val)
end

# index referencing for ports
Base.getindex(comp::Component, index::Int) = comp.ports[index]
function Base.getindex(comp::Component, key::Symbol)
    ports = comp.ports
    port_index = findfirst(x -> name(x) == key, ports)
    !isnothing(port_index) ? ports[port_index] : error("No such port: $key")
end

############################################################
numports(comp::Component) = length(ports(comp))
numports(::Component{<:NonParametricJunction}) = Inf

hasfreeport(comp::Component) = any(!is_connected, comp.ports)
hasfreeport(::Component{<:NonParametricJunction}) = true

function nextfreeport(comp::Component)
    freeports = filter(!is_connected, comp.ports)
    isempty(freeports) ? nothing : first(freeports)
end
function nextfreeport(junc::Component{<:NonParametricJunction})
    # 0- and 1- junctions have unlimited ports
    # so create a new port if none are free
    freeportindex = findfirst(!is_connected, junc.ports)
    if isnothing(freeportindex)
        index = length(junc.ports) + 1
        port = Port(index, name(junc))
        push!(junc.ports, port) # add new port to junction
        return port
    else
        return junc.ports[freeportindex]
    end
end
