@connector function PortConnector(parent_effort, parent_flow; name::Symbol)
    port_effort, port_flow = @variables begin
        e(t), [connect = Effort]
        f(t), [connect = Flow]
    end
    port_conn_eq = [
        ParentScope(parent_effort) ~ port_effort,
        ParentScope(parent_flow) ~ port_flow
    ]
    return System(port_conn_eq, t, [port_effort, port_flow], []; name)
end

# port without internal connections
@connector function PortConnector(; name::Symbol)
    port_vars = @variables begin
        e(t), [connect = Effort]
        f(t), [connect = Flow]
    end
    return System(Equation[], t, port_vars, []; name)
end

mutable struct Port
    name::Symbol
    parentname::Symbol
    effort::Union{Num,Nothing}  # parent effort
    flow::Union{Num,Nothing}  # parent flow
    model::System  # port connector
    connected::Bool
    inbound::Union{Bool,Nothing}
    function Port(
        name::Symbol,
        parentname::Symbol,
        effort=nothing,
        flow=nothing
    )
        sys = if isnothing(effort) && isnothing(flow)
            PortConnector(; name)
        else
            PortConnector(effort, flow; name)
        end
        new(name, parentname, effort, flow, sys, false, nothing)
    end
end

function Port(i::Int, parentname, effort=nothing, flow=nothing)
    Port(Symbol("port_$i"), parentname, effort, flow)
end

name(p::Port) = p.name
parentname(p::Port) = p.parentname
function system(p::Port; namespaced = false)
    namespaced ? ModelingToolkit.renamespace(p.parentname, p.model) : p.model
end

is_connected(p::Port) = p.connected

is_source(p::Port) = !isnothing(p.inbound) && !p.inbound

effort(p::Port) = getproperty(p.model, :e)
flow(p::Port) = getproperty(p.model, :f)

# used for adjusting the sign of efforts/flows
portweight(p::Port) = isnothing(p.inbound) ? 0 : (p.inbound ? 1 : -1)

function Base.show(io::IO, port::Port)
    connection_state = is_connected(port) ? "⬤" : "◯"
    print(io, "$(port.parentname).$(port.name) $connection_state")
end
