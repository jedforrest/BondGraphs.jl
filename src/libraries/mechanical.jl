### Mechanical units
@variables begin
    F(t), [connect = Effort]
    v(t), [connect = Flow]
    p(t),
    x(t)
end

# Damper
function damper(; b=1, name)
    @parameters b=b
    Component(Resistance(), [F ~ b * v], [F], [v]; name)
end

# Spring
function spring(; k=1, x0=0, name)
    @parameters k=k
    Component(Compliance(), [D(x) ~ F, x ~ k * F], [F], [x]; name, x=x0)
end

# Inertial Mass
function mass(; m=1, p0=0, name)
    @parameters m=m
    Component(Inertance(), [D(p) ~ F, p ~ m * F], [F], [p]; name, p=p0)
end

# Sources
function externalforce(; input::Function=t->1, name)
    @parameters (f::Function)(..) = input
    Component(EffortSource(), [F ~ f(t)], [F], [v]; name)
end

function externalvelocity(; input::Function=t->1, name)
    @parameters (f::Function)(..) = input
    Component(FlowSource(), [v ~ -f(t)], [F], [v]; name)  # flow out => -ve
end
