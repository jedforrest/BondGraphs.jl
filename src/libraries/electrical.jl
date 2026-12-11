### Electrical units
@variables begin
    V(t), [connect = Effort]
    I(t), [connect = Flow]
    λ(t),
    q(t)
end

# Resistor
function resistor(; R=1, name)
    @parameters R=R
    Component(Resistance(), [V ~ R * I], [V], [I]; name)
end

# Capacitor
function capacitor(; C=1, q0=0, name)
    @parameters C=C
    Component(Compliance(), [D(q) ~ I, q ~ C * V], [V], [I], [q]; name, q=q0)
end

# Inductor
function inductor(; L=1, λ0=0, name)
    @parameters L=L
    Component(Inertance(), [D(λ) ~ V, λ ~ L * I], [V], [I], [λ]; name, λ=λ0)
end

# Sources
function voltagesource(; input::Function=t->1, name)
    @parameters (f::Function)(..) = input
    Component(EffortSource(), [V ~ f(t)], [V], [I]; name)
end

function currentsource(; input::Function=t->1, name)
    @parameters (f::Function)(..) = input
    Component(FlowSource(), [I ~ -f(t)], [V], [I]; name)  # flow out => -ve
end
