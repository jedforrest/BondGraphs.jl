@parameters R=8.314 T=310
R = GlobalScope(R)
T = GlobalScope(T)

# Chemical Species
function chemicalspecies(; K=1, normalised=true, name)
    @parameters K=K
    u, v, x = @variables begin
        μ(t), [connect = Effort]
        v(t), [connect = Flow]
        x(t)
    end
    eqns = if normalised
        [D(x) ~ v, u ~ log(K*x)]
    else
        [D(x) ~ v, u ~ R*T*log(K*x)]
    end
    Component(Compliance(symbol=:Ce), eqns, [u], [v], [x]; name)
end

# Reaction
function reaction(; rate::Symbol=:κ, normalised=true, name)
    κ, = @parameters $(rate)
    u = @variables begin
        μ1(t), [connect = Effort]
        μ2(t), [connect = Effort]
    end
    v = @variables begin
        v1(t), [connect = Flow]
        v2(t), [connect = Flow]
    end
    eqns = if normalised
        [v[1] ~ - v[2], v[1] ~ κ * (exp(u[1]) - exp(u[2]))]
    else
        [v[1] ~ - v[2], v[1] ~ κ * (exp(u[1] / (R*T)) - exp(u[2] / (R*T)))]
    end
    Component(Resistance(symbol=:Re), eqns, u, v; name)
end

# Chemical Source (chemostat)
function chemostat(; K=1, X=1, normalised=true, name)
    @parameters K=K Xs(::Real)=t->X
    u, v = @variables begin
        μ(t), [connect = Effort]
        v(t), [connect = Flow]
    end
    eqns = if normalised
        [u ~ log(K*Xs(t))]
    else
        [u ~ R*T*log(K*Xs(t))]
    end
    Component(EffortSource(symbol=:Se), eqns, [u], [v]; name)
end

# Stoichiometry
function stoichiometry(n; name=Symbol("TF{$n}"))
    u = @variables begin
        μ1(t), [connect = Effort]
        μ2(t), [connect = Effort]
    end
    v = @variables begin
        v1(t), [connect = Flow]
        v2(t), [connect = Flow]
    end
    eqs = [
        v[1] ~ n * v[2],
        u[2] ~ -n * u[1]
    ]
    # Component(Transformer(), eqs, [μ[1], μ[2]], [v[1], v[2]]; name)
    Component(Transformer(), eqs, u, v; name)
end
