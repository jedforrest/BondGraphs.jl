# Transformers
function transformer(n; name=Symbol("TF{$n}"))
    e = @variables begin
        e₁(t), [connect = Effort]
        e₂(t), [connect = Effort]
    end
    f = @variables begin
        f₁(t), [connect = Flow]
        f₂(t), [connect = Flow]
    end
    eqs = [
        e[1] ~ n * e[2],
        f[2] ~ -n * f[1]
    ]
    Component(Transformer(), eqs, e, f; name)
end

function gyrator(r; name=Symbol("GY{$r}"))
    e = @variables begin
        e₁(t), [connect = Effort]
        e₂(t), [connect = Effort]
    end
    f = @variables begin
        f₁(t), [connect = Flow]
        f₂(t), [connect = Flow]
    end
    eqs = [
        e[1] ~ r * f[2],
        e[2] ~ -r * f[1]
    ]
    Component(Gyrator(), eqs, e, f; name)
end

# Junctions
zerojunction(; name) = Component(ZeroJunction(); name)
onejunction(; name) = Component(OneJunction(); name)
