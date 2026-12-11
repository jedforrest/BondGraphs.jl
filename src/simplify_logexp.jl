# All symbolic leaves are assumed positive; compound expressions are checked structurally.
function ispos(x)::Bool
    x isa Real && return x > 0
    if SymbolicUtils.iscall(x)
        op, args = SymbolicUtils.operation(x), SymbolicUtils.arguments(x)
        if op === (+) || op === (*)
            return all(ispos, args)
        elseif op === (^)
            return ispos(args[1])
        elseif op === exp
            return true
        elseif op isa SymbolicUtils.BasicSymbolic   # variable like f(t)
            return true
        else
            return false
        end
    end
    return true   # plain symbol
end

# expand combinations of log and exp
expand_rules = Chain([
    @rule log(exp(~x))              => ~x                   # valid for any real x
    @rule exp(log(~x::ispos))       => ~x
    @rule log(*(~x, ~y, ~~zs))      => sum(map(log, [~x, ~y, ~~zs...])) where all(ispos, [~x, ~y, ~~zs...])  # split any-length prod (min 2 terms)
    @rule log((~x::ispos) ^ (~n))   => ~n * log(~x)
    @rule exp(+(~x, ~y, ~~zs))      => prod(map(exp, [~x, ~y, ~~zs...])) # split any-length sum (min 2 terms)
    @rule exp(~n * log(~x::ispos))  => (~x) ^ (~n)              # includes exp(-log(x)) = 1/x
    @rule exp((~n::(x -> x isa Number)) * ~x) => exp(~x)^(~n)   # extracts coefficients
])

# remerge exponentials and logs
combine_rules = Chain([
    @rule *(~~as, exp(~x), ~~bs, exp(~y), ~~cs) =>
        prod(~~as) * prod(~~bs) * prod(~~cs) * exp(~x + ~y)  # prod of exps grouped together
    @rule exp(~x)^(~n) => exp(~n * ~x)
])

const expand_rules_func = Fixpoint(Postwalk(expand_rules))
const combine_rules_func = Fixpoint(Postwalk(combine_rules))

simplify_logexp(expr) = combine_rules_func(expand_rules_func(Symbolics.unwrap(expr)))
