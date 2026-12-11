@testset "Component Systems" begin
    eqs = [D(q) ~ f, q ~ C * e]
    @named cap = Component(Compliance(), eqs, [e], [f], [q])

    @test name(cap) == :cap
    @test length(equations(expand_connections(cap.model))) == 5  # includes port relations
    @test length(constitutive_relations(cap)) == 2
    @test isequal(constitutive_relations(cap), eqs)

    j = Component(ZeroJunction(); name=:𝟎)
    @test name(j) == :𝟎
    @test isempty(constitutive_relations(j))

    tf = transformer(2)
    @test name(tf) == Symbol("TF{2}")
    @test length(equations(tf)) == 6
    @test length(constitutive_relations(tf)) == 2
end

@testset "Empty Bond Graph" begin
    bg = BondGraph()
    @test isnothing(bg.model)
    compile_system!(bg)
    @test isempty(equations(bg.model))
end

@testset "Bond Graph System" begin
    bg = BondGraph()
    @named cap = Component(Compliance(), [D(q) ~ f, q ~ C * e], [e], [f], [q])
    @named res = Component(Resistance(), [e ~ R * f], [e], [f])
    add_comp!(bg, cap)
    add_comp!(bg, res)
    connect!(bg, cap, res)

    @test full_equations(system(bg)) == [D(cap.q) ~ -cap.q / (cap.C*res.R)]
end

@testset "Bond Graph RC System" begin
    # System 1
    @named cap = capacitor()
    @named res = resistor()
    @named kvl = onejunction()
    bg = BondGraph([cap, res, kvl])
    connect!(bg, cap, kvl)
    connect!(bg, res, kvl)

    sys = system(bg, simplify=false)
    @test length(full_equations(sys)) == 11

    sys = system(bg)
    @test length(full_equations(sys)) == 1

    cr = constitutive_relations(bg)[]
    q, C, R = sys.cap.q, sys.cap.C, sys.res.R
    @test test_equal_equation(cr, D(q) ~ -q / (C * R))
end

@testset "Bond Graph RCI circuit" begin
    # System 2
    bg = RCI()
    cr_bg = constitutive_relations(bg)
    sys = system(bg)

    C, L, R, V = (sys.c.C, sys.i.L, sys.r.R, sys.v.Vs)
    q, p = sys.c.q, sys.i.λ

    cr1 = D(p) ~ V(t) + (-q) / C + (-R*p) / L
    cr2 = D(q) ~ p / L

    # Constitutive relations
    @test test_equal_equation(cr_bg[1], simplify(cr1))
    @test test_equal_equation(cr_bg[2], cr2)

    # With default values
    cr_subbed = constitutive_relations(bg; sub_defaults=true)
    @test test_equal_equation(cr_subbed[1], D(p) ~ V(t) - p - q)
    @test test_equal_equation(cr_subbed[2], D(q) ~ p)
end

@testset "Equation Rewriter" begin
    # simplifying exp/log for chemical bond graphs
    rewriter = BondGraphs.simplify_logexp

    @variables x y z
    expr = log(y * x^2)
    simplified_expr = simplify(expr; rewriter)
    @test isequal(simplified_expr, 2log(x) + log(y))

    expr = -2y*exp(4log(x)) + 3
    simplified_expr = simplify(expr; rewriter)
    @test isequal(simplified_expr, 3 - 2y*x^4)

    expr = exp(2 * log(x) + y^2 + 3y) * log(x^3 * y)
    simplified_expr = simplify(expr; rewriter)
    @test isequal(simplified_expr, x^2 * exp(3y + y^2) * (3log(x) + log(y)))

    @variables k R T K1 K2 K3 K4 x1 x2 x3 x4
    expr = k*(exp(log(K4*x4)) - exp((R*T*log(K1*x1) + R*T*log(K3*x3) + R*T*log(K2*x2)) / (R*T)))
    simplified_expr = simplify(simplify(expr); rewriter)  # double simplification needed
    @test isequal(simplified_expr, k * (K4*x4 - K1*K2*K3*x1*x2*x3))
end

@testset "Chemical reaction A ⇌ B" begin
    @named A = chemicalspecies()
    @named B = chemicalspecies()
    @named re = reaction()

    bg = BondGraph([A, B, re])
    connect!(bg, A, re[1])
    connect!(bg, re[2], B)

    xA, xB = A.x, B.x
    KA, KB, k = A.K, B.K, re.κ
    cr = constitutive_relations(bg)
    @test test_equal_equation(cr[1], D(xB) ~ k*(KA*xA - KB*xB))
    @test test_equal_equation(cr[2], D(xA) ~ -k*(KA*xA - KB*xB))
end

@testset "Chemical reaction A ⇌ 2B" begin
    @named A = chemicalspecies()
    @named B = chemicalspecies()
    @named re = reaction()
    @named tf = transformer(2)

    bg = BondGraph([A, B, re, tf])
    connect!(bg, A, re[1])
    connect!(bg, re[2], tf[1])
    connect!(bg, tf[2], B)
    @test repr.(bonds(bg)) == ["A ⇀ re", "re ⇀ tf", "tf ⇀ B"]  # order of bonds matter

    xA, xB = A.x, B.x
    KA, KB, k = A.K, B.K, re.κ
    cr = constitutive_relations(bg)
    @test test_equal_equation(cr[1], D(xB) ~ 2k*(KA*xA - (KB*xB)^2))
    @test test_equal_equation(cr[2], D(xA) ~ -k*(KA*xA - (KB*xB)^2))
end

@testset "OneJunction equations" begin
    bg = begin
        @named J = onejunction()
        @named C1 = chemicalspecies()
        @named C2 = chemicalspecies()
        @named C3 = chemicalspecies()
        @named C4 = chemicalspecies()
        @named Re = reaction()
        BondGraph([J, C1, C2, C3, C4, Re])
    end

    # no connections
    @test BondGraphs.portweight.(J.ports) == []

    # C1, C2, C3 -> J -> Re -> C4
    connect!(bg, C1, J)
    connect!(bg, C2, J)
    connect!(bg, C3, J)
    connect!(bg, J, Re)
    connect!(bg, Re, C4)
    @test BondGraphs.portweight.(J.ports) == [1, 1, 1, -1]
    @test BondGraphs.portweight.(Re.ports) == [1, -1]

    # test equation correctness
    sys = system(bg)
    (x1, x2, x3, x4) = (sys.C1.x, sys.C2.x, sys.C3.x, sys.C4.x)
    (K1, K2, K3, K4, k) = (sys.C1.K, sys.C2.K, sys.C3.K, sys.C4.K, sys.Re.κ)
    true_cr = [
        D(x4) ~ k*(-K4*x4 + K1*K2*K3*x2*x1*x3)
        D(x3) ~ k*(K4*x4 - K1*K2*K3*x2*x1*x3)
        D(x2) ~ k*(K4*x4 - K1*K2*K3*x2*x1*x3)
        D(x1) ~ k*(K4*x4 - K1*K2*K3*x2*x1*x3)
    ]
    cr1 = constitutive_relations(bg)
    for i in 1:4
        @test test_equal_equation(cr1[i], true_cr[i])
    end

    # test flipping bond direction
    # C1, C2, C3 <- J <- Re -> C4
    disconnect!(bg, C1, J)
    disconnect!(bg, C2, J)
    disconnect!(bg, C3, J)
    disconnect!(bg, J, Re)
    connect!(bg, J, C1)
    connect!(bg, J, C2)
    connect!(bg, J, C3)
    connect!(bg, Re, J)
    @test BondGraphs.portweight.(J.ports) == [-1, -1, -1, 1]
    cr2 = constitutive_relations(bg)
    # check that the CR are the same regardless of internal bond directions
    @test all(isequal.(cr1, cr2))

    # test inserting extra junction
    # C1, C2, C3 -> J -> J2 -> Re -> C4
    @named J2 = onejunction()
    insert_comp!(bg, (Re, J), J2)
    cr3 = constitutive_relations(bg)
    # inserting a redundant junction should not change CR
    @test all(isequal.(cr1, cr3))
end

@testset "Chemical reaction A ⇌ B + C, C ⇌ E" begin
    bg = begin
        @named A = chemicalspecies()
        @named B = chemicalspecies()
        @named C = chemicalspecies()
        @named E = chemicalspecies()
        @named re1 = reaction()
        @named re2 = reaction()
        @named common_C = zerojunction()
        @named BC = onejunction()
        BondGraph([A, B, C, E, re1, re2, common_C, BC])
    end

    connect!(bg, A, re1[1])
    connect!(bg, re1[2], BC)
    connect!(bg, BC, B)
    connect!(bg, BC, common_C)
    connect!(bg, common_C, C)
    connect!(bg, common_C, re2[1])
    connect!(bg, re2[2], E)

    cr = constitutive_relations(bg)

    sys = system(bg)
    (xA, xB, xC, xE) = (sys.A.x, sys.B.x, sys.C.x, sys.E.x)
    (KA, KB, KC, KE, k1, k2) = (sys.A.K, sys.B.K, sys.C.K, sys.E.K, sys.re1.κ, sys.re2.κ)
    true_cr = [
        D(xE) ~ k2 * (KC * xC - KE * xE)
        D(xC) ~ k1 * (KA * xA - KB * xB * KC * xC) + k2 * (-KC * xC + KE * xE)
        D(xB) ~ k1 * (KA * xA - KB * xB * KC * xC)
        D(xA) ~ -k1 * (KA * xA - KB * xB * KC * xC)
    ]
    for i in 1:4
        @test test_equal_equation(cr[i], true_cr[i])
    end
end
