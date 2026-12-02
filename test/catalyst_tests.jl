@testset "Chemical reaction" begin
    @named X = chemicalspecies()
    @named Y = chemicalspecies()
    @named Z = chemicalspecies()
    @named W = chemicalspecies()
    @named Re = reaction()
    J_XY = onejunction(name=:j1)
    J_ZW = onejunction(name=:j2)

    model = BondGraph([X, Y, Z, W, Re, J_XY, J_ZW], name=:Chemical)
    connect!(model, X, J_XY)
    connect!(model, Y, J_XY)
    connect!(model, Z, J_ZW)
    connect!(model, W, J_ZW)

    # Connecting junctions to specific ports in Re
    connect!(model, Re[2], J_ZW)
    @test is_connected.(ports(Re)) == [false, true]
    connect!(model, J_XY, Re[1])
    @test is_connected.(ports(Re)) == [true, true]

    @test nv(model) == 7
    @test ne(model) == 6
end

@testset "Merging components" begin
    bg = RCI()
    C = bg[:c]
    R = bg[:r]

    @named newC = capacitor()
    @named newR = resistor()

    add_comp!(bg, newC)
    add_comp!(bg, newR)
    connect!(bg, newC, newR)

    merge_comps!(bg, C, newC)
    @test !(newC in bg)

    merge_comps!(bg, R, newR; junctiontype = OneJunction)
    @test length(junctions(bg)) == 3
    @test nv(bg) == 7
    @test ne(bg) == 7
end

@testset "Simple Reaction System" begin
    rn = @reaction_network ABC begin
        r, A + B --> C
    end

    bg_rn = BondGraph(rn, simplify=false)
    @test bg_rn.name == :ABC
    @test nv(bg_rn) == 9
    @test ne(bg_rn) == 8

    bg_rn = BondGraph(rn, simplify=true)
    @test nv(bg_rn) == 5
    @test ne(bg_rn) == 4

    # Checking that a "reverse" direction bond is included
    bond_rev = bonds(bg_rn)[end]
    @test componentnames(bond_rev) == (:C, :Re1)

    # check that rate symbol 'r' was used
    re_sys = system(bg_rn[:Re1])
    @test :r in tosymbol.(parameters(re_sys))
end

@testset "Reversible MM" begin
    rn = @reaction_network MM_reversible begin
        (k1, k2), E + S <--> C
        (k3, k4), C <--> E + P
    end

    bg_rn = BondGraph(rn; chemostats = [:S, :P])

    @test name(bg_rn) == :MM_reversible
    @test nv(bg_rn) == 10
    @test ne(bg_rn) == 10

    # only the first two reaction rate symbols are captured
    rate_syms = tosymbol.(parameters(system(bg_rn)))
    @test :Re1₊k1 in rate_syms
    @test :Re2₊k3 in rate_syms
end

@testset "Stoichiometry Test" begin
    rn = @reaction_network Stoichiometry begin
        k, 3A + 2B --> 5C
    end

    bg_rn = BondGraph(rn)

    @test nv(bg_rn) == 8
    @test ne(bg_rn) == 7

    tfs = BondGraphs.filterbytype(Transformer, junctions(bg_rn))
    @test length(tfs) == 3
end

@testset "SERCA" begin
    rn = @reaction_network SERCA begin
        (kf, kr), P1 + MgATP <--> P2
        (kf, kr), P2 + H <--> P2a
        (kf, kr), P2 + 2Cai <--> P4
        (kf, kr), P4 <--> P5 + 2H
        (kf, kr), P5 <--> P6 + MgADP
        (kf, kr), P6 <--> P8 + 2Casr
        (kf, kr), P8 + 2H <--> P9
        (kf, kr), P9 <--> P10 + H
        (kf, kr), P10 <--> P1 + Pi
    end

    chemostats = ["MgATP", "MgADP", "Pi", "H", "Cai", "Casr"]
    bg_rn = BondGraph(rn; chemostats)

    @test nv(bg_rn) == 46
    @test ne(bg_rn) == 49
end
