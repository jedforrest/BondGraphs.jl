@testset "AbstractElements" begin
    r_element = Component(Resistance(), [e ~ R * f], [e], [f], name=:r)
    c_element = Component(Compliance(), [D(q) ~ f, q ~ C * e], [e], [f], [q], name=:c)
    i_element = Component(Inertance(), [D(p) ~ e, p ~ L * f], [e], [f], [p], name=:i)

    @test isequal(efforts(r_element), [e])
    @test isequal(flows(c_element), [f])
    @test isequal(states(c_element), [q])
    @test isequal(constitutive_relations(i_element), [D(p) ~ e, p ~ L * f])
    @test length(BondGraphs.variables(i_element)) == 3
end

@testset "Ports" begin
    port = Port(:port_1, :parent, e, f)

    @test nameof(system(port, namespaced=true)) == :parent₊port_1
    @test nameof(system(port, namespaced=false)) == :port_1
    @test is_connected(port) == false
    @test isnothing(port.inbound)
    @test portweight(port) == 0

    @test repr(effort(port)) == "port_1₊e(t)"
    @test repr(flow(port)) == "port_1₊f(t)"

    @test repr(equations(system(port))) == "Equation[e(t) ~ e(t), f(t) ~ f(t)]"
    # testing composition and hierarchy
    toplevelsys = System(Equation[], t, [], []; name = :top) ∘ system(port)
    @test repr(equations(toplevelsys)) == "Equation[e(t) ~ port_1₊e(t), f(t) ~ port_1₊f(t)]"
end

@testset "Creating Components" begin
    eqs = [D(q) ~ f, q ~ C * e]

    @named cap = Component(Compliance(), eqs, [e], [f], [q]; q = 2, C = 5)

    @test elementtype(cap) == Compliance
    @test name(cap) == :cap
    @test repr(cap) == "1-port C-Component cap"
    @test get_ic(cap, :q) == 2
    @test get_ic(cap, :C) == 5

    port = cap.ports[1]
    @test cap[1] == port
    @test cap[:port_1] == port

    @test length(equations(cap)) == 4
    @test length(constitutive_relations(cap)) == 2
end

@testset "Creating Junctions" begin
    j0 = Component(ZeroJunction(), name=:𝟎)
    j1 = Component(OneJunction(), name=:𝟏)
    @test name(j0) == :𝟎
    @test name(j1) == :𝟏

    @test length(ports(j0)) == length(ports(j1)) == 0

    for i in 1:3
        _port = Port(i, :parent, e, f)
        _port.inbound = true
        push!(j0.ports, _port)
        push!(j1.ports, _port)
    end

    cr = constitutive_relations(j0)
    @test repr(cr[1]) == "port_1₊e(t) ~ port_2₊e(t)"
    @test repr(cr[2]) == "port_1₊e(t) ~ port_3₊e(t)"
    @test repr(cr[3]) == "port_1₊f(t) + port_2₊f(t) + port_3₊f(t) ~ 0"

    cr = constitutive_relations(j1)
    @test repr(cr[1]) == "port_1₊e(t) + port_2₊e(t) + port_3₊e(t) ~ 0"
    @test repr(cr[2]) == "port_1₊f(t) ~ port_2₊f(t)"
    @test repr(cr[3]) == "port_1₊f(t) ~ port_3₊f(t)"
end

@testset "BondGraph Construction" begin
    # imported from library
    @named rcomp = resistor()
    @named ccomp = capacitor()
    @named kcl = zerojunction()
    b1 = Bond(rcomp, kcl)
    b2 = Bond(ccomp, kcl)
    bg = BondGraph([rcomp, ccomp, kcl], [b1, b2], name="RC Circuit")

    @test name(bg) == Symbol("RC Circuit")
    @test components(bg) == [rcomp, ccomp, kcl]
    @test elements(bg) == [rcomp, ccomp]
    @test junctions(bg) == [kcl]
    @test bonds(bg) == [b1, b2]

    # compare to bonds only construction
    # bg2 = BondGraph([b1, b2], name="RC Circuit")
    @test_broken components(bg) == components(bg2)
end

@testset "Graph functions" begin
    @named r = resistor()
    @named c = capacitor()
    @named i = inductor()
    @named kvl = onejunction()
    b1 = Bond(c, kvl)
    b2 = Bond(kvl, r)
    b3 = Bond(kvl, i)
    bg = BondGraph([c, r, i, kvl], [b1, b2, b3], name=:RCI)

    @test eltype(BondGraph) == Int
    @test eltype(bg) == Int
    @test edgetype(BondGraph) == Graphs.SimpleEdge{Int}
    @test edgetype(bg) == Graphs.SimpleEdge{Int}

    @test is_directed(bg)

    @test collect(labels(bg.graph)) == [:c, :r, :i, :kvl]
    @test collect(edge_labels(bg.graph)) == [(:c, :kvl), (:kvl, :r), (:kvl, :i)]

    @test ne(bg) == 3
    @test nv(bg) == 4

    # example graph functions
    @test Δ(bg) == 3
    @test Graphs.density(bg) == 0.25
    @test Array(adjacency_matrix(bg)) == [0 0 0 1; 0 0 0 0; 0 0 0 0; 0 1 1 0]

    # removing components and bonds
    rem_edge!(bg.graph, 1, 4)  # c, kvl
    rem_vertex!(bg.graph, 1)  # c
    @test ne(bg) == 2
    @test nv(bg) == 3

    # metagraph getindex
    @test bg[] == "RCI"
    @test bg[:r] == r
    @test bg[:kvl, :i] == b3
end

@testset "BondGraph Modification" begin
    @named r = resistor()
    @named c = capacitor()
    @named i = inductor()
    @named v = voltagesource()
    @named kcl = zerojunction()  # 0-junction
    @named kvl = onejunction()  # 1-junction
    @named model = BondGraph()

    model[:r] = r
    model[:c] = c
    model[:i] = i
    for newcomp in [v, kcl, kvl]
        add_comp!(model, newcomp)
    end
    @test nv(model) == 6

    model[:kvl, :kcl] = Bond(kvl, kcl)
    @test length(kcl.ports) == 1 && is_connected(kcl[1])

    @test remove_comp!(model, kvl)
    @test length(kcl.ports) == 1 && !is_connected(kcl[1])
    @test nv(model) == 5
    @test ne(model) == 0

    connect!(model, r, kcl)
    connect!(model, c, kcl)
    connect!(model, kcl, i)
    @test ne(model) == 3
    @test length(kcl.ports) == 3 && all(is_connected, kcl.ports)

    disconnect!(model, kcl, i)
    @test ne(model) == 2
    @test length(kcl.ports) == 3 && !is_connected(kcl[3])
    connect!(model, kcl, i)

    @test swap!(model, kcl, kvl)
    @test (kvl in components(model)) && !(kcl in components(model))
    @test ne(model) == 3
    @test inneighbor_comps(model, kvl) == [:r, :c]
    @test outneighbor_comps(model, kvl) == [:i]
end

@testset "Inserting Nodes" begin
    bg = RCI()

    bond_kvl_c = bg[:kvl, :c]
    bond_kvl_r = bg[:kvl, :r]

    tf = transformer(2)
    insert_comp!(bg, bond_kvl_c, tf)

    @named kcl = zerojunction()
    insert_comp!(bg, bond_kvl_r, kcl)

    @test tf in components(bg) && kcl in components(bg)
    @test nv(bg) == 7
    @test ne(bg) == 6
end

@testset "Reversing Bonds" begin
    bg = RCI()
    c, kvl = bg[:c], bg[:kvl]
    old = bg[:kvl, :c]
    kvlport, cport = ports(old)

    newbond = reverse_bond!(bg, old)
    @test repr(newbond) == "c ⇀ kvl"
    @test haskey(bg.graph, :c, :kvl) && !haskey(bg.graph, :kvl, :c)
    @test ne(bg) == 4
    @test ports(newbond) == (cport, kvlport)  # same ports, swapped roles
    @test !cport.inbound && kvlport.inbound

    # tuple form, and reversing back
    reverse_bond!(bg, (c, kvl))
    @test haskey(bg.graph, :kvl, :c) && !haskey(bg.graph, :c, :kvl)

    @test_throws ErrorException reverse_bond!(bg, (c, kvl))  # not connected that way
end

@testset "Construction Failure" begin
    @named rcomp = resistor()
    @named ccomp = capacitor()
    @named kvl = onejunction()
    b1 = Bond(rcomp, kvl)
    b2 = Bond(ccomp, kvl)
    bg = BondGraph([rcomp, ccomp, kvl], [b1, b2], name="RC")

    @test_logs (:warn, "Component 'rcomp' already in model") add_comp!(bg, rcomp)

    @named v = voltagesource()
    @test_throws ErrorException connect!(bg, v, kvl)
    @test_throws ErrorException connect!(bg, ccomp, rcomp)

    @test_logs (:warn, "Component 'v' not in model") remove_comp!(bg, v)

    tf = transformer(2)
    add_comp!(bg, tf)
    @test_logs (:warn, "New comp must have a greater or equal number of ports than the old comp") swap!(bg, tf, ccomp)

    # if inserting a node fails, the original nodes should still remain connected
    @named icomp = inductor()
    @test_throws ErrorException insert_comp!(bg, b1, icomp)
    @test b1 in bg
end

@testset "Simplifying Junctions" begin
    bg = RCI()
    C, R, I, SS, J1 = bg[:c], bg[:r], bg[:i], bg[:v], bg[:kvl]

    # adding redundancies
    J1_new_1 = onejunction(; name = :new1_1)
    J1_new_2 = onejunction(; name = :new1_2)
    insert_comp!(bg, (J1, C), J1_new_1)
    insert_comp!(bg, (J1, R), J1_new_2)
    connect!(bg, J1_new_1, J1_new_2)

    J0_new_1 = zerojunction(; name = :new0_1)
    J0_new_2 = zerojunction(; name = :new0_2)
    add_comp!(bg, J0_new_1)
    connect!(bg, J1, J0_new_1)
    insert_comp!(bg, (SS, J1), J0_new_2)

    # Removing junction redundancies
    juncs = junctions(bg)
    zero_juncs = filter(j -> j isa Component{ZeroJunction}, juncs)
    one_juncs = filter(j -> j isa Component{OneJunction}, juncs)
    @test length(zero_juncs) == 2 && length(one_juncs) == 3

    simplify_junctions!(bg, squash_identical = false)
    zero_juncs = filter(j -> j isa Component{ZeroJunction}, junctions(bg))
    @test length(zero_juncs) == 0
    @test nv(bg) == 7
    @test ne(bg) == 7

    # Squashing junction duplicates into a single junction
    # FIXME doesn't like swapping with another component already in the graph
    # need to write code instead of using 'swap!'
    # simplify_junctions!(bg)
    # one_juncs = filter(j -> j isa Component{OneJunction}, junctions(bg))
    @test_broken length(one_juncs) == 1
    @test_broken nv(bg) == 5
    @test_broken ne(bg) == 4
end
