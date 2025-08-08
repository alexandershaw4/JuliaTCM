function compute_intrinsic_conductances(
    x::Matrix{Float64}, 
    p::Int,
    G::Vector{Float64}, 
    Gn::Vector{Float64}, 
    Gb::Vector{Float64}, 
    P::Dict
)
    # Placeholder: simple defaults
    gE = G[1] * x[p, 3]  # AMPA-like
    gI = G[2] * x[p, 4]  # GABA-A
    gN = Gn[1] * x[p, 5] # NMDA
    gB = Gb[1] * x[p, 6] # GABA-B
    return gE, gI, gN, gB
end