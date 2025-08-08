function single_source_dynamics(i, x, u, P, M, A, AN, C, G, Gn, Gb)

    xᵢ = x[i, :, :]  # Shape: (populations, variables)
    np, nk = size(xᵢ)

    # === Parameters ===
    SA      = P["SA"]
    SNMDA   = P["SNMDA"]
    GEa     = P["GEa"]
    GEn     = P["GEn"]
    GIa     = P["GIa"]
    GIb     = P["GIb"]
    IncludeMH = get(P, "IncludeMH", true)

    # === Reversal potentials ===
    VL, VE, VI, VN, VB = -70.0, 60.0, -90.0, 10.0, -100.0
    VM, VH = -52.0, -30.0

    # === Capacities ===
    CV = exp.(P["CV"]) .* [128*3, 128, 64, 128, 64, 128, 64, 128]' ./ 1000

    # === Time constants ===
    KE = exp.(-P["T"][:, 1]) * 1000 / 2.2
    KI = exp.(-P["T"][:, 2]) * 1000 / 5.0
    KN = exp.(-P["T"][:, 3]) * 1000 / 100.0
    KB = exp.(-P["T"][:, 4]) * 1000 / 300.0
    KM = exp.(-P["T"][:, 5]) * 1000 / 160.0
    KH = exp.(-P["T"][:, 6]) * 1000 / 100.0

    # === Mean firing output m(V) ===
    VR = -52.0 .+ exp.(P["S"])
    VR = vec(VR)
    R = 2 / 3
    V = xᵢ[:, 1]          # This is already 8×1
    FF = 1.0 ./ (1.0 .+ exp.(-R .* (V .- VR)))
    m = clamp.(FF, 0.0, 1.0)
    m = vec(m)            # Ensure m is 8×1, not 8×8 from broadcasting

    #@show size(VR)
    #@show size(R)
    #@show size(V)
    #@show size(FF)

    # === Extrinsic drive ===
    a = [
        A[1] * m[2],
        A[2] * m[4],
        A[3] * m[6],
        A[4] * m[7],
        A[5] * m[8]
    ]
    an = [
        AN[1] * m[2],
        AN[2] * m[4],
        AN[3] * m[6],
        AN[4] * m[7],
        AN[5] * m[8]
    ]

    #@show size(G)
    #@show size(m)

    # === Intrinsic input ===
    E  = (G[:, :, i]  .* GEa) * m
    EN = (Gn[:, :, i] .* GEn) * m
    I  = (G[:, :, i]  .* GIa) * m
    IB = (Gb[:, :, i] .* GIb) * m

    # === M- and H-current gating (optional) ===
    if IncludeMH
        GIm = Diagonal(4 .* [1,1,1,1,1,1,1,1] .* exp.(P["Mh"]))
        GIh = Diagonal(4 .* [0,0,0,0,0,1,0,1] .* exp.(P["Hh"]))
        h = 1 .- 1.0 ./ (1.0 .+ exp.(-(2/3) .* (vec(V) .- VH)))
        Im = GIm * m
        Ih = GIh * h
    else
        Im = zeros(np)
        Ih = zeros(np)
    end

    # === Background and external input ===
    BE = exp(P["E"]) * 0.8
   
    # External input scaling
    dU = u * C[i]  # scalar * scalar = scalar, or vector * scalar = vector

    #if isa(dU, AbstractVector) && length(dU) ≥ 2
    #    E[8] += dU[2]
    #    E[2] += dU[1]
    #elseif isa(dU, Number)
        E[[8, 7]] .+= dU
    #else
    #    error("Unsupported input format for dU: $(typeof(dU))")
    #end

    E     = (E  .+ BE .+ dot(SA, a)) * 2
    EN    = (EN .+ BE .+ dot(SNMDA, an)) * 2

    if length(u) > 1
        E[8] += dU[2]
        E[2] += dU[1]
    else
        E[[8, 7]] .+= dU
    end

    if haskey(P, "thi")
        E[8]  += exp(P["thi"])
        EN[8] += exp(P["thi"])
    end

    #@show size(x)
    #@show size(xᵢ)
    #@show size(CV)
    #@show size(xᵢ)
    #@show size(V)

    # === Voltage dynamics ===
    Vdot = (1.0 ./ vec(CV)) .* (
        (VL .- V) .+
        xᵢ[:, 2] .* (VE .- V) .+
        xᵢ[:, 3] .* (VI .- V) .+
        xᵢ[:, 4] .* (VN .- V) .* mg_switch(V) .+
        xᵢ[:, 5] .* (VB .- V) .+
        xᵢ[:, 6] .* (VM .- V) .+
        xᵢ[:, 7] .* (VH .- V)
    )
    #@show size((1.0 ./ vec(CV)) .* (VL .- V))
    #@show size(mg_switch(V))
    #@show size(E)
    #@show size(I)
    #@show size(KE)

    # === Conductance dynamics ===
    gEdot = (E    .- xᵢ[:, 2]) .* KE
    gIdot = (I    .- xᵢ[:, 3]) .* KI
    gNdot = (EN   .- xᵢ[:, 4]) .* KN
    gBdot = (IB   .- xᵢ[:, 5]) .* KB
    gMdot = (Im   .- xᵢ[:, 6]) .* KM
    gHdot = (Ih   .- xᵢ[:, 7]) .* KH

    # === Return full state derivative ===
    f = zeros(np, nk)
    #@show size(Vdot)
    #@show size(gEdot)
    f[:, 1] .= vec(Vdot)
    f[:, 2] .= vec(gEdot)
    f[:, 3] .= vec(gIdot)
    f[:, 4] .= vec(gNdot)
    f[:, 5] .= vec(gBdot)
    f[:, 6] .= vec(gMdot)
    f[:, 7] .= vec(gHdot)

    return f
end
