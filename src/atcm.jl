function atcm(x::Array{Float64,3}, u::Union{Number, AbstractVector}, P::Dict, M::Dict)
    ns, np, nk = size(x)
    f = similar(x)

    # Unpack parameters once
    A  = [exp.(P["A"][i]) for i in 1:length(P["A"])]
    AN = [exp.(P["AN"][i]) for i in 1:length(P["AN"])]
    C  = exp.(P["C"])
    G  = M["G"]
    Gn = M["Gn"]
    Gb = M["Gb"]


    for s in 1:ns
        #x_s = view(x, s, :, :)  # shape [1, np, nk]
        #x_mat = Matrix(reshape(x_s, size(x, 2), size(x, 3)))  # shape [np, nk]
        x_mat = copy(x) #@view x[s, :, :]  # shape: (np, nk)

        f_s = single_source_dynamics(
            s,                       # index
            x_mat,                   # [np, nk]
            u, P, M,                 # inputs and parameters
            A, AN, C, G, Gn, Gb
        )

    f[s, :, :] .= f_s
    end

    return vec(f), nothing, nothing
end
