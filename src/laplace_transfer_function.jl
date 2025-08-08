function laplace_transfer_function(P::Dict, M::Dict, U::Vector{Float64})
    # compute A, B, C matrices via Jacobian, delays, etc.
    # linearised system:
    # Y(s) = C * (sI - A)^(-1) * B * U(s)
    
    # === Setup ===
    Hz = M["Hz"]
    w = Hz
    ω = 2π .* Hz
    x0 = vec(M["x"])
    Ns = size(M["x"], 1)
    C = exp.(P["J"])

    # === Delay matrix ===
    _, _, Dmat = M["f"](M["x"], 0.0, P, M)
    Dmat = replace_missing(Dmat, 0.0)  # Replace NaNs with zeros

    # === Linearisation ===
    f = M["f"]
    fx, A, _ = f(M["x"], 0.0, P, M)
    B = compute_jacobian(x -> f(x, U, P, M)[1], M["x"], 1e-6)

    # === Delay operator ===
    Dexp = [expm(-1im * ω[j] * Dmat) for j in 1:length(w)]

    # === Loop over sources ===
    PSD = zeros(length(w), Ns)
    MAG = Vector{Matrix{ComplexF64}}(undef, Ns)
    PHA = Vector{Matrix{Float64}}(undef, Ns)

    for s = 1:Ns
        win = s:Ns:length(A)
        AA = A[win, win]
        BB = B[win] * exp(P["C"][s])
        MG = zeros(length(AA), length(w))

        for j = 1:length(w)
            D_w = Dexp[j][win, win]
            CsI = exp(P["d"][2]) + 1im * ω[j] * I(length(AA))
            Jm = D_w * (CsI - AA)
            Ym = Jm \ BB + (Jm \ x0[win])
            MG[:, j] = Ym
        end

        y = C' * MG
        MAG[s] = MG
        PHA[s] = angle.(MG) .* (180 / π)
        PSD[s, :] .= exp(P["L"][s]) .* abs.(y)
    end

    # === Cross Spectral Density ===
    CSD = zeros(ComplexF64, length(w), Ns, Ns)
    for i = 1:Ns, j = 1:Ns
        if i == j
            CSD[:, i, j] .= PSD[i, :]
        else
            CSD[:, i, j] .= exp(P["Lc"][i]) .* PSD[i, :] .* conj.(PSD[j, :])
            CSD[:, j, i] .= CSD[:, i, j]
        end
    end

    # === Optional smoothing ===
    if haskey(M, "smooth") && M["smooth"]
        Δf = mean(diff(w)) * exp(P["d"][1])
        for i = 1:Ns, j = 1:Ns
            CSD[:, i, j] .= smooth(CSD[:, i, j], Δf)
        end
    end

    return CSD, w, MAG, PHA
end

# === Utilities ===
function compute_jacobian(f::Function, x::AbstractVector, ε::Float64)
    n = length(x)
    J = zeros(n, n)
    fx = f(x)
    for i in 1:n
        dx = zeros(n)
        dx[i] = ε
        J[:, i] = (f(x + dx) - fx) / ε
    end
    return J
end

replace_missing(x, v) = replace!(copy(x), NaN => v)

function smooth(x::Vector{<:Real}, width::Float64)
    kernel = exp.(-0.5 .* ((1:length(x)) .- length(x)/2).^2 ./ width^2)
    kernel ./= sum(kernel)
    return conv(x, kernel, pad=1)[1:length(x)]
end