function compute_delay_matrix(P::Dict, np::Int, nk::Int, ns::Int)
    CT = 8.0  # corticothalamic
    TC = 3.0  # thalamocortical

    # Cortico-thalamic delay matrix
    Tc = zeros(np, np)
    Tc[7:8, 1:6] .= CT * exp(P["CT"])  # L6 → thal
    Tc[1:6, 7:8] .= TC * exp(P["TC"])  # thal → L6
    Tc ./= 1000.0

    # Expand to full size (states × states)
    Tc_big = kron(ones(nk, nk), kron(Tc, ones(ns, ns)))

    # Population-specific intrinsic delays
    IDvals = [2, 1, 1, 1, 1, 2, 1, 2] .* exp(P["ID"])
    IDvals ./= 1000.0
    ID = repeat(IDvals, inner = nk)
    ID = kron(ID', ones(np * nk, 1))  # row-wise repeat for each state

    # Optional: add inter-pop/same-source delay mask if needed
    D = Tc_big + ID
    return D
end