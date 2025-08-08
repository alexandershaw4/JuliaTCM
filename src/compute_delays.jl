function compute_delays(P::Dict, M::Dict)
    # Delay matrix (ns × ns)
    ns = M["ns"]  # number of sources
    delay_base = haskey(P, "D") ? exp.(P["D"]) : fill(1.0, ns, ns)

    # Optional scaling factor
    scaling = haskey(M, "delay_scaling") ? M["delay_scaling"] : 1.0

    return delay_base * scaling
end