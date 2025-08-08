using Pkg
Pkg.activate(".")

using .ThalamoCorticalModel
using .ThalamoCorticalModel.LaplaceTransfer

push!(LOAD_PATH, "/Users/alexandershaw/Library/CloudStorage/Dropbox/code/ThalamoCorticalModel/src")

function run_laplace_test()
    

    P, M = default_parameters()
    M["Hz"] = 1:50
    M["x"]  = randn(8, 5, 2) * 0.01  # or result from fixed-point
    U = 1.0  # or zeros(length(M["Hz"]))

    Y, w, G, units = LaplaceTransfer.compute_laplace_transfer(P, M, U)

    # Plot or return for inspection
    return Y
end