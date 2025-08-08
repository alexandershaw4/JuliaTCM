__precompile__(false)

module ThalamoCorticalModel

# === Imports ===
using LinearAlgebra
using SparseArrays

# === Exports ===
export atcm, single_source_dynamics, compute_delays, compute_jacobian, laplace_transfer_function

# === Include source files ===
include("atcm.jl")                  # Your main atcm function
include("single_source_dynamics.jl")
include("compute_delays.jl")
include("compute_jacobian.jl")
include("laplace_transfer_function.jl")
include("compute_intrinsic_conductances.jl")
include("default_parameters.jl")
include("mg_switch.jl")
include("compute_delay_matrix.jl")

end  # module

