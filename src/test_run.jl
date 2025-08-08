# ================================
# Thalamo-Cortical Model Simulation
# Euler integration of dx/dt = f(x, u, P, M)
# using a conductance-based neural mass model
# ================================

using Pkg
Pkg.activate(".")

using Pkg
Pkg.add("Plots")
using Plots

# Load the model
using ThalamoCorticalModel

# Dummy input
x = zeros(1, 8, 7)  # e.g., 10 timesteps, 8 states, 1 source
u = 1
P = Dict(
    "A"  => fill(log(0.1), 5),
    "AN" => fill(log(0.1), 5),
    "C" => fill(log(1.0), 8),
    "H" => fill(log(1.0), 8),
    "Hn" => fill(log(1.0), 8),
    "Gb" => fill(log(1.0), 8),
    "J" => fill(log(1.0), 8),
    "L" => fill(log(1.0), 8),
    "Lc" => fill(log(1.0), 8),
    "d" => [log(0.2), log(0.5)],
    "SA" => ones(5),
    "SNMDA" => ones(5),
    "GEa" => ones(8),
    "GEn" => ones(8),
    "GIa" => ones(8),
    "GIb" => ones(8),
    "CV" => ones(8)',
    "T" => ones(6)',
    "S" => ones(8)',
    "E" => 1,
    "IncludeMH" => true,
    "Mh" => ones(8)',
    "Hh" => ones(8)',
    "CT" => 1,
    "TC" => 1,
    "ID" => ones(8)
)
M = Dict(
    "x" => zeros(1, 8, 7),
    "Hz" => 1.0:1.0:40.0,
    "f" => atcm,
    "smooth" => true,
    "G" => ones(8, 8, 1),   # Added
    "Gn" => ones(8, 8, 1),  # Added
    "Gb" => ones(8, 8, 1)   # Added
)

# Run dynamics
y, _, _ = atcm(x, u, P, M)

# Simulation parameters
T = 1.0               # total time (seconds)
dt = 0.001            # timestep
nsteps = Int(T / dt)  # number of time steps
time = 0:dt:T-dt      # time vector


# Storage for timeseries
X = Array{Float64, 4}(undef, 1, 8, 7, nsteps)  # [ns, np, nk, t]

# Input: sinusoidal external input
uvec = sin.(2π * 10 .* time)  # 10 Hz input

# Euler integration loop
for t in 1:nsteps
    uu = uvec[t]                # external input at time t
    dx, _, _ = atcm(x, uu, P, M)   # get dx/dt
    x .+= dt .* reshape(dx, size(x))  # Euler update
    X[:, :, :, t] = x              # store state
end

plot()  # initialize empty plot
for i in 1:8
    plot!(time, X[1, i, 1, :], label = "Pop $i")
end
display(current())  # optional in scripts
xlabel!("Time (s)")
ylabel!("Membrane potential (V)")
title!("Voltage dynamics (state 1)")

# Compute spectra
#csd, w, mag, pha = laplace_transfer_function(P, M, u)

#println("Success. Shapes:")
#println(size(csd))  # Should be (freqs, sources, sources)
