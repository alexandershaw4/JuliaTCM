# test_thalamocortical.jl

using Pkg
Pkg.activate(".")

# Make sure the model package is accessible
push!(LOAD_PATH, expanduser("~/Dropbox/code/ThalamoCorticalModel/src"))

using ThalamoCorticalModel
using Random, LinearAlgebra, Plots

# Seed RNG
Random.seed!(42)

# --- Step 1: Get default parameters and model setup ---
P, M = default_parameters()

# Use dummy input u (flat input for each source)
ns = M[:ns]  # number of sources
u = ones(ns) .* 0.1

# Initial states (e.g., small perturbation around resting)
x0 = 1e-3 .* randn(ns, M[:np], M[:nk])

# --- Step 2: Evaluate model dynamics at a single time step ---
dx, _, _ = atcm(x0, u, P, M)

println("dx shape: ", size(dx))
println("First few values of dx:")
println(dx[1:10])

# --- Step 3: Visualise dynamics over time ---

# Simulate for a few steps
tmax = 100
dt = 0.1
nt = Int(tmax/dt)
xhist = zeros(ns, M[:np], M[:nk], nt)
xhist[:,:,:,1] .= x0

for t = 2:nt
    dx, _, _ = atcm(xhist[:,:,:,t-1], u, P, M)
    xhist[:,:,:,t] .= xhist[:,:,:,t-1] .+ dx .* dt
end

# Plot voltage trace from one population in first source
v_trace = xhist[1, 1, 1, :]  # source 1, population 1, state 1 (V)

plot((0:nt-1) .* dt, v_trace, lw=2, label="V(t)")
xlabel!("Time (ms)")
ylabel!("Membrane potential (a.u.)")
title!("Thalamo-Cortical Model Voltage Trace")
