function compute_jacobian(f::Function, x::Vector{Float64}, u::Vector{Float64}, P::Dict, M::Dict; epsilon::Float64=1e-6)
    n = length(x)
    J = zeros(n, n)
    fx = f(x, u, P, M)

    for i in 1:n
        dx = zeros(n)
        dx[i] = epsilon
        J[:, i] = (f(x + dx, u, P, M) - fx) / epsilon
    end

    return J
end