function mg_switch(V::AbstractArray)
    return 1.0 ./ (1 .+ 0.2 .* exp.(-0.062 .* V))
end