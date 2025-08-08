"""
default_parameters()

Returns a default parameter struct or dictionary for testing.
"""
function default_parameters()
    return Dict(
        :A => [zeros(8,8) for _ in 1:5],
        :AN => [zeros(8,8) for _ in 1:5],
        :C => zeros(1, 1),
        :H => zeros(8,8),
        :Hn => zeros(8,8),
        :Gb => zeros(8,8),
        :T => ones(8, 6),
        :CV => zeros(8),
        :Mh => zeros(8),
        :Hh => zeros(8),
        :S => zeros(8),
        :ID => 0.0,
        :CT => 0.0,
        :TC => 0.0,
        :D => [0.0, 0.0],
        :scale_NMDA => 0.0
    )
end