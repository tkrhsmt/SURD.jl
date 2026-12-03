```@meta
CurrentModule = SURD
```

# SURD states

[`surd_state`](@ref) gives the unique, redundant, and synergistic information
at each observation, in nats. A state is the joint histogram bin containing
the target and all agent values. Observations in the same bin receive the
same contributions.

## Contributions at each observation

Pass a nonempty target vector and a tuple of one or more agent vectors. All
series must contain finite real values and have the same length, with index
`i` referring to the same observation in every series. `SURD.Histogram(2)`
uses two bins per variable. Use `SURD.Histogram()` for automatic bin selection.

Here two sensors report the same noisy reading of a binary target. All the
information they provide is shared, so it appears in the redundancy of agents
1 and 2, `states["r"]["1,2"]`.

```jldoctest states
julia> using SURD

julia> target = [0, 0, 0, 1, 1, 1];

julia> sensor = [0, 0, 1, 0, 1, 1];

julia> agents = (sensor, sensor); method = SURD.Histogram(2);

julia> states = surd_state(target, agents, method);

julia> round.(states["r"]["1,2"]; digits=4)
6-element Vector{Float64}:
 0.0959
 0.0959
 0.0
 0.0
 0.0959
 0.0959
```

Agent numbers are their one-based positions in the input tuple. Each component
is a vector in observation order. For example, `states["u"]["1"][i]` gives
agent 1's unique contribution at observation `i`, and `states["s"]["1,2"][i]`
gives the synergy of agents 1 and 2. Pass `log=true` to print the number of
observations and occupied bins.

## Weights, signs, and the aggregate decomposition

For a target bin `y` and an agent subset `A`, the pointwise information is
`log(p(y | x_A) / p(y))`. SURD ranks subsets of each size by their average
pointwise information conditional on `y`. Starting from zero, the change in
pointwise information at each selected step gives the local increment for
the corresponding component.

By default (`weighted=true, signed=false`), each contribution is
`p(bin) * max(0, increment)`. For the first observation, a sensor reading of
zero raises the probability of a zero target from `1/2` to `2/3`. The joint
bin `(0, 0, 0)` occurs twice in six observations, so its contribution is
`(2/6) * log((2/3) / (1/2)) ≈ 0.0959` nats.

Set `signed=true` to keep negative increments and `weighted=false` to give
each increment without the bin probability. At observation 3, the reading
lowers the probability of the observed target from `1/2` to `1/3`.

```jldoctest states
julia> signed_states = surd_state(target, agents, method; signed=true, weighted=false);

julia> redundancy = signed_states["r"]["1,2"];

julia> redundancy[3] ≈ log(2/3)
true
```

With these settings, the mean over observations recovers the component in nats.
To compare it with [`surd`](@ref), multiply the corresponding fraction by the
total information from the same histogram.

```jldoctest states
julia> using Statistics: mean

julia> aggregate = surd(target, agents, method);

julia> mean(redundancy) ≈ aggregate["r"]["1,2"] * aggregate["total"]
true
```

## Look up new observations

Use `pdf=true` to store each component as a sparse grid. The vectors in
`grid["edges"]` give the bin boundaries in `(target, agents...)` order.
For example, `grid["r"]["1,2"][iy, i1, i2]` indexes redundancy by the target
bin and the two agent bins. Each bin includes its lower edge and excludes
its upper edge.

For a signed, probability-weighted grid (`signed=true, weighted=true`), the
sum over all bins gives the aggregate component in nats. Each occupied bin's
probability enters the sum once.

```jldoctest states
julia> grid = surd_state(target, agents, method; pdf=true);

julia> size(grid["r"]["1,2"])
(2, 2, 2)

julia> points = [(0, 0, 0), (0, 0, 1), (2, 0, 0)];

julia> lookup = surd_state_from_grid(grid, points);

julia> round.(lookup["r"]["1,2"]; digits=4)
3-element Vector{Union{Missing, Float64}}:
 0.0959
 0.0
  missing
```

[`surd_state_from_grid`](@ref) returns the fitted contributions in query order.
The first point falls in an occupied bin, the second in an empty bin (zero),
and the third outside the fitted grid (`missing`). It also accepts a matrix
with one point per column, a vector of coordinate vectors, or aligned series
as in `surd_state_from_grid(grid, target, agents)`.
