using Optim
using Random

"""
    get_bd(r, a) -> (birth, death)

Convert turnover `r = birth - death` and relative extinction `a = death/birth`
back into birth and death rates.
"""
get_bd(r, a) = (-r / (a - 1), -a * r / (a - 1))

"""
    get_ra(b, d) -> (turnover, relative extinction)

Inverse of `get_bd`.
"""
get_ra(b, d) = (b - d, d / b)

"""
    p0_exact(t, l, m, rho) -> BigFloat

Exact-arithmetic fallback for `p0`, used when Float64 evaluation overflows.
"""
function p0_exact(t, l, m, rho)
    T, L, M, R = BigFloat(t), BigFloat(l), BigFloat(m), BigFloat(rho)
    e = exp(-(L - M) * T)
    return big"1" - R * (L - M) / (R * L + (L * (big"1" - R) - M) * e)
end

"""
    p0(t, l, m, rho) -> Float64

Probability that an individual alive at time `t` before present has no sampled
descendants, assuming no past sampling. Falls back to `BigFloat` arithmetic
when the Float64 result is not finite (Stadler 2010, remark 3.2).
"""
function p0(t, l, m, rho)
    e = exp(-(l - m) * t)
    res = 1 - rho * (l - m) / (rho * l + (l * (1 - rho) - m) * e)
    return isfinite(res) ? res : Float64(p0_exact(t, l, m, rho))
end

"""
    p1_exact(t, l, m, rho) -> BigFloat

Exact-arithmetic fallback for `p1`.
"""
function p1_exact(t, l, m, rho)
    T, L, M, R = BigFloat(t), BigFloat(l), BigFloat(m), BigFloat(rho)
    e = exp(-(L - M) * T)
    num = R * (L - M)^2 * e
    den = (R * L + (L * (big"1" - R) - M) * e)^2
    return num / den
end

"""
    p1(t, l, m, rho) -> Float64

Probability that an individual alive at time `t` has exactly one sampled
extant descendant and no sampled extinct descendants. Uses common subexpression
elimination and falls back to `BigFloat` on non-finite results. A zero result
is clamped to `floatmin(Float64)` so downstream logarithms stay finite
(Stadler 2010, remark 3.2).
"""
function p1(t, l, m, rho)
    ert = exp(-(l - m) * t)
    num = rho * (l - m)^2 * ert
    den = (rho * l + (l * (1 - rho) - m) * ert)^2
    res = num / den
    isfinite(res) || (res = Float64(p1_exact(t, l, m, rho)))
    # A zero or non-finite probability would poison the downstream log().
    return isfinite(res) && res != 0.0 ? res : floatmin(Float64)
end

"""
    intp1_exact(t, l, m) -> BigFloat

Exact-arithmetic fallback for `intp1`.
"""
function intp1_exact(t, l, m)
    T, L, M = BigFloat(t), BigFloat(l), BigFloat(m)
    e = exp(-(L - M) * T)
    return (big"1" - e) / (L - M * e)
end

"""
    intp1(t, l, m) -> Float64

Integration constant c_2 from equation A.2 of Cusimano et al. (2012), used for
inverse-transform sampling of missing speciation times.
"""
function intp1(t, l, m)
    e = exp(-(l - m) * t)
    res = (1 - e) / (l - m * e)
    return isfinite(res) ? res : Float64(intp1_exact(t, l, m))
end

"""
    lik_constant(vec, rho, t; root=1, survival=1, p1fun=p1) -> Float64

Negative log-likelihood of a constant-rate birth-death process conditioned on
waiting times and incomplete sampling (Stadler 2009; TreePar::LikConstant).
`vec` is `(birth, death)`, `rho` the sampling fraction, `t` the node ages.
Ages are sorted descending internally; the caller's array is not modified.
"""
function lik_constant(vec::Tuple{<:Real, <:Real}, rho::Real, t::AbstractVector{<:Real};
                      root::Int=1, survival::Int=1, p1fun::Function=p1)
    l, m = Float64(vec[1]), Float64(vec[2])
    rho = Float64(rho)
    sorted = sort(collect(Float64, t); rev=true)
    isempty(sorted) && throw(ArgumentError("lik_constant: empty age vector"))
    lik = (root + 1) * log(p1fun(sorted[1], l, m, rho))
    @inbounds for i in 2:length(sorted)
        lik += log(l) + log(p1fun(sorted[i], l, m, rho))
    end
    if survival == 1
        lik -= (root + 1) * log(1 - p0(sorted[1], l, m, rho))
    end
    return -lik
end

"""
    crown_capture_probability(n, k) -> Float64

Probability that a random sample of `k` taxa from a clade of `n` taxa includes
the crown node, under a Yule process (Sanderson 1996). The `n == k == 1` case
returns 0 by convention, matching upstream.
"""
function crown_capture_probability(n::Integer, k::Integer)
    n < k && throw(ArgumentError("n must be greater than or equal to k (n=$n, k=$k)"))
    (n == 1 && k == 1) && return 0.0
    return 1 - 2 * (n - k) / ((n - 1) * (k + 1))
end

"""
    two_step_optim(func, x0, lower, upper; restarts=8) -> Vector{Float64}

Minimise `func` over a box, first with L-BFGS-B (`Optim.Fminbox(LBFGS())`) from
`x0` and, if that fails or returns a non-finite result, with a deterministic
multi-start: Fminbox from `x0` plus `2 * restarts` grid points spread over the
box, keeping the best finite minimiser.

Mirrors upstream `two_step_optim`, which falls back from
`scipy.optimize.minimize` to `dual_annealing`. The stochastic global search is
reproduced as a deterministic multi-start (plan §1/§9: mechanism not bound to
upstream) because BlackBoxOptim draws from the task-local global RNG, its
`RngSeed` keyword is obsolete, and it offers no RNG injection point — a fallback
through it would be neither reproducible for a fixed `(seed, replicate)` pair
nor thread-safe, both of which are stage-5 acceptance criteria. The fallback is
rare: `Fminbox` handles the smooth `lik_constant` surface from the
Magallón-Sanderson start in essentially all real cases.
"""
function two_step_optim(func, x0::Vector{Float64}, lower::Vector{Float64},
                        upper::Vector{Float64}; restarts::Int=8)
    # Keep the original optimization box. Only starting points are padded:
    # Fminbox's log barrier requires a strictly interior initial position.
    pad = max.(abs.(lower), abs.(upper)) .* 1e-12 .+ 1e-300
    lo = lower .+ pad
    hi = upper .- pad
    primary = copy(x0)
    for i in eachindex(primary)
        primary[i] == lower[i] && (primary[i] = lo[i])
        primary[i] == upper[i] && (primary[i] = hi[i])
    end
    try
        result = Optim.optimize(func, lower, upper, primary, Optim.Fminbox(Optim.LBFGS()))
        candidate = Float64.(Optim.minimizer(result))
        if Optim.converged(result) && all(isfinite, candidate) && isfinite(func(candidate))
            return candidate
        end
    catch
        # Fall through to the deterministic multi-start.
    end

    # Deterministic starting points: the clipped x0 plus a forward and a
    # backward sweep over the box, so the result never depends on global RNG
    # state, thread scheduling, or call order. Points are padded slightly
    # inside the box because Fminbox refuses boundary starts.
    starts = Vector{Vector{Float64}}()
    push!(starts, collect(clamp.(x0, lo, hi)))
    for k in 1:restarts
        frac = k / (restarts + 1)
        push!(starts, lo .+ frac .* (hi .- lo))
        push!(starts, lo .+ (1 - frac) .* (hi .- lo))
    end

    best = nothing
    best_val = Inf
    for s in starts
        try
            result = Optim.optimize(func, lower, upper, s, Optim.Fminbox(Optim.LBFGS()))
            candidate = Float64.(Optim.minimizer(result))
            (Optim.converged(result) && all(isfinite, candidate)) || continue
            value = func(candidate)
            if isfinite(value) && value < best_val
                best_val = value
                best = candidate
            end
        catch
            continue
        end
    end
    best === nothing && throw(ArgumentError(
        "two_step_optim: no start point converged to a finite minimum"))
    return best
end

"""
    optim_bd(ages, sampling; min_bound=1e-9) -> (birth, death)

Maximum-likelihood birth/death rates under a constant-rate birth-death model.
Initial turnover comes from the Magallon-Sanderson crown estimator.
"""
function optim_bd(ages::AbstractVector{<:Real}, sampling::Real; min_bound::Float64=1e-9)
    a = collect(Float64, ages)
    maxage = maximum(a)
    init_r = maxage < 1e-6 ? 1e-3 : max(1e-3, (log((length(a) + 1) / sampling) - log(2)) / maxage)
    lower = [min_bound, 0.0]
    upper = [100.0, 1 - min_bound]
    x0 = [init_r, min_bound]
    objective = x -> lik_constant(get_bd(x[1], x[2]), sampling, a)
    result = two_step_optim(objective, x0, lower, upper)
    return get_bd(result[1], result[2])
end

"""
    optim_yule(ages, sampling; min_bound=1e-9) -> (birth, 0.0)

Maximum-likelihood birth rate under a Yule (pure-birth) model, via bounded
scalar minimisation (`Optim.Brent()`).
"""
function optim_yule(ages::AbstractVector{<:Real}, sampling::Real; min_bound::Float64=1e-9)
    a = collect(Float64, ages)
    objective = x -> lik_constant((x, 0.0), sampling, a)
    result = Optim.optimize(objective, min_bound, 100.0, Optim.Brent())
    Optim.converged(result) || throw(ArgumentError("Yule optimisation failed"))
    return (Float64(Optim.minimizer(result)), 0.0)
end

"""
    get_new_times(rng, ages, birth, death, missing; told=nothing, tyoung=nothing)

Simulate `missing` new speciation times under a constant-rate birth-death
process by inverse-transform sampling (Cusimano et al. 2012; TreeSim::corsim).
An explicit `rng` is required so results do not depend on global RNG state;
omit it to use `Random.default_rng()`. Returns times sorted descending.
"""
function get_new_times(rng::AbstractRNG, ages::AbstractVector{<:Real}, birth::Real,
                       death::Real, missing::Integer; told=nothing, tyoung=nothing)
    a = collect(Float64, ages)
    birth, death = Float64(birth), Float64(death)
    tmax = told === nothing ? maximum(a) : Float64(told)
    if !isempty(a)
        mx = maximum(a)
        if mx > tmax && abs(mx - tmax) > eps(Float64)
            throw(ArgumentError("Zero or negative branch lengths detected in backbone phylogeny"))
        end
    end
    tmin = tyoung === nothing ? 0.0 : Float64(tyoung)

    sorted = sort(a; rev=true)
    times = [tmax; [x for x in sorted if tmax >= x >= tmin]; tmin]
    only_new = Float64[]
    sizehint!(only_new, missing)
    n = length(times)

    while missing > 0
        addrank = 0
        if n > 2
            distr = Vector{Float64}(undef, n - 1)
            @inbounds for i in 1:(n - 1)
                distr[i] = i * (intp1(times[i], birth, death) - intp1(times[i + 1], birth, death))
            end
            dsum = sum(distr)
            if isfinite(dsum) && dsum != 0.0
                cum = cumsum(distr ./ dsum)
                r = rand(rng)
                idx = findfirst(>(r), cum)
                addrank = (idx === nothing ? 0 : idx) - 1
            end
        end

        r = rand(rng)
        delta = intp1(times[addrank + 1], birth, death) - intp1(times[addrank + 2], birth, death)
        temp = delta == 0.0 ? 0.0 : intp1(times[addrank + 2], birth, death) / delta
        xnew = 1 / (death - birth) *
               log((1 - (r + temp) * delta * birth) / (1 - (r + temp) * delta * death))
        push!(only_new, xnew)
        missing -= 1
    end
    sort!(only_new; rev=true)
    return only_new
end

"""
    get_new_times(ages, birth, death, missing; told=nothing, tyoung=nothing)

Convenience overload using `Random.default_rng()`.
"""
get_new_times(ages::AbstractVector{<:Real}, birth::Real, death::Real, missing::Integer;
              told=nothing, tyoung=nothing) =
    get_new_times(Random.default_rng(), ages, birth, death, missing; told=told, tyoung=tyoung)
