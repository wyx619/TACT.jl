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
    if l != m && abs(l - m) <= 1e-6 * abs(l)
        # expm1 preserves the small difference when birth ≈ death.
        u = -expm1(-(l - m) * t)
        res = u / ((l - m) + m * u)
        return isfinite(res) ? res : Float64(intp1_exact(t, l, m))
    end
    e = exp(-(l - m) * t)
    res = (1 - e) / (l - m * e)
    return isfinite(res) ? res : Float64(intp1_exact(t, l, m))
end

"""
    lik_constant(vec, rho, t; root=1, survival=1, p1fun=p1) -> Float64

Negative log-likelihood of a constant-rate birth-death process conditioned on
waiting times and incomplete sampling (Stadler 2009; TreePar::LikConstant).
`vec` is `(birth, death)`, `rho` the sampling fraction, `t` the node ages.
Ages are used in descending order; the caller's array is neither modified nor
copy-sorted when it is already sorted, which is the case for every internal
caller (they come from `get_ages`).
"""
function lik_constant(vec::Tuple{<:Real, <:Real}, rho::Real, t::AbstractVector{<:Real};
                      root::Int=1, survival::Int=1, p1fun::Function=p1,
                      scratch::Union{Nothing, Vector{Float64}}=nothing)
    l, m = Float64(vec[1]), Float64(vec[2])
    rho = Float64(rho)
    isempty(t) && throw(ArgumentError("lik_constant: empty age vector"))
    sorted = issorted(t; rev=true) ? t : sort(collect(Float64, t); rev=true)
    logl = log(l)
    if p1fun === p1
        buf = scratch === nothing ? Vector{Float64}(undef, length(sorted)) : scratch
        return _lik_constant_p1(l, m, rho, sorted, root, survival, buf)
    end
    lik = (root + 1) * log(p1fun(sorted[1], l, m, rho))
    @inbounds for i in 2:length(sorted)
        lik += logl + log(p1fun(sorted[i], l, m, rho))
    end
    if survival == 1
        lik -= (root + 1) * log(1 - p0(sorted[1], l, m, rho))
    end
    return -lik
end

# Same likelihood as the generic loop above, with the terms shared by every age
# hoisted out: `p1` recomputes `l - m`, `(l - m)^2`, `rho*l` and
# `l*(1-rho) - m` on each call.
#
# A `@turbo` version of this loop was measured and rejected: it reassociates
# floating point (relative differences ~1e-14, so results stop being
# bit-reproducible) and, with the extra validation pass it needs, runs *slower*
# than this scalar loop (45 ms vs 36 ms per `run_precalcs` on Carangaria).
function _lik_constant_p1(l::Float64, m::Float64, rho::Float64,
                          ages::AbstractVector{<:Real}, root::Int, survival::Int,
                          scratch::Vector{Float64})
    r = l - m
    r2 = r * r
    rhol = rho * l
    b = l * (1 - rho) - m
    c = rho * r2
    n = length(ages)
    @inline function p1fast(t)
        e = exp(-r * t)
        d = rhol + b * e
        res = c * e / (d * d)
        isfinite(res) || (res = Float64(p1_exact(t, l, m, rho)))
        return res != 0.0 ? res : floatmin(Float64)
    end
    if n < 8
        lik = (root + 1) * log(p1fast(ages[1]))
        logl = log(l)
        @inbounds for i in 2:n
            lik += logl + log(p1fast(ages[i]))
        end
        survival == 1 && (lik -= (root + 1) * log(1 - p0(ages[1], l, m, rho)))
        return -lik
    end
    # Vectorised: compute every p1 first, then reduce. `log` dominates the
    # reduction, so the two passes are kept separate.
    resize!(scratch, n)
    @inbounds @simd for i in 1:n
        e = exp(-r * ages[i])
        d = rhol + b * e
        scratch[i] = c * e / (d * d)
    end
    usable = true
    @inbounds for i in 1:n
        v = scratch[i]
        (isfinite(v) && v != 0.0) || (usable = false; break)
    end
    if !usable
        @inbounds for i in 1:n
            v = scratch[i]
            (isfinite(v) && v != 0.0) || (scratch[i] = p1(ages[i], l, m, rho))
        end
    end
    logl = log(l)
    acc = 0.0
    @inbounds @simd for i in 2:n
        acc += log(scratch[i])
    end
    lik = (root + 1) * log(scratch[1]) + (n - 1) * logl + acc
    survival == 1 && (lik -= (root + 1) * log(1 - p0(ages[1], l, m, rho)))
    return -lik
end
# Analytic gradient of `lik_constant(get_bd(r, a), rho, ages)` (root = 1,
# survival = 1) with respect to turnover `r` and relative extinction `a`.
# Optim's default finite differences cost four likelihood evaluations per
# gradient and are inaccurate next to the `a -> 1` bound, where the Fminbox
# line search then backtracks up to ~10^6 times for a 25-age clade.
#
# With D_i = rho*l + K*e_i, e_i = exp(-(l-m) t_i), K = l(1-rho) - m:
#   dnll/dl = -(n-1)/l - 2n/r + t_1 + sum(t) + 2 sum(dD_i/dl / D_i)
#   dnll/dm =  2n/r - t_1 - sum(t) + 2 sum(dD_i/dm / D_i)
# and their sum reduces to -(n-1)/l + 2 rho sum((1 - e_i)/D_i).
function _lik_constant_grad(r0::Float64, a::Float64, rho::Float64,
                            ages::AbstractVector{<:Real})
    l = r0 / (1 - a)
    m = a * l
    r = l - m
    K = l * (1 - rho) - m
    n = length(ages)
    sl = 0.0
    ssum = 0.0
    tsum = 0.0
    tmax = -Inf
    @inbounds @simd for i in 1:n
        t = Float64(ages[i])
        e = exp(-r * t)
        D = rho * l + K * e
        sl += (rho + (1 - rho) * e - K * t * e) / D
        ssum += -expm1(-r * t) / D
        tsum += t
        tmax = max(tmax, t)
    end
    gl = -(n - 1) / l - 2n / r + tmax + tsum + 2sl
    gsum = -(n - 1) / l + 2rho * ssum
    gm = gsum - gl
    return ((gl + a * gm) / (1 - a), gsum * l / (1 - a))
end

# Gradient callback for `two_step_optim`: analytic when finite, otherwise
# central differences with FiniteDiff's default step.
function _bd_gradient!(G, objective, x, rho::Float64, ages::AbstractVector{<:Real})
    gr, ga = _lik_constant_grad(Float64(x[1]), Float64(x[2]), rho, ages)
    if isfinite(gr) && isfinite(ga)
        G[1] = gr
        G[2] = ga
        return G
    end
    xp = collect(Float64, x)
    for i in 1:2
        h = cbrt(eps(Float64)) * max(1.0, abs(xp[i]))
        xi = xp[i]
        xp[i] = xi + h
        fp = objective(xp)
        xp[i] = xi - h
        fm = objective(xp)
        xp[i] = xi
        G[i] = (fp - fm) / 2h
    end
    return G
end

# Fminbox(LBFGS) with an optional analytic gradient `grad!(G, x)`.
function _fminbox(func, grad!, lower, upper, x0)
    grad! === nothing &&
        return Optim.optimize(func, lower, upper, x0, Optim.Fminbox(Optim.LBFGS()))
    fg! = (G, x) -> (grad!(G, x); func(x))
    od = Optim.OnceDifferentiable(func, grad!, fg!, x0)
    return Optim.optimize(od, lower, upper, x0, Optim.Fminbox(Optim.LBFGS()))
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
multi-start: Fminbox from `x0` plus a deterministic grid of interior points,
keeping the best finite minimiser. For two parameters, `restarts` is the
number of grid points per axis. `gradient`, if given, is an in-place
`gradient(G, x)`; otherwise Optim uses finite differences.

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
                        upper::Vector{Float64}; restarts::Int=8, gradient=nothing)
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
        result = _fminbox(func, gradient, lower, upper, primary)
        candidate = Float64.(Optim.minimizer(result))
        if Optim.converged(result) && all(isfinite, candidate) && isfinite(func(candidate))
            return candidate
        end
    catch
        # Fall through to the deterministic multi-start.
    end

    # Deterministic starting points. A Cartesian grid is important in two
    # dimensions: forward/reverse sweeps of the diagonal are the same points
    # and cannot cover off-diagonal basins. Higher-dimensional callers use
    # axis-wise starts to avoid exponential growth.
    starts = Vector{Vector{Float64}}()
    push!(starts, collect(clamp.(x0, lo, hi)))
    if length(x0) == 2
        for i in 1:restarts, j in 1:restarts
            frac = [i / (restarts + 1), j / (restarts + 1)]
            push!(starts, lo .+ frac .* (hi .- lo))
        end
    else
        for axis in eachindex(x0), k in 1:restarts
            point = (lo .+ hi) ./ 2
            point[axis] = lo[axis] + k / (restarts + 1) * (hi[axis] - lo[axis])
            push!(starts, point)
        end
    end

    best = nothing
    best_val = Inf
    for s in starts
        try
            result = _fminbox(func, gradient, lower, upper, s)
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

# Negative log-likelihood in (birth, turnover) form. The factored denominator
# avoids subtracting nearly equal birth/death terms at the critical boundary.
function _stable_bd_nll(birth::Float64, turnover::Float64, rho::Float64,
                        ages::Vector{Float64}, scratch::Union{Nothing, Vector{Float64}}=nothing)
    ts = issorted(ages; rev=true) ? ages : sort(ages; rev=true)
    n = length(ts)
    constant = log(birth) + log(rho) + 2log(turnover)
    @inline function logden(t)
        log(turnover * exp(-turnover * t) +
            rho * birth * (-expm1(-turnover * t)))
    end
    if n < 8
        value = -2 * (log(turnover) - turnover * ts[1] - logden(ts[1]))
        @inbounds for i in 2:n
            t = ts[i]
            value -= constant - turnover * t - 2logden(t)
        end
        return value
    end
    # Vectorised: the `exp`/`expm1` work is separable per age, then the
    # logarithms are reduced in a second pass.
    buf = scratch === nothing ? Vector{Float64}(undef, n) : scratch
    resize!(buf, n)
    @inbounds @simd for i in 1:n
        t = ts[i]
        e1 = exp(-turnover * t)
        buf[i] = turnover * e1 + rho * birth * (-expm1(-turnover * t))
    end
    acc = 0.0
    @inbounds @simd for i in 2:n
        acc += log(buf[i])
    end
    return -2 * (log(turnover) - turnover * ts[1] - log(buf[1])) -
           (n - 1) * constant + turnover * sum(@view ts[2:n]) + 2acc
end

"""
    optim_bd(ages, sampling; min_bound=1e-9) -> (birth, death)

Maximum-likelihood birth/death rates under a constant-rate birth-death model.
Initial turnover comes from the Magallon-Sanderson crown estimator.

The primary solve is `Fminbox(LBFGS())` over (turnover, relative extinction)
with an analytic gradient. An interior solution (`death / birth <= 0.99`) is
returned as is. For a near-critical solution, or when the primary solve does
not settle within 2,000 likelihood evaluations, the estimate
is the best of the primary solution, a profile-likelihood search (nested Brent
over relative extinction and turnover) and a one-dimensional search along the
`birth ≈ death` boundary, all scored with a factored likelihood that stays
accurate near the boundary. The barrier method spends tens of thousands of
evaluations creeping towards that boundary; the one-dimensional searches reach
it directly.
"""
function optim_bd(ages::AbstractVector{<:Real}, sampling::Real; min_bound::Float64=1e-9)
    a = collect(Float64, ages)
    rho = Float64(sampling)
    maxage = maximum(a)
    init_r = maxage < 1e-6 ? 1e-3 : max(1e-3, (log((length(a) + 1) / rho) - log(2)) / maxage)
    lower = [min_bound, 0.0]
    upper = [100.0, 1 - min_bound]
    scratch = Vector{Float64}(undef, length(a))
    objective = x -> lik_constant(get_bd(x[1], x[2]), rho, a; scratch=scratch)
    gradient = (G, x) -> _bd_gradient!(G, objective, x, rho, a)
    primary = _primary_bd(objective, gradient, [init_r, min_bound], lower, upper)
    primary !== nothing && primary[2] <= 0.99 && return get_bd(primary[1], primary[2])
    best = _critical_bd(a, rho, primary, min_bound)
    best === nothing || return best
    return _optim_bd_full(a, sampling; min_bound=min_bound)
end

const _PRIMARY_EVAL_BUDGET = 2000
struct _EvalBudget <: Exception end

# The primary stage of `two_step_optim`, stopped after a fixed number of
# likelihood evaluations. Returns `nothing` when it fails or runs out.
function _primary_bd(objective, gradient, x0, lower, upper)
    calls = Ref(0)
    counted = x -> begin
        (calls[] += 1) > _PRIMARY_EVAL_BUDGET && throw(_EvalBudget())
        objective(x)
    end
    try
        result = _fminbox(counted, gradient, lower, upper, x0)
        candidate = Float64.(Optim.minimizer(result))
        if Optim.converged(result) && all(isfinite, candidate) && isfinite(objective(candidate))
            return candidate
        end
    catch err
        err isa InterruptException && rethrow()
    end
    return nothing
end

_finite_or_huge(v) = isfinite(v) ? v : 1e300

# Best near-critical estimate among the primary solution, a profile-likelihood
# search and the critical-boundary search, or `nothing` if none is finite.
function _critical_bd(a::Vector{Float64}, rho::Float64, primary, min_bound::Float64)
    buf = Vector{Float64}(undef, length(a))
    best_val = Inf
    best = nothing
    if primary !== nothing
        b, d = get_bd(primary[1], primary[2])
        v = _stable_bd_nll(b, primary[1], rho, a, buf)
        if isfinite(v)
            best_val, best = v, (b, d)
        end
    end
    for search in (_profile_bd, _boundary_bd)
        candidate = try
            search(a, rho, min_bound, buf)
        catch err
            err isa InterruptException && rethrow()
            nothing
        end
        candidate === nothing && continue
        v, b, d = candidate
        if isfinite(v) && v < best_val
            best_val, best = v, (b, d)
        end
    end
    return best
end

# Profile likelihood: for each relative extinction a = 1 - exp(-w), the best
# turnover by Brent on log(r); then Brent over w. Covers the whole box.
function _profile_bd(a::Vector{Float64}, rho::Float64, min_bound::Float64, buf)
    amax = 1 - min_bound
    function inner(w)
        ext = min(-expm1(-w), amax)
        loss(x) = (r = exp(x); _finite_or_huge(_stable_bd_nll(r / (1 - ext), r, rho, a, buf)))
        res = Optim.optimize(loss, log(min_bound), log(100.0), Optim.Brent())
        return Optim.minimum(res), exp(Optim.minimizer(res)), ext
    end
    outer = Optim.optimize(w -> inner(w)[1], 0.0, -log(min_bound), Optim.Brent())
    v, r, ext = inner(Optim.minimizer(outer))
    b = r / (1 - ext)
    return v, b, b - r
end

# Along the permitted near-critical boundary, choose the smallest feasible
# turnover for each birth rate, then optimize birth.
function _boundary_bd(a::Vector{Float64}, rho::Float64, min_bound::Float64, buf)
    boundary_r(b) = max(min_bound, b * min_bound * (1 + 1e-7))
    loss(x) = (b = exp(x); _finite_or_huge(_stable_bd_nll(b, boundary_r(b), rho, a, buf)))
    res = Optim.optimize(loss, log(min_bound), log(100.0 / min_bound), Optim.Brent())
    Optim.converged(res) || return nothing
    b = exp(Optim.minimizer(res))
    return Optim.minimum(res), b, b - boundary_r(b)
end

# Full multi-stage estimator, used when the fast path finds no finite
# estimate: multi-start fallback, rescaling of extreme ages, a log-turnover
# refinement and the boundary search.
function _optim_bd_full(ages::AbstractVector{<:Real}, sampling::Real; min_bound::Float64=1e-9)
    a = collect(Float64, ages)
    maxage = maximum(a)
    init_r = maxage < 1e-6 ? 1e-3 : max(1e-3, (log((length(a) + 1) / sampling) - log(2)) / maxage)
    lower = [min_bound, 0.0]
    upper = [100.0, 1 - min_bound]
    x0 = [init_r, min_bound]
    # One scratch buffer per clade, reused by every objective evaluation.
    scratch = Vector{Float64}(undef, length(a))
    objective = x -> lik_constant(get_bd(x[1], x[2]), sampling, a; scratch=scratch)
    rho = Float64(sampling)
    gradient = (G, x) -> _bd_gradient!(G, objective, x, rho, a)
    result = try
        two_step_optim(objective, x0, lower, upper; gradient=gradient)
    catch err
        err isa ArgumentError || rethrow()
        # Extremely large or small ages overflow the likelihood. The model is
        # scale covariant, so solve in units of the oldest age and convert the
        # rates back: nll(s·t, s·b, s·d) = nll(t, b, d) - (n-1)log(s).
        scale = isfinite(maxage) && maxage > 0 && maxage != 1 ? maxage : 1.0
        scaled = a ./ scale
        scaled_init = max(1e-3,
                          (log((length(scaled) + 1) / sampling) - log(2)) /
                          maximum(scaled))
        scaled_objective = x -> lik_constant(get_bd(x[1], x[2]), sampling, scaled;
                                             scratch=scratch)
        scaled_gradient = (G, x) -> _bd_gradient!(G, scaled_objective, x, rho, scaled)
        try
            solution = two_step_optim(scaled_objective, [scaled_init, min_bound],
                                      lower, upper; gradient=scaled_gradient)
            b, d = get_bd(solution[1], solution[2])
            [b / scale, d / scale]
        catch err2
            err2 isa ArgumentError || rethrow()
            # Guaranteed-feasible fallback: pure birth under the stable
            # likelihood. Keeps a usable rate pair for pathological ages.
            yule_loss(x) = begin
                b0 = exp(x)
                v = _stable_bd_nll(b0, b0, Float64(sampling), scaled)
                isfinite(v) ? v : 1e300
            end
            bound = Optim.optimize(yule_loss, log(min_bound), log(1e12),
                                   Optim.Brent())
            [exp(Optim.minimizer(bound)) / scale, 0.0]
        end
    end
    if result[2] > 0.99
        stable_scratch = Vector{Float64}(undef, length(a))
        try
            log_objective = x -> objective((exp(x[1]), x[2]))
            log_gradient = (G, x) -> begin
                _bd_gradient!(G, objective, (exp(x[1]), x[2]), rho, a)
                G[1] *= exp(x[1])
                G
            end
            log_lower = [log(lower[1]), lower[2]]
            log_upper = [log(upper[1]), upper[2]]
            log_start = [clamp(log(init_r), log_lower[1] + 1e-10,
                               log_upper[1] - 1e-10), min_bound]
            refined = _fminbox(log_objective, log_gradient, log_lower, log_upper, log_start)
            x = Optim.minimizer(refined)
            candidate = [exp(x[1]), x[2]]
            if Optim.converged(refined) && all(isfinite, candidate) &&
               isfinite(objective(candidate)) && objective(candidate) < objective(result)
                result = candidate
            end
        catch
            # Preserve the valid first-stage result if refinement fails.
        end
        try
            # Along the permitted near-critical boundary, choose the smallest
            # feasible turnover for each birth rate, then optimize birth.
            boundary_r(b) = max(min_bound, b * min_bound * (1 + 1e-7))
            boundary_loss(x) = begin
                b = exp(x)
                _stable_bd_nll(b, boundary_r(b), Float64(sampling), a, stable_scratch)
            end
            bound = Optim.optimize(boundary_loss, log(min_bound),
                                   log(100.0 / min_bound), Optim.Brent())
            b = exp(Optim.minimizer(bound))
            r = boundary_r(b)
            current_birth, _ = get_bd(result[1], result[2])
            current_loss = _stable_bd_nll(current_birth, result[1], Float64(sampling),
                                          a, stable_scratch)
            if Optim.converged(bound) && isfinite(Optim.minimum(bound)) &&
               Optim.minimum(bound) < current_loss
                return (b, b - r)
            end
        catch
            # Keep the best interior estimate if the boundary search fails.
        end
    end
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
    return _get_new_times!(_TimesBuffers(), rng, ages, birth, death, missing, told, tyoung)
end

# Work arrays for `get_new_times`, reusable across calls by one task.
struct _TimesBuffers
    times::Vector{Float64}
    iv::Vector{Float64}
    cum::Vector{Float64}
end
_TimesBuffers() = _TimesBuffers(Float64[], Float64[], Float64[])

function _get_new_times!(buf::_TimesBuffers, rng::AbstractRNG, ages::AbstractVector{<:Real},
                         birth::Real, death::Real, missing::Integer, told, tyoung)
    # `a` is only read, so a Float64 vector need not be copied.
    a = ages isa Vector{Float64} ? ages : collect(Float64, ages)
    birth, death = Float64(birth), Float64(death)
    tmax = told === nothing ? maximum(a) : Float64(told)
    if !isempty(a)
        mx = maximum(a)
        if mx > tmax && abs(mx - tmax) > eps(Float64)
            throw(ArgumentError("Zero or negative branch lengths detected in backbone phylogeny"))
        end
    end
    tmin = tyoung === nothing ? 0.0 : Float64(tyoung)

    # `get_ages` already returns descending ages. Avoid a second copy and sort
    # on that hot path while retaining the public API for unsorted inputs.
    sorted = issorted(a; rev=true) ? a : sort(a; rev=true)
    times = buf.times
    empty!(times)
    push!(times, tmax)
    @inbounds for x in sorted
        tmax >= x >= tmin && push!(times, x)
    end
    push!(times, tmin)
    n = length(times)
    only_new = Float64[]
    sizehint!(only_new, missing)

    # `times` never changes inside the loop, so both the integration values and
    # the cumulative rank weights are computed once.
    iv = resize!(buf.iv, n)
    @inbounds @simd for i in 1:n
        iv[i] = intp1(times[i], birth, death)
    end
    cum = buf.cum
    use_cum = false
    if n > 2
        distr = resize!(cum, n - 1)
        @inbounds @simd for i in 1:(n - 1)
            distr[i] = i * (iv[i] - iv[i + 1])
        end
        dsum = sum(distr)
        if isfinite(dsum) && dsum != 0.0
            @inbounds distr ./= dsum
            # In-place cumulative sum, the same left-to-right order as `cumsum`.
            @inbounds for i in 2:(n - 1)
                distr[i] += distr[i - 1]
            end
            use_cum = true
        end
    end

    while missing > 0
        addrank = 0
        if use_cum
            r = rand(rng)
            idx = findfirst(>(r), cum)
            addrank = (idx === nothing ? 0 : idx) - 1
        end

        r = rand(rng)
        @inbounds delta = iv[addrank + 1] - iv[addrank + 2]
        @inbounds temp = delta == 0.0 ? 0.0 : iv[addrank + 2] / delta
        if birth != death && abs(birth - death) <= 1e-6 * abs(birth)
            z = (r + temp) * delta
            xnew = -log1p(-z * (birth - death) / (1 - z * death)) / (birth - death)
        else
            xnew = 1 / (death - birth) *
                   log((1 - (r + temp) * delta * birth) / (1 - (r + temp) * delta * death))
        end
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
