# Concurrent evaluation: building and evaluating harmonics, eigenvalues and continued modes from
# several threads at once gives the same bits as doing it serially, in Float64 and at 256 bits.
using SpinWeightedSpheroidalHarmonics, Test

const THETAS = (0.0, 0.3, 1.1, π / 2, 2.9, π, 4.0)

# The outputs of one job, each built afresh so that lazily built parts start empty; an exception is
# recorded by its type
function _outputs(job)
    try
        return job()
    catch err
        return Any[typeof(err)]
    end
end

function harmonic_job(s, l, m, c, method; precision=nothing)
    return () -> begin
        h = spin_weighted_spheroidal_harmonic(s, l, m, c; method, precision)
        Any[h.lambda; [h(θ, 0.7; theta_derivative=d) for θ in THETAS for d in 0:2]]
    end
end
spherical_job(s, l, m, method; precision=nothing) = () -> begin
    Y = spin_weighted_spherical_harmonic(s, l, m; method, precision)
    Any[Y(θ, 0.4; theta_derivative=d, phi_derivative=p) for θ in THETAS for d in 0:2 for p in 0:1]
end
eigenvalue_job(s, l, m, c; kwargs...) = () -> Any[spin_weighted_spheroidal_eigenvalue(s, l, m, c; kwargs...)]
continuation_job(s, l, m, c; precision=nothing) = () -> begin
    pair = continue_angular_mode(s, l, m, c; cache=AngularCache(), precision)
    path = track_angular_mode(s, l, m, [0, c / 2, c]; precision)
    Any[pair.lambda; pair.coefficients; [st.lambda for st in path.states]]
end

# bit for bit: === for Float64; for BigFloat the same value and precision
_same(p, q) = p === q || (p isa Number && q isa Number && typeof(p) == typeof(q) &&
    isequal(p, q) && (!(real(p) isa BigFloat) || precision(real(p)) == precision(real(q))))
same(x, y) = length(x) == length(y) && all(((p, q),) -> _same(p, q), zip(x, y))

function concurrent_matches_serial(jobs)
    serial = [_outputs(job) for job in jobs]
    for _ in 1:2
        tasks = [Threads.@spawn _outputs(job) for job in jobs]
        all(same.(fetch.(tasks), serial)) || return false
    end
    return true
end

@testset "Concurrent evaluation ($(Threads.nthreads()) threads)" begin
    float64_jobs = [
        harmonic_job(-2, 2, 2, 0.7, "auto"), harmonic_job(-2, 3, 1, 1.5, "chebyshev"),
        harmonic_job(-2, 2, 2, 0.7, "leaver"), harmonic_job(0, 4, -1, 0.3 - 0.4im, "auto"),
        harmonic_job(1, 31, 2, 2.0, "jacobi"), harmonic_job(-2, 2, 2, -20.0, "auto"),
        spherical_job(-2, 3, 1, "direct"), spherical_job(2, 33, -1, "jacobi"),
        spherical_job(-1, 2, 0, "chebyshev"),
        eigenvalue_job(-2, 2, 2, 3.0), eigenvalue_job(-2, 2, 2, 1.0 - 4.0im),
        eigenvalue_job(-2, 3, 2, 0.5; method="leaver"),
        continuation_job(-2, 3, 2, 0.4 + 0.15im), continuation_job(0, 2, 2, -5.35 + 2.288im),
    ]
    @test concurrent_matches_serial(float64_jobs)
    big_jobs = [
        harmonic_job(-2, 2, 2, 7//10, "auto"; precision=256), harmonic_job(-2, 2, 2, 7//10, "leaver"; precision=256),
        harmonic_job(0, 3, -1, 3//10 - 2im//5, "auto"; precision=256),
        spherical_job(-2, 3, 1, "direct"; precision=256), spherical_job(2, 31, -1, "jacobi"; precision=256),
        eigenvalue_job(-2, 2, 2, 3; precision=256), eigenvalue_job(-2, 2, 2, 1 - 4im; precision=256),
        continuation_job(-2, 3, 2, 2//5 + 3im//20; precision=256),
    ]
    @test concurrent_matches_serial(big_jobs)
    # the shared default cache, filled from several threads at once
    clear_angular_cache!()
    cs = [0.1im * k + 0.05 for k in 1:8]
    serial = [continue_angular_mode(-2, 2, 2, c; cache=nothing).lambda for c in cs]
    @test fetch.([Threads.@spawn continue_angular_mode(-2, 2, 2, c).lambda for c in cs]) == serial

    cache = AngularCache()
    hits = fetch.([Threads.@spawn continue_angular_mode(-2, 2, 2, 1//3; precision=128, cache)
        for _ in 1:8])
    @test length(cache.values) == 1
    @test all(pair -> pair.coefficients == hits[1].coefficients, hits)
    empty!(hits[1].coefficients)
    @test all(pair -> !isempty(pair.coefficients), hits[2:end])

    # Concurrent misses, eviction, and clears share the same small cache.
    cache = AngularCache(max_entries=2)
    tasks = [Threads.@spawn begin
        iseven(k) && clear_angular_cache!(cache)
        pair = continue_angular_mode(-2, 2, 2, cs[k]; cache)
        value = pair.lambda
        empty!(pair.coefficients)
        value
    end for k in eachindex(cs)]
    @test fetch.(tasks) == serial
    @test length(cache.values) <= 2
    @test length(cache.insertion_order) == length(cache.values)
    @test all(haskey(cache.values, key) for key in cache.insertion_order)
    @test !isempty(continue_angular_mode(-2, 2, 2, cs[end]; cache).coefficients)

    # one harmonic evaluated by several tasks at once, with the one-pass value and two derivatives
    for S in (spin_weighted_spheroidal_harmonic(-2, 6, 1, 2.5), spin_weighted_spheroidal_harmonic(-2, 6, 1, 2.5 - 1im),
            spin_weighted_spheroidal_harmonic(-2, 4, 1, 1//2; precision=256))
        angles = range(0.0, π; length=40)
        serial = [value_and_theta_derivatives(S, θ, 0.3) for θ in angles]
        tasks = [Threads.@spawn collect(value_and_theta_derivatives(S, θ, 0.3)) for θ in angles]
        @test all(same.(fetch.(tasks), collect.(serial)))
    end

    # one basis read by several tasks at once: the modes it holds, and the harmonics built from it
    basis = spin_weighted_spheroidal_basis(-2, 2, 3.0; lmax=24)
    serial = [Any[spin_weighted_spheroidal_eigenvalue(basis, l); spin_weighted_spheroidal_harmonic(basis, l)(0.7, 0.2)]
        for l in 2:24]
    tasks = [Threads.@spawn Any[spin_weighted_spheroidal_eigenvalue(basis, l); spin_weighted_spheroidal_harmonic(basis, l)(0.7, 0.2)]
        for l in 2:24]
    @test all(same.(fetch.(tasks), serial))
    # and extended by several tasks at once: each mode is prepared once, and agrees with the single-l call
    basis = spin_weighted_spheroidal_basis(-2, 2, 3.0; lmax=4)
    ls = 5:60
    values = fetch.([Threads.@spawn spin_weighted_spheroidal_eigenvalue(basis, l) for l in ls])
    @test values == [spin_weighted_spheroidal_eigenvalue(basis, l) for l in ls]
    @test all(isapprox.(values, [spin_weighted_spheroidal_eigenvalue(-2, l, 2, 3.0) for l in ls]; rtol=4e-15))
end
