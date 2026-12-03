# The full test suite, run before a release (see runtests.jl): every method and backend, real and
# complex spheroidicity, the conventions, arbitrary precision (precision.jl) and threads (threads.jl).
using SpinWeightedSpheroidalHarmonics
using LinearAlgebra
using Test

const SWSH = SpinWeightedSpheroidalHarmonics

function _theta_integral_abs2(harmonic; n=2001)
    theta = range(0.0, π; length=n)
    values = [abs2(harmonic(t, 0.0)) * sin(t) for t in theta]
    return step(theta) * (sum(values) - (first(values) + last(values)) / 2)
end

@testset "SpinWeightedSpheroidalHarmonics.jl" begin
    @testset "Spherical harmonics" begin
        for (s, l, m) in ((-2, 2, -2), (-1, 5, -2), (0, 0, 0), (2, 10, 7))
            direct = spin_weighted_spherical_harmonic(s, l, m; method="direct")
            jacobi = spin_weighted_spherical_harmonic(s, l, m; method="jacobi")
            for (theta, phi) in ((0.37, 0.91), (2.40, -0.20)), order in 0:2
                rtol = (2e-8, 1e-8, 1e-8)[order + 1]
                atol = (1e-10, 1e-10, 1e-9)[order + 1]
                @test jacobi(theta, phi; theta_derivative=order) ≈
                    direct(theta, phi; theta_derivative=order) rtol=rtol atol=atol
            end
        end
        @test spin_weighted_spherical_harmonic(-2, 10, 2).method == :jacobi
        @test spin_weighted_spherical_harmonic(-2, 40, 2).method == :jacobi
        @test spin_weighted_spherical_harmonic(-2, 40, 2; method="JaCoBi").method == :jacobi
        @test isfinite(spin_weighted_spherical_harmonic(-2, 200, 2)(1.1, 0.4))
        chebyshev = spin_weighted_spherical_harmonic(-2, 10, 2; method=:CHEBYSHEV)
        @test chebyshev(1.1, 0.4) ≈
            spin_weighted_spherical_harmonic(-2, 10, 2)(1.1, 0.4) atol=1e-10
    end

    @testset "Symmetry and normalization" begin
        negative = spin_weighted_spherical_harmonic(-2, 10, -3; method="jacobi")
        reflected = spin_weighted_spherical_harmonic(2, 10, 3; method="direct")
        for (theta, phi) in ((0.42, 0.30), (2.60, 2.20)), order in 0:1
            atol = (1e-12, 1e-10)[order + 1]
            @test negative(theta, phi; theta_derivative=order) ≈
                -conj(reflected(theta, phi; theta_derivative=order)) rtol=1e-9 atol=atol
        end
        direct = spin_weighted_spherical_harmonic(-2, 8, 2; method="direct")
        jacobi = spin_weighted_spherical_harmonic(-2, 8, 2; method="jacobi")
        @test jacobi(2π - 0.7, 0.4) ≈ direct(0.7, 0.4 + π) rtol=1e-9 atol=1e-12
        @test jacobi(-0.7, 0.4) ≈ direct(0.7, 0.4 + π) rtol=1e-9 atol=1e-12
        @test jacobi(2π - 0.7, 0.4; theta_derivative=1) ≈
            -direct(0.7, 0.4 + π; theta_derivative=1) rtol=1e-9 atol=1e-10
        for (s, l, m) in ((-2, 6, 2), (0, 20, 0))
            direct = _theta_integral_abs2(spin_weighted_spherical_harmonic(s, l, m; method="direct"))
            jacobi = _theta_integral_abs2(spin_weighted_spherical_harmonic(s, l, m; method="jacobi"))
            @test jacobi ≈ direct rtol=1e-9 atol=1e-12
            @test direct ≈ 1 / (2π) rtol=5e-5 atol=5e-7
        end
    end

    @testset "Real spheroidicity" begin
        for (s, l, m, c) in ((-2, 2, 2, 0.68), (-2, 10, 2, 5.0), (-1, 8, -3, -4.0))
            fast = spin_weighted_spheroidal_harmonic(s, l, m, c)
            dense = spin_weighted_spheroidal_harmonic(
                s, l, m, c; N=fast.params.N, backend=:dense)
            @test fast.lambda ≈ dense.lambda rtol=5e-14 atol=1e-12
            @test spin_weighted_spheroidal_eigenvalue(s, l, m, c) ≈
                dense.lambda rtol=5e-14 atol=1e-12
            @test fast.coeffs ≈ dense.coeffs rtol=2e-12 atol=2e-13
            for order in 0:1
                rtol = (2e-12, 3e-11)[order + 1]
                atol = (2e-13, 3e-12)[order + 1]
                @test fast(1.5, 0.8; theta_derivative=order) ≈
                    dense(1.5, 0.8; theta_derivative=order) rtol=rtol atol=atol
            end
        end
        for (s, l, m, c, reference) in (
                (1, 2, -2, -0.99999, -0.03510321969441066),
                (0, 2, 0, -9.9999, 54.50971251592067),
                (2, 2, 0, -45.0, 87.01704710570348))
            @test spin_weighted_spheroidal_eigenvalue(s, l, m, c) ≈
                reference rtol=3e-14 atol=5e-13
        end
        @test spin_weighted_spheroidal_eigenvalue(-2, 2, 0, -1e-7) ≈
            4.0000000000000047619047619047605 rtol=0 atol=1e-18
        @test spin_weighted_spheroidal_eigenvalue(1, 50, 0, -9.9999e-8) ≈
            2548.0 rtol=0 atol=1e-18
        @test spin_weighted_spheroidal_harmonic(-2, 6, 2, 0.0)(1.1, 0.7) ≈
            spin_weighted_spherical_harmonic(-2, 6, 2)(1.1, 0.7) rtol=1e-12 atol=1e-12
        @test_throws ArgumentError spin_weighted_spheroidal_harmonic(
            -2, 2, 2, 0.3; backend=:unknown)
    end

    @testset "Complex mode labels" begin
        c = 1.0 - 4.0im
        references = (-2.9585388471640925 + 24.185383504828405im,
                      -6.076746762274604 + 12.895628246290562im)
        for (l, reference) in zip(2:3, references)
            fast = spin_weighted_spheroidal_harmonic(-2, l, 2, c; N=33)
            dense = spin_weighted_spheroidal_harmonic(
                -2, l, 2, c; N=33, backend=:dense)
            @test fast.lambda ≈ reference rtol=3e-13 atol=2e-12
            @test dense.lambda ≈ fast.lambda rtol=3e-13 atol=2e-12
            @test dense(1.1, 0.3) ≈ fast(1.1, 0.3) rtol=3e-12 atol=2e-12
            @test SWSH.spectral_coefficients(c, -2, l, 2, 33; backend=:dense) ≈
                dense.coeffs rtol=3e-12 atol=2e-12
        end

        # Mathematica 14: SpheroidalEigenvalue[2, 2, I*c] - 4*c, at 40 digits.
        references = (37.768684073935812 - 40.343861362231600im,
                      50.371527920881364 - 27.546991700762978im,
                      53.065908639218583 - 12.568097753375649im)
        path = (-5.35 + 2.288im) .* exp.(im .* (-0.2, 0.0, 0.2))
        result = track_angular_mode(0, 2, 2, path)
        for (c, reference) in zip(path, references)
            state = result.states[argmin([abs(p.c - c) for p in result.states])]
            @test state.lambda ≈ reference rtol=5e-14 atol=2e-12
            @test spin_weighted_spheroidal_eigenvalue(0, 2, 2, c) ≈
                reference rtol=5e-14 atol=2e-12
        end
    end

    @testset "Angular equation" begin
        for (s, l, m, c) in ((-2, 2, 2, 1.0-4.0im), (-2, 3, 2, 1.0-4.0im),
                (0, 2, 2, -5.35+2.288im), (2, 3, -2, 0.25-0.15im))
            harmonic = spin_weighted_spheroidal_harmonic(s, l, m, c)
            A = harmonic.lambda - c^2 + 2m*c
            for theta in (0.3, 2.6)
                value = harmonic(theta, 0.0)
                first = harmonic(theta, 0.0; theta_derivative=1)
                second = harmonic(theta, 0.0; theta_derivative=2)
                potential = c^2*cos(theta)^2 - 2c*s*cos(theta) + s + A -
                    (m + s*cos(theta))^2 / sin(theta)^2
                terms = (second, cot(theta)*first, potential*value)
                @test abs(sum(terms)) / max(1, sum(abs, terms)) <= 1e-10
            end
        end
    end

    @testset "Continuation and cache" begin
        cache = AngularCache()
        positive = continue_angular_mode(-2, 3, 2, 0.4+0.15im; cache)
        negative = continue_angular_mode(-2, 3, 2, -0.4+0.15im; cache)
        dense = continue_angular_mode(-2, 3, 2, 0.4+0.15im; cache, backend=:dense)
        @test positive.lambda != negative.lambda
        @test length(cache.values) == 3
        for (backend, pair) in ((:auto, positive), (:dense, dense))
            hit = continue_angular_mode(-2, 3, 2, 0.4+0.15im; cache, backend)
            @test hit.lambda == pair.lambda
            @test hit.coefficients == pair.coefficients
            @test hit.coefficients !== pair.coefficients
        end
        empty!(positive.coefficients)
        hit = continue_angular_mode(-2, 3, 2, 0.4+0.15im; cache)
        expected = copy(hit.coefficients)
        fill!(hit.coefficients, 0)
        @test continue_angular_mode(-2, 3, 2, 0.4+0.15im; cache).coefficients == expected

        cache = AngularCache()
        p = continue_angular_mode(-2, 2, 2, 1//3; cache, precision=192)
        q = continue_angular_mode(-2, 2, 2, 1//3; cache, precision=192)
        @test p.coefficients == q.coefficients
        @test length(cache.values) == 1
        continue_angular_mode(-2, 2, 2, 1//3; cache, precision=128)
        continue_angular_mode(-2, 2, 2, 1//3; cache, precision=192, max_step=1//4)
        @test length(cache.values) == 3

        result = track_angular_mode(-2, 2, 2, [0.0, 0.15, 0.15+0.1im, 0.1im, 0.0])
        @test result.status == :closed
        @test result.lambda_closure_error <= 1e-12
        @test all(state.residual <= 5e-12 for state in result.states)
        @test all(abs(imag(dot(a.coefficients, b.coefficients))) <= 5e-13
            for (a, b) in zip(result.states, Iterators.drop(result.states, 1)))

        pair = continue_angular_mode(-2, 3, 2, 0.25-0.15im)
        harmonic = spin_weighted_spheroidal_harmonic(pair)
        observables = angular_observables(pair, 1.1, 0.3)
        @test harmonic(1.1, 0.3) ≈ observables.value
        @test harmonic(1.1, 0.3; theta_derivative=1) ≈ observables.first_derivative
        @test harmonic(1.1, 0.3; theta_derivative=2) ≈ observables.second_derivative
    end

    @testset "BigFloat waypoints and banded continuation" begin
        setprecision(BigFloat, 192) do
            c = BigFloat(1) / 3
            path = [zero(c), c, nextfloat(c), nextfloat(c)]
            result = track_angular_mode(-2, 2, 2, path)
            @test getfield.(result.states, :c) == path
            @test result.states[end].lambda ≈ continue_angular_mode(-2, 2, 2, last(path)).lambda

            result = track_angular_mode(-2, 2, 2, [0, -20]; backend=:banded, precision=192)
            expected = spin_weighted_spheroidal_eigenvalue(-2, 2, 2, -20; precision=192)
            @test result.states[end].lambda ≈ expected rtol=big"1e-50"
        end
    end

    @testset "Monodromy on a loop below Float64 resolution" begin
        setprecision(BigFloat, 192) do
            # The discriminant of the two-mode truncation factors into
            # (M11 - M22 ± 2im*M12). Locate one of its simple roots.
            matrices = angular_spectral_matrix_coefficients(BigFloat, -2, 2, 2)
            d(M) = M[1, 1] - M[2, 2] + 2im * M[1, 2]
            constant, linear, quadratic = map(d, matrices)
            discriminant = sqrt(linear^2 - 4quadratic * constant)
            roots = ((-linear + discriminant) / (2quadratic), (-linear - discriminant) / (2quadratic))
            z = roots[argmin(abs.(roots .- (2.25im)))]
            r = BigFloat(2)^-58
            loop = [z + r, z + im*r, z - r, z - im*r, z + r]
            @test length(unique(ComplexF64.(loop))) < length(unique(loop))

            options = (; truncation_order=1, max_step=0.25, min_step=big"1e-45")
            once = track_angular_mode(-2, 2, 2, [loop; zero(z)]; options...)
            @test once.status == :monodromy_failed
            @test once.states[end].lambda ≈ 10

            twice = track_angular_mode(-2, 2, 2, [loop; loop[2:end]; zero(z)]; options...)
            @test twice.status == :closed
            @test twice.states[end].lambda ≈ 4
            h0 = spin_weighted_spheroidal_harmonic(first(twice.states); normalization=:analytic)
            h1 = spin_weighted_spheroidal_harmonic(last(twice.states); normalization=:analytic)
            @test h1(1.1, 0) ≈ -h0(1.1, 0)
        end
    end

    @testset "Lateral paths and mirror symmetry" begin
        lateral = continue_angular_lateral_pair(-2, 3, 1, 0.7, 0.4, 1e-4)
        right, left = last(lateral.right.states), last(lateral.left.states)
        @test (right.sheet_id, left.sheet_id) == (:right_lateral, :left_lateral)
        @test right.c == -conj(left.c)
        pair = continue_angular_mode(-2, 3, 1, 0.35-0.2im)
        parameters = mirror_angular_parameters(pair.s, pair.l, pair.m, pair.c)
        mirrored = continue_angular_mode(parameters.s, parameters.l, parameters.m, parameters.c)
        @test angular_mirror_residual(pair, mirrored) <= 2e-12
    end

    @testset "Precision and truncation" begin
        @test angular_precision_certificate(-2, 2, 2, 0.2-0.1im;
            truncation_orders=(24, 32), precision_bits=(128, 160)).accepted
    end

    @testset "Unresolvable eigenvectors" begin
        # For large negative m*c the mode has a partner whose splitting falls below
        # Float64 resolution: the eigenvector is then an arbitrary mix of the two
        for c in (-20.0, -30.0)
            @test_throws ErrorException spin_weighted_spheroidal_harmonic(-2, 2, 2, c)
            @test_throws ErrorException spin_weighted_spheroidal_harmonic(
                -2, 2, 2, c; N=40, backend=:dense)
            @test_throws ErrorException track_angular_mode(-2, 2, 2, [c]; backend=:banded)
            @test_throws AngularContinuationError track_angular_mode(-2, 2, 2, [c])
            # The eigenvalue does not need the eigenvector and stays accurate
            @test spin_weighted_spheroidal_eigenvalue(-2, 2, 2, c) ≈
                Teukolsky_lambda_const(c, -2, 2, 2, 80) rtol=1e-13
        end
        # The near-degeneracy survives a small imaginary part
        @test_throws AngularContinuationError continue_angular_mode(
            -2, 2, 2, -30.0-0.5im; cache=nothing)
        # Resolvable cases are unaffected, and continuation records a real gap
        @test isfinite(spin_weighted_spheroidal_harmonic(-2, 2, 2, -10.0)(1.1, 0.3))
        @test isfinite(spin_weighted_spheroidal_harmonic(
            -2, 2, 2, -10.0; backend=:dense)(1.1, 0.3))
        pair = continue_angular_mode(-2, 3, 2, 0.4+0.15im; cache=nothing)
        @test SWSH._eigenvector_gap_tol(Float64) <= pair.spectral_gap < Inf
    end

    @testset "Default matrix size" begin
        # Unchanged at c = 0, and growing like sqrt(|c|) beyond it
        @test SWSH._determine_matrix_size_N(-2, 2, 2) == 11
        @test SWSH._determine_matrix_size_N(-2, 2, 2, 20.0) >
            SWSH._determine_matrix_size_N(-2, 2, 2, 5.0) > 11
        # :dense for real c used to stay at N = 11, which is far too small here
        for (s, l, m, c) in ((-2, 2, 2, 20.0), (-2, 2, 2, 80.0), (-2, 10, 2, 20.0))
            @test spin_weighted_spheroidal_harmonic(s, l, m, c; backend=:dense).lambda ≈
                spin_weighted_spheroidal_eigenvalue(s, l, m, c) rtol=1e-13
        end
        # ...and the unresolvable case is now caught without choosing N by hand
        @test_throws ErrorException spin_weighted_spheroidal_harmonic(
            -2, 2, 2, -30.0; backend=:dense)
        # Continuation sizes itself from c: smaller for small |c|, larger for large |c|
        @test continue_angular_mode(-2, 2, 2, 0.3-0.1im; cache=nothing).matrix_size < 33
        pair = continue_angular_mode(-2, 10, 2, 20.0-1.0im; cache=nothing)
        reference = continue_angular_mode(-2, 10, 2, 20.0-1.0im;
            truncation_order=150, cache=nothing)
        @test pair.matrix_size > 41
        @test pair.lambda ≈ reference.lambda rtol=1e-13
        # An explicit size is still honoured
        @test continue_angular_mode(-2, 2, 2, 1.0-4.0im;
            truncation_order=32, cache=nothing).matrix_size == 33
    end

    @testset "Banded solver accepts after one solve" begin
        # The size estimate is usually enough, so a single solve should be accepted,
        # and it should agree with a much larger reference solve
        for (s, l, m, c) in ((-2, 2, 2, 0.1), (-2, 2, 2, 0.68), (-2, 6, 2, 5.0),
                (0, 5, 0, 10.0), (-2, 4, 2, 20.0), (1, 3, -1, -7.0))
            pair = SWSH._adaptive_real_eigenpair(c, s, l, m)
            @test pair.refinement == 0
            idx = l - max(abs(s), abs(m)) + 1
            reference_lambda, reference, _ = SWSH._real_lambda_eigenpair_at_size(
                c, s, l, m, idx + ceil(Int, 3abs(c)) + 100)
            @test pair.lambda ≈ reference_lambda rtol=1e-14
            @test norm(reference[1:pair.size] - pair.coefficients) < 1e-12
            @test norm(reference[pair.size+1:end]) < 1e-14
        end
    end

    @testset "Leaver eigenvalue cross-check" begin
        # The spectral decomposition is treated as the golden standard here.
        cases = [
            (-2, 2, 2, 0.35),
            (-2, 4, 2, 0.28),
            (-1, 3, 1, 0.135),
            (0, 5, 2, 0.24),
            (2, 4, 1, 0.1375),
            (-2, 2, -2, -0.6),
            (-2, 8, 2, 1.4),
            (0, 2, 0, 2.5),
        ]

        for (s, l, m, c) in cases
            @test spin_weighted_spheroidal_eigenvalue(s, l, m, c; method="leaver") ≈
                  spin_weighted_spheroidal_eigenvalue(s, l, m, c) rtol=1e-9 atol=1e-10
        end

        # Complex spheroidicity, as needed for a complex frequency.
        c = 0.7 * (0.2 + 0.15im)
        @test spin_weighted_spheroidal_eigenvalue(-2, 3, 2, c; method="leaver") ≈
              spin_weighted_spheroidal_eigenvalue(-2, 3, 2, c) rtol=1e-8 atol=1e-9

        # A wider working precision survives a spheroidicity at which Float64 gives up,
        # with the tolerance following the precision of c on its own.
        setprecision(BigFloat, 128) do
            λ = spin_weighted_spheroidal_eigenvalue(-2, 2, 2, big(8.0); method="leaver")
            @test Float64(λ) ≈ spin_weighted_spheroidal_eigenvalue(-2, 2, 2, 8.0; N=120) rtol=1e-12 atol=1e-12
            # ... whereas Float64 refuses rather than returning an eigenvalue it cannot resolve.
            @test_throws ErrorException spin_weighted_spheroidal_eigenvalue(-2, 2, 2, 8.0; method="leaver")
        end
    end

    @testset "Leaver harmonic cross-check" begin
        cases = [
            (-2, 2, 2, 0.35),
            (-2, 4, 2, 0.28),
            (-1, 3, 1, 0.135),
            (0, 5, 2, 0.24),
            (2, 4, 1, 0.1375),
            (-2, 2, -2, -0.6),
        ]
        sample_points = [
            (0.45, 0.30),
            (1.10, -0.70),
            (2.30, 1.80),
        ]

        for (s, l, m, c) in cases
            swsh_leaver = spin_weighted_spheroidal_harmonic(s, l, m, c; method="leaver")
            swsh_ref = spin_weighted_spheroidal_harmonic(s, l, m, c; method="jacobi")

            @test swsh_leaver.method == :leaver
            @test swsh_leaver.lambda ≈ swsh_ref.lambda rtol=1e-9 atol=1e-10

            for (theta, phi) in sample_points
                # Including the overall phase: leaver follows the same convention.
                @test swsh_leaver(theta, phi) ≈ swsh_ref(theta, phi) rtol=1e-7 atol=1e-9
                @test swsh_leaver(theta, phi; phi_derivative=2) ≈ swsh_ref(theta, phi; phi_derivative=2) rtol=1e-7 atol=1e-9
                @test swsh_leaver(theta, phi; theta_derivative=1) ≈ swsh_ref(theta, phi; theta_derivative=1) rtol=1e-7 atol=1e-9
                @test swsh_leaver(theta, phi; theta_derivative=2) ≈ swsh_ref(theta, phi; theta_derivative=2) rtol=1e-7 atol=1e-8
                @test swsh_leaver(theta, phi; theta_derivative=1, phi_derivative=1) ≈ swsh_ref(theta, phi; theta_derivative=1, phi_derivative=1) rtol=1e-7 atol=1e-9

                # theta outside [0, π] is folded back the same way.
                @test swsh_leaver(2π - theta, phi) ≈ swsh_ref(theta, phi + π) rtol=1e-7 atol=1e-9
                @test swsh_leaver(-theta, phi) ≈ swsh_ref(theta, phi + π) rtol=1e-7 atol=1e-9
            end

            # Package convention: ∫_0^π |S(θ, ϕ)|^2 sinθ dθ = 1/(2π).
            @test _theta_integral_abs2(swsh_leaver; n=2501) ≈ 1 / (2π) rtol=5e-5 atol=5e-7
        end

        # Spherical limit, where the branch is no longer visible in the recurrence.
        spheroidal = spin_weighted_spheroidal_harmonic(-2, 6, 2, 0.0; method="leaver")
        spherical = spin_weighted_spherical_harmonic(-2, 6, 2; method="direct")
        @test spheroidal(1.1, 0.7) ≈ spherical(1.1, 0.7) rtol=1e-10 atol=1e-12

        #=
        Powers of u are a poorly conditioned basis at large l, so the harmonic
        (unlike the eigenvalue, which stays accurate) runs out of precision.
        =#
        @test spin_weighted_spheroidal_eigenvalue(-2, 20, 2, 0.6; method="leaver") ≈
              spin_weighted_spheroidal_eigenvalue(-2, 20, 2, 0.6) rtol=1e-8 atol=1e-8
        @test_throws ErrorException spin_weighted_spheroidal_harmonic(-2, 20, 2, 0.6; method="leaver")

        # A wider working precision buys back the harmonic that Float64 refuses.
        setprecision(BigFloat, 192) do
            wide = spin_weighted_spheroidal_harmonic(-2, 20, 2, big(0.6); method="leaver")
            reference = spin_weighted_spheroidal_harmonic(-2, 20, 2, 0.6; method="jacobi")
            @test ComplexF64(wide(big(1.1), big(0.4))) ≈ reference(1.1, 0.4) rtol=1e-10 atol=1e-12
        end

        # Supplying the eigenvalue skips the continued-fraction solve.
        s, l, m, c = -2, 3, 2, 0.4
        λ = spin_weighted_spheroidal_eigenvalue(s, l, m, c)
        given = spin_weighted_spheroidal_harmonic(s, l, m, c; method="leaver", lambda=λ)
        @test given.lambda == λ
        @test given(1.1, 0.4) ≈ spin_weighted_spheroidal_harmonic(s, l, m, c; method="leaver")(1.1, 0.4) rtol=1e-8 atol=1e-10
    end

    @testset "The harmonic index must be an integer mode" begin
        #=
        Every method needs an integer l >= max(|s|, |m|). Leaver's continued fraction
        used to accept a non-integer l, but silently returned the nearest integer mode:
        its spectrum is discrete. Non-integer (complex) degree needs its own solver.
        =#
        for method in ("auto", "direct", "jacobi", "chebyshev", "leaver"),
                l in (3.5, 3.0 + 0.1im, 3.0)
            @test_throws ArgumentError spin_weighted_spheroidal_harmonic(-2, l, 2, 0.28; method)
            @test_throws ArgumentError spin_weighted_spheroidal_eigenvalue(-2, l, 2, 0.28; method)
        end
        # Below the lowest mode there is nothing to compute, whatever the method
        for method in ("auto", "leaver")
            @test_throws ArgumentError spin_weighted_spheroidal_harmonic(-2, 1, 2, 0.28; method)
            @test_throws ArgumentError spin_weighted_spheroidal_eigenvalue(-2, 1, 2, 0.28; method)
        end
        # Integer l still works for every method, and method names stay case-insensitive
        @test spin_weighted_spheroidal_harmonic(-2, 3, 2, 0.28; method="LeAvEr").method == :leaver
        @test spin_weighted_spheroidal_eigenvalue(-2, 3, 2, 0.28; method="leaver") ≈
              spin_weighted_spheroidal_eigenvalue(-2, 3, 2, 0.28) rtol=1e-9 atol=1e-10
        @test_throws ErrorException spin_weighted_spherical_harmonic(-2, 3, 2; method="leaver")
    end

    @testset "Advice for an unresolvable eigenvector" begin
        message(c) = try
            spin_weighted_spheroidal_harmonic(-2, 2, 2, c); ""
        catch e
            sprint(showerror, e)
        end
        # The Float64 eigenvalue still separates the pair: the message gives a seeded
        # Leaver recipe, and that recipe returns the right mode in a wider precision
        c = -16.0
        @test occursin("lambda0=big(spin_weighted_spheroidal_eigenvalue(", message(c))
        exact = spin_weighted_spheroidal_eigenvalue(-2, 2, 2, c)
        seeded = spin_weighted_spheroidal_harmonic(-2, 2, 2, big(c); method="leaver",
            lambda0=big(exact))
        @test seeded.lambda ≈ exact rtol=1e-14
        # ...and not its neighbour, which lies only 4e-10 away (relative)
        @test !isapprox(seeded.lambda, spin_weighted_spheroidal_eigenvalue(-2, 3, 2, c); rtol=1e-12)
        # Here even the eigenvalue cannot separate them, and the message says so
        @test occursin("cannot be identified", message(-30.0))
        #=
        Unseeded, Leaver's march in c used to land on the neighbouring l = 3 mode here
        (from c ≈ -10.5 on), in any precision. It now checks that the eigenfunction stays
        the same from step to step, and shortens the step when it does not.
        =#
        c = -12.0
        marched = spin_weighted_spheroidal_eigenvalue(-2, 2, 2, big(c); method="leaver")
        @test marched ≈ spin_weighted_spheroidal_eigenvalue(-2, 2, 2, c) rtol=1e-14
        @test !isapprox(marched, spin_weighted_spheroidal_eigenvalue(-2, 3, 2, c); rtol=1e-12)
    end

    @testset "Methods for a continued eigenpair" begin
        # Complex c goes through a continued eigenpair, which now supports "chebyshev"
        for (s, l, m, c) in ((-2, 3, 2, 0.25 - 0.15im), (-2, 2, 2, 1.0 - 4.0im))
            spectral = spin_weighted_spheroidal_harmonic(s, l, m, c)
            chebyshev = spin_weighted_spheroidal_harmonic(s, l, m, c; method="chebyshev")
            @test chebyshev.method == :chebyshev
            @test chebyshev.lambda == spectral.lambda
            for theta in (0.3, 1.1, 2.5), order in (0, 1)
                @test chebyshev(theta, 0.4; theta_derivative=order) ≈
                    spectral(theta, 0.4; theta_derivative=order) rtol=1e-12
            end
        end
        pair = last(track_angular_mode(-2, 3, 2, [0.25 - 0.15im]).states)
        @test spin_weighted_spheroidal_harmonic(pair; method="chebyshev")(1.1, 0.4) ≈
            spin_weighted_spheroidal_harmonic(pair)(1.1, 0.4) rtol=1e-12
        # Leaver's method finds its own eigenpair, and says so instead of failing further in
        @test_throws ArgumentError spin_weighted_spheroidal_harmonic(pair; method="leaver")
    end

    @testset "Chebyshev solver" begin
        #=
        The Chebyshev solver used to fail in two ways. With m != ±s the harmonic vanishes at
        both poles, so a node at the equator left only zero boundary data (error of order 1).
        With m ± s odd the harmonic goes like a half-integer power of 1 ∓ cos(theta) at the
        poles, which a Chebyshev series in cos(theta) resolves slowly (errors of ~1e-5).
        =#
        thetas = range(0.0, π, length=41)
        for (s, l, m, c) in ((0, 4, 1, 2.0), (2, 3, -1, 1.0), (-2, 3, 0, 0.5 - 0.5im),
                             (-2, 6, -4, 2.5), (1, 2, 0, 0.0))
            spectral = spin_weighted_spheroidal_harmonic(s, l, m, c)
            chebyshev = spin_weighted_spheroidal_harmonic(s, l, m, c; method="chebyshev")
            scale = maximum(abs(spectral(theta, 0.0)) for theta in thetas)
            # derivatives are only checked away from the poles, where they may be less accurate
            for order in (0, 1), theta in (order == 0 ? thetas : thetas[2:end-1])
                @test abs(chebyshev(theta, 0.4; theta_derivative=order) -
                    spectral(theta, 0.4; theta_derivative=order)) <= 1e-11 * scale
            end
        end
        for (s, l, m) in ((-2, 20, 1), (0, 3, 0), (1, 4, 2))
            chebyshev = spin_weighted_spherical_harmonic(s, l, m; method="chebyshev")
            # direct evaluation is itself only good to ~1e-10 at l = 20
            reference = spin_weighted_spherical_harmonic(s, l, m; method="jacobi")
            for theta in thetas
                @test chebyshev(theta, 0.4) ≈ reference(theta, 0.4) atol=1e-10
            end
        end
    end
end

@testset "All methods agree outside [0, π]" begin
    # Outside [0, π] every method evaluates at the mirrored point (2π - θ, φ + π)
    thetas = (4.0, -0.5, 2π + 0.3, -3.5)
    for (s, l, m) in ((-2, 5, 1), (1, 3, -2), (-1, 4, 0), (2, 6, -3))
        direct = spin_weighted_spherical_harmonic(s, l, m; method="direct")
        for method in ("jacobi", "chebyshev"), θ in thetas, d in 0:2, p in 0:1
            Y = spin_weighted_spherical_harmonic(s, l, m; method)
            @test Y(θ, 0.7; theta_derivative=d, phi_derivative=p) ≈
                direct(θ, 0.7; theta_derivative=d, phi_derivative=p) rtol=1e-8 atol=1e-10
        end
    end
    for (s, l, m) in ((-2, 2, 2), (1, 3, -2))
        reference = spin_weighted_spheroidal_harmonic(s, l, m, 0.7; method="direct")
        for method in ("jacobi", "chebyshev", "leaver"), θ in thetas, d in 0:2, p in 0:1
            h = spin_weighted_spheroidal_harmonic(s, l, m, 0.7; method)
            @test h(θ, 0.7; theta_derivative=d, phi_derivative=p) ≈
                reference(θ, 0.7; theta_derivative=d, phi_derivative=p) rtol=1e-9 atol=1e-11
        end
    end
end

@testset "Theta derivatives of the folded value" begin
    hs = map(method -> spin_weighted_spheroidal_harmonic(0, 2, -1, 0.4; method),
        (:direct, :jacobi, :chebyshev, :leaver))
    angles = [-0.5, 4.0, 2π + 0.3]
    for h in (spin_weighted_spherical_harmonic(0, 1, 0), hs...)
        values, firsts, seconds = value_and_theta_derivatives(h, angles, 0.7)
        @test value_and_theta_derivatives!(similar(values), similar(firsts), similar(seconds), h, angles, 0.7) ==
            (values, firsts, seconds)
        for (i, θ) in enumerate(angles)
            δ = 1e-4
            left, right = h(θ - δ, 0.7), h(θ + δ, 0.7)
            value, first = value_and_theta_derivative(h, θ, 0.7)
            @test value ≈ values[i] atol=1e-12
            @test h(θ, 0.7; theta_derivative=1) ≈ (right - left) / (2δ) atol=2e-8
            @test first ≈ firsts[i] atol=1e-12
            @test first ≈ h(θ, 0.7; theta_derivative=1) atol=1e-12
            @test seconds[i] ≈ (right - 2values[i] + left) / δ^2 atol=2e-7
            @test seconds[i] ≈ h(θ, 0.7; theta_derivative=2) atol=1e-12
        end
    end
end

@testset "Jacobi evaluation near the poles" begin
    # A negative Jacobi parameter puts a factor (1 - cos θ)^k or (1 + cos θ)^k into the polynomial,
    # which cos θ cannot resolve near the pole: it is taken out exactly in terms of sin(θ/2), cos(θ/2)
    for (s, l, m) in ((-1, 30, 0), (-2, 31, 1), (2, 32, -1), (1, 3, 0)),
            θ in (1e-8, 1e-5, 1e-3, π - 1e-5, π - 1e-8)
        Y = spin_weighted_spherical_harmonic(s, l, m; method="jacobi")
        exact = spin_weighted_spherical_harmonic(s, l, m; method="jacobi", precision=256)
        scale = sqrt((2l + 1) / 4π)
        for d in 0:2
            @test abs(Y(θ, 0.3; theta_derivative=d) -
                ComplexF64(exact(big(θ), big(0.3); theta_derivative=d))) <= 1e-13 * scale * (l + 1)^d
        end
    end
end

@testset "Equator values for the Chebyshev solver" begin
    # sYlm(π/2) and dsYlm/dθ(π/2) are exact integer sums over 2^l
    for (s, l, m) in ((-2, 20, 1), (0, 3, 0), (1, 4, 2), (2, 35, -7))
        exact = spin_weighted_spherical_harmonic(s, l, m; method="jacobi", precision=256)
        for d in 0:1
            @test SWSH._spherical_harmonic_at_pi_over_2(Float64, s, l, m; theta_derivative=d) ≈
                Float64(real(exact(big(π) / 2, big(0); theta_derivative=d))) rtol=1e-15 atol=1e-15
        end
    end
    # the case of the Chebyshev solver test that failed on another platform by 1.1e-10, now well inside
    cheb = spin_weighted_spherical_harmonic(-2, 20, 1; method="chebyshev")
    exact = spin_weighted_spherical_harmonic(-2, 20, 1; method="jacobi", precision=256)
    θ = range(0.0, π, length=41)[38]
    @test abs(cheb(θ, 0.4) - ComplexF64(exact(big(θ), big(0.4)))) < 1e-11
end

@testset "Leaver θ-derivatives at the poles" begin
    # The derivatives come from the Taylor coefficients of the Leaver form, exactly at the poles too
    for (s, l, m, c) in ((-2, 2, 2, 0.5), (0, 4, 1, 2.0), (2, 3, -1, 0.5 - 0.5im))
        leaver = spin_weighted_spheroidal_harmonic(s, l, m, c; method="leaver")
        spectral = spin_weighted_spheroidal_harmonic(s, l, m, c)
        for d in 1:3
            scale = maximum(abs(spectral(t, 0.0; theta_derivative=d)) for t in 0.05:0.1:3.1)
            for θ in (0.0, 1e-8, 0.3, π - 1e-8, π)
                @test abs(leaver(θ, 0.4; theta_derivative=d) - spectral(θ, 0.4; theta_derivative=d)) <= 1e-8 * scale
            end
        end
    end
end

@testset "One phase convention for complex c" begin
    # Every method makes the overlap with sYlm real and positive
    for (s, l, m, c) in ((2, 3, -1, 0.5 - 0.5im), (-2, 2, 2, 1.0 - 2.0im))
        spectral = spin_weighted_spheroidal_harmonic(s, l, m, c)
        target = spectral.coeffs[l - max(abs(s), abs(m)) + 1]
        @test abs(imag(target)) <= 4eps() * abs(target) && real(target) > 0
        for h in (spin_weighted_spheroidal_harmonic(s, l, m, c; method="leaver"),
                  spin_weighted_spheroidal_harmonic(s, l, m, c; method="chebyshev"),
                  spin_weighted_spheroidal_harmonic(s, l, m, c; backend="dense"),
                  spin_weighted_spheroidal_harmonic(continue_angular_mode(s, l, m, c)))
            for θ in (0.3, 1.1, 2.5)
                @test h(θ, 0.4) ≈ spectral(θ, 0.4) rtol=1e-10
            end
        end
    end
end

@testset "The documented conversion to the BHPToolkit normalization" begin
    # BHPToolkit normalizes the square of the harmonic, without the complex conjugate:
    # S / sqrt(sum(b^2)) satisfies ∫ S² sin θ dθ = 1/(2π)
    for (s, l, m, c) in ((-2, 2, 2, 0.5 - 0.5im), (-2, 3, 1, 1.0 - 2.0im), (-1, 4, -2, 0.7 + 0.3im))
        S = spin_weighted_spheroidal_harmonic(s, l, m, c)
        scale = sqrt(sum(b^2 for b in S.coeffs))
        theta = range(0.0, π; length=4001)
        values = [(S(t, 0.0) / scale)^2 * sin(t) for t in theta]
        integral = step(theta) * (sum(values) - (first(values) + last(values)) / 2)
        @test integral ≈ 1 / (2π) rtol=1e-6
    end
end

@testset "Analytic normalization for complex c" begin
    # Gauss-Legendre quadrature in cos θ for 2π ∫ f(θ) sin θ dθ
    J = SymTridiagonal(zeros(120), [k / sqrt(4k^2 - 1) for k in 1:119])
    nodes, vectors = eigen(J)
    thetas, weights = acos.(nodes), 2π .* 2 .* vectors[1, :] .^ 2
    squared_integral(S) = sum(weights .* S.(thetas, 0.0) .^ 2)

    # Real c: the two normalizations give the same harmonic, digit for digit
    for c in (0.35, 2.5, -1.2), method in ("auto", "chebyshev", "leaver")
        modulus = spin_weighted_spheroidal_harmonic(-2, 3, 2, c; method)
        analytic = spin_weighted_spheroidal_harmonic(-2, 3, 2, c; method, normalization=:analytic)
        @test analytic.lambda == modulus.lambda
        for θ in (0.3, 1.1, 2.5)
            @test analytic(θ, 0.4) == modulus(θ, 0.4)
            @test analytic(θ, 0.4; theta_derivative=1) == modulus(θ, 0.4; theta_derivative=1)
        end
    end

    # Complex c = aω at (approximate) Kerr quasinormal frequencies of s = -2, n = 0..3: ∫S² dΩ = 1,
    # while the modulus normalization misses it by 1e-4 to 1e-2; the eigenvalue is unchanged
    omegas = Dict(
        (2, 0.3) => (0.4206 - 0.0876im, 0.4011 - 0.2654im, 0.3671 - 0.4496im, 0.3293 - 0.6378im),
        (2, 0.7) => (0.5326 - 0.0808im, 0.5212 - 0.2445im, 0.4999 - 0.4128im, 0.4713 - 0.5864im),
        (2, 0.9) => (0.6716 - 0.0649im, 0.6647 - 0.1956im, 0.6514 - 0.3284im, 0.6318 - 0.4641im),
        (3, 0.3) => (0.6604 - 0.0904im, 0.6460 - 0.2731im, 0.6197 - 0.4606im, 0.5861 - 0.6521im),
        (3, 0.7) => (0.8017 - 0.0841im, 0.7926 - 0.2532im, 0.7751 - 0.4249im, 0.7509 - 0.5996im),
        (3, 0.9) => (0.9785 - 0.0688im, 0.9734 - 0.2068im, 0.9632 - 0.3459im, 0.9480 - 0.4864im))
    for ((l, a), frequencies) in omegas, (n, omega) in enumerate(frequencies)
        c = a * omega
        modulus = spin_weighted_spheroidal_harmonic(-2, l, l, c)
        analytic = spin_weighted_spheroidal_harmonic(-2, l, l, c; normalization=:analytic)
        @test analytic.lambda == modulus.lambda
        @test abs(squared_integral(analytic) - 1) <= 1e-12
        @test abs(squared_integral(modulus) - 1) > 1e-4
        # The other methods agree with the spectral decomposition
        if n in (1, 4)
            for method in ("chebyshev", "leaver")
                h = spin_weighted_spheroidal_harmonic(-2, l, l, c; method, normalization=:analytic)
                @test h(1.1, 0.4) ≈ analytic(1.1, 0.4) rtol=1e-10
            end
            for h in (spin_weighted_spheroidal_harmonic(-2, l, l, c; backend="dense", normalization=:analytic),
                      spin_weighted_spheroidal_harmonic(continue_angular_mode(-2, l, l, c); normalization=:analytic))
                @test h(1.1, 0.4) ≈ analytic(1.1, 0.4) rtol=1e-10
            end
        end
    end

    # Analyticity: the derivative in c along the real and the imaginary direction agree
    # (Cauchy-Riemann) with the analytic normalization, but not with the modulus
    h = 1e-4
    for (l, c) in ((2, 0.7 * (0.4713 - 0.5864im)), (3, 0.9 * (0.6318 - 0.4641im)))
        mismatch(normalization) = begin
            S(c) = spin_weighted_spheroidal_harmonic(-2, l, l, c; normalization)(1.1, 0.0)
            along_real = (S(c + h) - S(c - h)) / 2h
            along_imaginary = (S(c + im * h) - S(c - im * h)) / (2im * h)
            abs(along_real - along_imaginary) / abs(along_real)
        end
        @test mismatch(:analytic) <= 1e-7
        @test mismatch(:modulus) >= 1e-2
    end

    # The spherical overlap crosses the imaginary axis on this regular branch.
    cs = (8.30748658, 8.30748678) .* cis(0.1)
    path = track_angular_mode(-2, 3, 2, collect(cs))
    harmonics = map(cs) do c
        pair = only(filter(state -> state.c == c, path.states))
        tracked = spin_weighted_spheroidal_harmonic(pair; normalization=:analytic)
        @test sum(z -> z^2, tracked.coeffs) ≈ 1 atol=1e-13
        for method in (:jacobi, :chebyshev)
            endpoint = spin_weighted_spheroidal_harmonic(-2, 3, 2, c; method, normalization=:analytic)
            @test endpoint(1.1, 0) ≈ tracked(1.1, 0) atol=1e-11
        end
        tracked
    end
    @test abs(harmonics[1](1.1, 0) - harmonics[2](1.1, 0)) < 1e-7

    # Leaver's march needs wider arithmetic at this spheroidicity.
    for c in cs
        spectral = spin_weighted_spheroidal_harmonic(-2, 3, 2, c; precision=128, normalization=:analytic)
        leaver = spin_weighted_spheroidal_harmonic(-2, 3, 2, c;
            method=:leaver, precision=128, normalization=:analytic)
        @test leaver(1.1, 0) ≈ spectral(1.1, 0) atol=1e-22
    end

    c = 0.5 - 0.5im
    reference = spin_weighted_spheroidal_harmonic(-2, 2, 2, c; normalization=:analytic)
    for seed in ((; lambda=reference.lambda), (; lambda0=reference.lambda))
        leaver = spin_weighted_spheroidal_harmonic(-2, 2, 2, c; method=:leaver, normalization=:analytic, seed...)
        @test leaver(1.1, 0.4) ≈ reference(1.1, 0.4) rtol=1e-11
    end
    wrong_mode = spin_weighted_spheroidal_eigenvalue(-2, 3, 2, c; method=:leaver)
    @test_throws ErrorException spin_weighted_spheroidal_harmonic(-2, 2, 2, c;
        method=:leaver, normalization=:analytic, lambda=wrong_mode)

    @test_throws ArgumentError spin_weighted_spheroidal_harmonic(-2, 2, 2, 0.5 - 0.5im; normalization=:bhpt)
end

@testset "The harmonic and its θ-derivative in one pass" begin
    # value_and_theta_derivative returns what the two separate calls return, for every method
    base = (1e-8, 1e-5, 1e-3, 0.3, π / 2)
    thetas = (base..., (π - θ for θ in base)...)
    refused = 0
    for s in (-2, 2), c in (0.0, 0.5, 2.5, 19.6, 0.5 - 0.2im, 2.5 - 1.0im, 19.6 - 4.0im), l in 2:20, m in -l:l
        S = try
            spin_weighted_spheroidal_harmonic(s, l, m, c)
        catch err
            # at |c| = 19.6 some modes are nearly degenerate with a neighbour, which Float64 refuses
            message = err isa AngularContinuationError ? err.message : err isa ErrorException ? err.msg : ""
            occursin("cannot be resolved", message) || rethrow()
            refused += 1
            continue
        end
        separate = [(S(θ, 0.7), S(θ, 0.7; theta_derivative=1)) for θ in thetas]
        one_pass = [value_and_theta_derivative(S, θ, 0.7) for θ in thetas]
        value_scale = maximum(abs(p[1]) for p in separate)
        derivative_scale = maximum(abs(p[2]) for p in separate)
        # measured: values to 1e-14 and derivatives to 1e-13 of their largest size
        @test maximum(abs(a[1] - b[1]) for (a, b) in zip(separate, one_pass)) <= 1e-13 * value_scale
        @test maximum(abs(a[2] - b[2]) for (a, b) in zip(separate, one_pass)) <= 1e-12 * derivative_scale
    end
    @test refused < 100

    # Near the poles, against the same harmonic evaluated at 256 bits (measured: 2e-14 and 3e-14)
    pole_thetas = ((θ for θ in (1e-8, 1e-5, 1e-3))..., (π - θ for θ in (1e-8, 1e-5, 1e-3))...)
    for s in (-2, 2), c in (0.0, 2.5, 2.5 - 1.0im), l in (2, 8, 20), m in unique([-l, -l + 1, -2, -1, 0, 1, 2, l - 1, l])
        S = spin_weighted_spheroidal_harmonic(s, l, m, c)
        grid = range(0.02, 3.12; length=32)
        value_scale = maximum(abs(S(θ, 0.7)) for θ in grid)
        derivative_scale = maximum(abs(S(θ, 0.7; theta_derivative=1)) for θ in grid)
        for θ in pole_thetas
            value, derivative = setprecision(BigFloat, 256) do
                S(big(θ), big(0.7)), S(big(θ), big(0.7); theta_derivative=1)
            end
            one_value, one_derivative = value_and_theta_derivative(S, θ, 0.7)
            @test abs(one_value - value) <= 1e-13 * value_scale
            @test abs(one_derivative - derivative) <= 1e-13 * derivative_scale
            @test abs(S(θ, 0.7; theta_derivative=1) - derivative) <= 1e-13 * derivative_scale
        end
    end

    # The vector method gives the scalar results; other methods and the poles fall back to the two calls
    S = spin_weighted_spheroidal_harmonic(-2, 7, -3, 1.5 - 0.5im)
    angles = [0.0, 1e-9, 0.4, 2.0, π, 4.0]
    values, derivatives = value_and_theta_derivative(S, angles, 0.3)
    @test isequal(values, [value_and_theta_derivative(S, θ, 0.3)[1] for θ in angles])
    @test isequal(derivatives, [value_and_theta_derivative(S, θ, 0.3)[2] for θ in angles])
    for θ in (0.0, π)
        @test isequal(value_and_theta_derivative(S, θ, 0.3), (S(θ, 0.3), S(θ, 0.3; theta_derivative=1)))
    end
    for method in ("direct", "chebyshev", "leaver")
        h = spin_weighted_spheroidal_harmonic(-2, 3, 1, 0.7; method)
        @test isequal(value_and_theta_derivative(h, 1.1, 0.3), (h(1.1, 0.3), h(1.1, 0.3; theta_derivative=1)))
    end
    for method in ("jacobi", "direct")
        Y = spin_weighted_spherical_harmonic(2, 9, -4; method)
        value, derivative = value_and_theta_derivative(Y, 1e-6, 0.3)
        @test value ≈ Y(1e-6, 0.3) rtol=1e-13
        @test derivative ≈ Y(1e-6, 0.3; theta_derivative=1) rtol=1e-13
    end

    # BigFloat: the one-pass result keeps the precision of the harmonic
    B = spin_weighted_spheroidal_harmonic(-2, 5, -3, 7//20 - 1im//10; precision=256)
    value, derivative = value_and_theta_derivative(B, 1.1, 0.3)
    @test value isa Complex{BigFloat} && precision(real(value)) == 256
    @test abs(value - B(1.1, 0.3)) <= 1e-70
    @test abs(derivative - B(1.1, 0.3; theta_derivative=1)) <= 1e-70

    # No allocation per Float64 call
    S = spin_weighted_spheroidal_harmonic(-2, 9, 2, 2.5)
    evaluate(S) = value_and_theta_derivative(S, 1.1, 0.0)
    evaluate(S)
    @test (@allocated evaluate(S)) == 0
end

include("eigenvalue_derivative.jl")
include("theta_derivatives.jl")
include("accessors.jl")
include("basis.jl")
include("precision.jl")
include("threads.jl")
