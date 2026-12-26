################################################################################
#  Copyright 2022, Tom Van Acker (BASF), Jose Antonio de la O Serna (UANL)     #
################################################################################
# TaylorFourierTransform.jl                                                    #
# A Julia package for Taylor-Fourier Transform.                                #
# See http://github.com/timmyfaraday/TaylorFourierTransform.jl                 #
################################################################################

# dynamic phasor of a polynomial amplitude and a constant anti-rotating phase
@testset "Estimators" begin

    F   = 50.0
    D   = 1

    # an even degree K, an odd number of samples N and an odd harmonic H each 
    # shift the center of the filter with respect to the fundamental cycle
    @testset "Phase, K = $K, N = $N, H = $H" for K in (1, 2, 9, 10), N in (20, 21), H in (1, 2, 5)
        t       = collect(0:(K + 4) * N) ./ (N * F)
        A(t)    = 3.0 + 2.0 * t
        s       = A.(t) .* cos.(2 * pi * H * F .* t .+ 0.4)

        slow    = tft(s, t, [H], D, F, K)
        fast    = ftft(s, t, [H], D, F, K)
        rI      = interior(slow)

        @test length(rI) == length(t) - (K + 1) * N + 1
        for sol in (slow, fast)
            @test isapprox(TFT.a(sol,0,H)[rI], A.(t[rI]), atol=atol)
            @test isapprox(TFT.a(sol,1,H)[rI], fill(2.0, length(rI)), atol=atol)
            @test all(isapprox.(TFT.φ(sol,0,H)[rI], 0.4, atol=atol))
            @test all(isapprox.(TFT.φ(sol,1,H)[rI], 0.0, atol=atol))
        end
    end

    @testset "TFT equals FTFT at every sample, K = $K, N = $N" for K in (0, 3, 4), N in (8, 9)
        s   = [sin(n^2 / 7) + n / 50 for n in 0:99]
        t   = (0:99) ./ (N * F)
        slow, fast = tft(s, t, min(1, K), F, K), ftft(s, t, min(1, K), F, K)
        @test slow.prob.h == fast.prob.h == collect(0:(N ÷ 2))
        @test all(isapprox(slow.X[h], fast.X[h], atol=1e-9 * F) for h in slow.prob.h)
    end

    @testset "K = 0 is the discrete Fourier transform" begin
        N   = 16
        s   = [sin(n^2 / 7) for n in 0:N-1]
        sol = tft(s, (0:N-1) ./ (N * F), 0, F, 0)
        idm = first(interior(sol))
        @test interior(sol) == idm:idm
        dft(h) = sum(s[n + 1] * cispi(-2 * h * n / N) for n in 0:N-1) / N
        @test all(isapprox(TFT.a(sol,0,h)[idm], 2 * abs(dft(h)), atol=atol) for h in 1:7)
    end

    @testset "Default harmonics count every harmonic once" begin
        t   = collect(0:0.001:0.4)
        s   = 1.0 .+ 2.0 .* cos.(2 * pi * F .* t) .+ 3.0 .* cos.(4 * pi * F .* t .+ 1.0) .+ cos.(18 * pi * F .* t)
        for sol in (tft(s, t, 0, F, 5), ftft(s, t, 0, F, 5))
            @test maximum(abs, error(sol)) < atol
        end
        # any signal, up to the Nyquist frequency, for N even and odd
        s   = [sin(n^2 / 7) + n / 50 for n in 0:99]
        for N in (8, 9), K in (3, 4)
            sol = ftft(s, (0:99) ./ (N * F), 0, F, K)
            @test maximum(abs, error(sol)) < atol
        end
    end

end
