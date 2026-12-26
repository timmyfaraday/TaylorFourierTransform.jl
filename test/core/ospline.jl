################################################################################
#  Copyright 2022, Tom Van Acker (BASF), Jose Antonio de la O Serna (UANL)     #
################################################################################
# TaylorFourierTransform.jl                                                    #
# A Julia package for Taylor-Fourier Transform.                                #
# See http://github.com/timmyfaraday/TaylorFourierTransform.jl                 #
################################################################################

@testset "O-spline" begin

    @testset "Interpolation, K = $K, N = $N" for K in 0:10, N in (4, 5, 20, 21)
        Φ   = TFT.sample_ospline(0, K, N)
        M   = TFT.center(K, N)
        u   = ((0:(K + 1) * N - 1) .- M) ./ N

        # one at the center, zero at the other integers 
        @test Φ[M + 1, 1] ≈ 1.0
        @test all(abs(Φ[nj, 1]) < 1e-9 for nj in eachindex(u) if isinteger(u[nj]) && u[nj] != 0)
        # the shifts of the o-spline add up to one, i.e., a partition of unity
        @test all(isapprox(sum(Φ[nj:N:end, 1]), 1.0, atol=1e-9) for nj in 1:N)
    end

    @testset "Derivatives" begin
        # central difference of the o-spline, away from its knots 
        K, N = 9, 1000
        Φ   = TFT.sample_ospline(2, K, N)
        nj  = [j for j in 2:(K + 1) * N - 1 if 5 < mod(j - 1, N) < N - 5]
        d1  = (Φ[nj .+ 1, 1] .- Φ[nj .- 1, 1]) .* (N / 2)
        d2  = (Φ[nj .+ 1, 1] .- 2 .* Φ[nj, 1] .+ Φ[nj .- 1, 1]) .* N^2
        @test isapprox(Φ[nj, 2], d1, rtol=1e-4)
        @test isapprox(Φ[nj, 3], d2, rtol=1e-4)
    end

    @testset "Degree of the derivative" begin
        @test size(TFT.sample_ospline(3, 3, 4)) == (16, 4)
        @test_throws ArgumentError TFT.sample_ospline(4, 3, 4)
    end

end
