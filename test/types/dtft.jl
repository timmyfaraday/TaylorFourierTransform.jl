################################################################################
#  Copyright 2022, Tom Van Acker (BASF), Jose Antonio de la O Serna (UANL)     #
################################################################################
# TaylorFourierTransform.jl                                                    #
# A Julia package for Taylor-Fourier Transform.                                #
# See http://github.com/timmyfaraday/TaylorFourierTransform.jl                 #
################################################################################

@testset "Problem" begin

    F   = 50.0
    t   = collect(0:0.001:0.2)
    s   = cos.(2 * pi * F .* t)
    N(t, F=F) = tft(cos.(t), t, [1], 0, F, 1).prob.N

    @testset "Inconsistent input" begin
        # NB: @test_throws with a message requires julia 1.8
        @test_throws "inconsistent"     tft(s[1:end-1], t, [1], 0, F, 1)
        @test_throws "equidistant"      tft(s, [t[1:end-1]; 0.3], [1], 0, F, 1)
        @test_throws "equidistant"      tft(s, reverse(t), [1], 0, F, 1)
        @test_throws "integer number"   tft(s, t, [1], 0, 49.0, 1)
        @test_throws "not positive"     tft(s, t, [1], 0, 0.0, 1)
        @test_throws "derivative"       tft(s, t, [1], 2, F, 1)
        @test_throws "Nyquist"          tft(s, t, [11], 0, F, 1)
        @test_throws "Nyquist"          ftft(s, t, [-1], 0, F, 1)
        @test_throws "unavailable"      amplitude(tft(s, t, [1], 0, F, 1), 1, 1)
        @test_throws "unavailable"      amplitude(tft(s, t, [1], 0, F, 1), 0, 2)
    end

    @testset "Offset of the discrete time" begin
        @test N(t) == 20
        @test N(collect(1e4 .+ (0:4000) .* 25e-6)) == 800
        @test N(collect(1.7e9 .+ (0:4000) .* 25e-6)) == 800
    end

    @testset "Ranges as input" begin
        @test tft(s, 0:0.001:0.2, 1:3, 0, F, 1).X[1] ≈ tft(s, t, [1, 2, 3], 0, F, 1).X[1]
    end

    @testset "The exports leave Base.error available" begin
        @test_throws ErrorException error("message")
    end

end
