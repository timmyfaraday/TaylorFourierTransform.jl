################################################################################
#  Copyright 2022, Tom Van Acker (BASF), Jose Antonio de la O Serna (UANL)     #
################################################################################
# TaylorFourierTransform.jl                                                    #
# A Julia package for Taylor-Fourier Transform.                                #
# See http://github.com/timmyfaraday/TaylorFourierTransform.jl                 #
################################################################################

@testset "Rate-of-change-of-frequency" begin
    # a signal of which the frequency rises from 50 Hz at 2 Hz/s
    t       = collect(0:0.001:1.0)
    s       = cos.(2 * pi .* (50.0 .* t .+ t.^2))
    sol     = tft(s, t, [1], 2, 50.0, 9)
    rI      = interior(sol)
    @test isapprox(rocof(sol)[rI], fill(2.0, length(rI)), atol=1e-4)
    # it is the time derivative of the frequency
    @test isapprox(diff(frequency(sol)[rI]) ./ 0.001, fill(2.0, length(rI) - 1), atol=1e-3)
end
