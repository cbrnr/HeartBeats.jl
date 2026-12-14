using HeartBeats, Test

@testset "HeartBeats" begin
    ecg = example_ecg()
    fs = 360
    @test length(detect_heartbeats(ecg, fs)) == 481  # same as sleepecg

    # A beat at the very start followed by a premature one within the T-wave window
    # (360 ms): the slope check of the first beat walks back to the first sample, which
    # used to read index 0 (BoundsError).
    fs = 100
    beats = [0.01; 0.31; 0.31 .+ 0.8 .* (1:10)]
    t = (0:930) ./ fs
    ecg = zeros(length(t))
    for c in beats
        @. ecg += exp(-(t - c)^2 / (2 * 0.008^2)) -              # R
                  0.3 * exp(-(t - c - 0.016)^2 / (2 * 0.008^2)) + # S
                  0.25 * exp(-(t - c - 0.25)^2 / (2 * 0.04^2))    # T
    end
    @test detect_heartbeats(ecg, fs) == round.(Int, beats .* fs) .+ 1

    # Non-integer sampling frequency and signals shorter than two seconds (even and odd
    # length) used to throw errors.
    ecg = example_ecg()
    @test detect_heartbeats(ecg, 360.0) == detect_heartbeats(ecg, 360)
    @test detect_heartbeats(ecg[1:540], 360) == [126, 343]
    @test detect_heartbeats(ecg[1:541], 360) == [126, 343]

    # Invalid input
    @test_throws ArgumentError detect_heartbeats(zeros(3600), 360)  # flat
    @test_throws ArgumentError detect_heartbeats([1.0], 360)  # one sample
    @test_throws ArgumentError detect_heartbeats([ecg[1:99]; NaN; ecg[101:3600]], 360)
    @test_throws ArgumentError detect_heartbeats(ecg, 60)  # at most twice the upper cutoff

    # Flat data at the beginning is skipped, so it doesn't affect the thresholds.
    @test detect_heartbeats([zeros(900); ecg], 360) == detect_heartbeats(ecg, 360) .+ 900

    # More beats than signal_len ÷ refractory_samples (a short signal with beats every
    # 210 ms) used to overflow the RR interval buffer (BoundsError).
    fs = 100
    beats = 0.02:0.21:2.14
    t = (0:214) ./ fs
    ecg = zeros(length(t))
    for c in beats
        @. ecg += exp(-(t - c)^2 / (2 * 0.008^2)) -              # R
                  0.3 * exp(-(t - c - 0.016)^2 / (2 * 0.008^2))   # S
    end
    @test detect_heartbeats(ecg, fs) == round.(Int, beats .* fs) .+ 1
end
