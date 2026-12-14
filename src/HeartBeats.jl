module HeartBeats

export detect_heartbeats, example_ecg

using DelimitedFiles, DSP, Statistics

"""
    example_ecg()

Return example ECG data as obtained from `scipy.misc.electrocardiogram()`.
"""
function example_ecg()
    vec(readdlm(joinpath(pkgdir(HeartBeats, "data"), "ecg.txt")))
end

"""
    detect_heartbeats(ecg, fs)

Detect heartbeats in ECG signal `ecg` (recorded with sampling frequency `fs`).

The sampling frequency must be higher than 60 Hz (twice the upper cutoff frequency of the
bandpass filter); 100 Hz or higher is recommended. The signal must not contain NaN or Inf
values. Flat data at the beginning of the signal is skipped. Returns the indices of the
detected heartbeats.
"""
function detect_heartbeats(ecg::AbstractVector, fs::Real)
    # Pan-Tompkins detector based on https://github.com/cbrnr/sleepecg
    fs > 60 || throw(ArgumentError("sampling frequency must be higher than 60 Hz, got $fs"))
    length(ecg) >= 2 || throw(ArgumentError("ECG signal must have more than one sample"))
    all(isfinite, ecg) || throw(ArgumentError(
        "ECG signal contains non-finite values (NaN or Inf); interpolate or remove them"))

    # skip flat data at the beginning, which would mess up the detection thresholds
    first_nonflat = firstindex(ecg)
    if ecg[begin + 1] == ecg[begin]
        first_nonflat = findfirst(!=(ecg[begin]), ecg)
        isnothing(first_nonflat) && throw(ArgumentError("ECG signal is flat"))
    end
    skipped = first_nonflat - firstindex(ecg)

    # bandpass filter between 5-30Hz
    filtered = filtfilt(
        digitalfilter(Bandpass(5, 30), Butterworth(2); fs=fs), ecg[first_nonflat:end]
    )

    # first two seconds (or the whole signal if it is shorter)
    n = min(trunc(Int, 2 * fs), length(filtered))

    # 5-point derivative
    derivative = xcorr(filtered, [-1, -2, 0, 2, 1])[3:end-2]

    integrated = conv(derivative.^2, ones(trunc(Int, 0.15 * fs)))
    offset = (length(integrated) - length(derivative)) ÷ 2
    integrated = integrated[offset + 1 : offset + length(derivative)]  # mode="same"

    signal_len = length(filtered)
    beat_mask = zeros(Bool, signal_len)
    refractory_samples = trunc(Int, 0.2 * fs)  # 200ms
    t_wave_samples = trunc(Int, 0.36 * fs)  # 360ms

    s_f = maximum(filtered[1:n])  # filtered signal
    n_f = mean(filtered[1:n])  # filtered noise
    s_i = maximum(integrated[1:n])  # integrated signal
    n_i = mean(integrated[1:n])  # integrated noise
    threshold_i1 = n_i + 0.25 * (s_i - n_i)
    threshold_f1 = n_f + 0.25 * (s_f - n_f)

    rr_intervals = zeros(signal_len ÷ refractory_samples + 1)
    num_peaks_found = 0

    peak_index = -refractory_samples + 2
    previous_peak_index = -refractory_samples + 2
    searchback_start_index = previous_peak_index + refractory_samples
    RR_missed_limit = 0.0
    RR_low_limit = 0.0
    RR_high_limit = 0.0

    # If the peak found by a searchback is rejected as a T wave, no new searchback is
    # performed (it would find the same peak again) until the next signal peak has been
    # found. A searchback that finds no candidate at all does not disable searchback.
    do_searchback = true

    # weight of a new signal peak in the running estimates s_f and s_i
    signal_peak_weight = 0.125

    index = 2
    while index < signal_len
        PEAKF = 0.0
        PEAKI = 0.0
        signal_peak_found = false
        noise_peak_found = false
        if (num_peaks_found > 1 && index - previous_peak_index > RR_missed_limit && do_searchback) ||
           (num_peaks_found == 0 && index - 1 > fs) ||  # (index - 1 is the time in samples)
           (num_peaks_found == 1 && index - previous_peak_index > 1.5 * fs)
            # up to 15 searchback runs, each with thresholds reduced by a further half
            for i = 1:15
                found_a_candidate = false
                searchback_divisor = 2^i
                best_searchback_index = searchback_start_index
                best_candidate_amplitude = -1
                searchback_index = best_searchback_index
                while searchback_index < index
                    PEAKF = filtered[searchback_index]
                    if PEAKF > filtered[searchback_index + 1]
                        if PEAKF > filtered[searchback_index - 1]
                            PEAKI = integrated[searchback_index]
                            if (threshold_f1 / searchback_divisor < PEAKF && PEAKF < threshold_f1 && threshold_i1 / searchback_divisor < PEAKI) ||
                               (threshold_i1 / searchback_divisor < PEAKI && PEAKI < threshold_i1 && threshold_f1 / searchback_divisor < PEAKF)
                                if PEAKF > best_candidate_amplitude
                                    best_searchback_index = searchback_index
                                    best_candidate_amplitude = filtered[searchback_index]
                                    found_a_candidate = true
                                end
                            end
                        end
                        searchback_index += 1
                    end
                    searchback_index += 1
                end
                if found_a_candidate
                    PEAKF = filtered[best_searchback_index]
                    PEAKI = integrated[best_searchback_index]
                    signal_peak_weight = 0.25
                    signal_peak_found = true
                    peak_index = best_searchback_index
                    do_searchback = false
                    break
                end
            end

            # The thresholds do not change while searchback is active. If this pass found
            # no candidate, the next pass only needs to inspect samples added since now.
            signal_peak_found || (searchback_start_index = index)
        elseif filtered[index] > filtered[index + 1]
            if filtered[index] > filtered[index - 1]
                PEAKF = filtered[index]
                PEAKI = integrated[index]
                if PEAKF > threshold_f1 && PEAKI > threshold_i1
                    # signal peak candidate; s_f and s_i are updated after the T wave check
                    signal_peak_weight = 0.125
                    signal_peak_found = true
                    peak_index = index
                else
                    noise_peak_found = true
                end
            end
            index += 1
        end
        if signal_peak_found && num_peaks_found > 0
            RR = peak_index - previous_peak_index

            # t-wave identification
            if RR < t_wave_samples
                reverse_index = peak_index
                max_slope_in_this_peak = -1
                while reverse_index > 1
                    amplitude_here = filtered[reverse_index]
                    amplitude_before = filtered[reverse_index - 1]
                    if amplitude_before > amplitude_here
                        break
                    end
                    slope = amplitude_here - amplitude_before
                    if slope > max_slope_in_this_peak
                        max_slope_in_this_peak = slope
                    end
                    reverse_index -= 1
                end

                reverse_index = previous_peak_index
                max_slope_in_previous_peak = -1
                while reverse_index > 1
                    amplitude_here = filtered[reverse_index]
                    amplitude_before = filtered[reverse_index - 1]
                    if amplitude_before > amplitude_here
                        break
                    end
                    slope = amplitude_here - amplitude_before
                    if (slope > max_slope_in_previous_peak)
                        max_slope_in_previous_peak = slope
                    end
                    reverse_index -= 1
                end

                if max_slope_in_this_peak < max_slope_in_previous_peak / 2.0
                    signal_peak_found = false
                    noise_peak_found = true
                end
            end
        end

        if signal_peak_found
            num_peaks_found += 1
            beat_mask[peak_index] = true

            s_f = signal_peak_weight * PEAKF + (1 - signal_peak_weight) * s_f
            s_i = signal_peak_weight * PEAKI + (1 - signal_peak_weight) * s_i

            threshold_i1 = n_i + 0.25 * (s_i - n_i)
            threshold_f1 = n_f + 0.25 * (s_f - n_f)

            if num_peaks_found > 1
                rr_intervals[num_peaks_found] = peak_index - previous_peak_index

                # learning phase 2
                if num_peaks_found == 2
                    RR_low_limit = 0.92 * rr_intervals[num_peaks_found]
                    RR_high_limit = 1.16 * rr_intervals[num_peaks_found]
                end

                # RR average 1 / RR average 2
                RR_sum = 0
                RR_count = 0
                irregular = false
                for i = num_peaks_found:-1:2  # RR intervals are stored from index 2
                    RR_n = rr_intervals[i]
                    if RR_low_limit < RR_n && RR_n < RR_high_limit
                        RR_sum += RR_n
                        RR_count += 1
                        if RR_count >= 8
                            break
                        end
                    else
                        irregular = true
                    end
                end

                RR_average = RR_sum / RR_count
                RR_low_limit = 0.92 * RR_average
                RR_high_limit = 1.16 * RR_average
                RR_missed_limit = 1.66 * RR_average

                if irregular
                    threshold_f1 /= 2
                    threshold_i1 /= 2
                end
            end

            do_searchback = true
            previous_peak_index = peak_index
            searchback_start_index = peak_index + refractory_samples
            index = peak_index + refractory_samples

        elseif noise_peak_found
            n_i = 0.125 * PEAKI + 0.875 * n_i
            n_f = 0.125 * PEAKF + 0.875 * n_f
            threshold_i1 = n_i + 0.25 * (s_i - n_i)
            threshold_f1 = n_f + 0.25 * (s_f - n_f)
        end
        index += 1
    end
    findall(beat_mask) .+ skipped  # add back the skipped flat samples
end

end
