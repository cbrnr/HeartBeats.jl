# Changelog

## [UNRELEASED] · YYYY-MM-DD
### 🌀 Changed
- Require Julia 1.10 and DSP 0.8 ([#5](https://github.com/cbrnr/HeartBeats.jl/pull/5) by [Mateusz Baran](https://github.com/mateuszbaran)).
- Throw an `ArgumentError` for sampling frequencies of 60 Hz or lower, for NaN or Inf values and for flat signals ([#11](https://github.com/cbrnr/HeartBeats.jl/pull/11) by [Clemens Brunner](https://github.com/cbrnr)).
- Speed up detection in long stretches of unusable ECG ([#11](https://github.com/cbrnr/HeartBeats.jl/pull/11) by [Clemens Brunner](https://github.com/cbrnr)).

### 🔧 Fixed
- Fix a `BoundsError` in the T-wave check when a beat's upslope extends to the first sample ([#5](https://github.com/cbrnr/HeartBeats.jl/pull/5) by [Mateusz Baran](https://github.com/mateuszbaran)).
- Fix errors with a non-integer sampling frequency and with signals shorter than two seconds, and a one-sample shift of the integrated signal for signals with an odd number of samples ([#7](https://github.com/cbrnr/HeartBeats.jl/pull/7) by [Clemens Brunner](https://github.com/cbrnr)).
- Fix a `BoundsError` for short signals with a very high heart rate ([#9](https://github.com/cbrnr/HeartBeats.jl/pull/9) by [Clemens Brunner](https://github.com/cbrnr)).
- Skip flat data at the beginning of a signal so that it doesn't distort the detection thresholds ([#11](https://github.com/cbrnr/HeartBeats.jl/pull/11) by [Clemens Brunner](https://github.com/cbrnr)).
- Update the signal peak estimates only for beats that pass the T-wave check, and with the amplitude of the peak found by a searchback ([#11](https://github.com/cbrnr/HeartBeats.jl/pull/11) by [Clemens Brunner](https://github.com/cbrnr)).
- Fix treating the heart rhythm as irregular, and halving the detection thresholds, until eight regular RR intervals have been found ([#11](https://github.com/cbrnr/HeartBeats.jl/pull/11) by [Clemens Brunner](https://github.com/cbrnr)).

## [0.1.1] · 2024-09-09
### 🔧 Fixed
- Fix an off-by-one index error in the searchback ([#4](https://github.com/cbrnr/HeartBeats.jl/pull/4) by [Oliver Lindemann](https://github.com/lindemann09)).

## [0.1.0] · 2022-02-26
### ✨ Added
- Initial release (by [Clemens Brunner](https://github.com/cbrnr)).
