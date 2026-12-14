# Changelog

## [UNRELEASED] · YYYY-MM-DD
### 🌀 Changed
- Require Julia 1.10 and DSP 0.8 ([#5](https://github.com/cbrnr/HeartBeats.jl/pull/5) by [Mateusz Baran](https://github.com/mateuszbaran)).

### 🔧 Fixed
- Fix a `BoundsError` in the T-wave check when a beat's upslope extends to the first sample ([#5](https://github.com/cbrnr/HeartBeats.jl/pull/5) by [Mateusz Baran](https://github.com/mateuszbaran)).
- Fix errors with a non-integer sampling frequency and with signals shorter than two seconds, and a one-sample shift of the integrated signal for signals with an odd number of samples ([#7](https://github.com/cbrnr/HeartBeats.jl/pull/7) by [Clemens Brunner](https://github.com/cbrnr)).
- Fix zeroing the signal before its first zero crossing, which never took effect and threw a `MethodError` if the first two seconds had no zero crossing ([#8](https://github.com/cbrnr/HeartBeats.jl/pull/8) by [Clemens Brunner](https://github.com/cbrnr)).
- Fix a `BoundsError` for short signals with a very high heart rate ([#9](https://github.com/cbrnr/HeartBeats.jl/pull/9) by [Clemens Brunner](https://github.com/cbrnr)).

## [0.1.1] · 2024-09-09
### 🔧 Fixed
- Fix an off-by-one index error in the searchback ([#4](https://github.com/cbrnr/HeartBeats.jl/pull/4) by [Oliver Lindemann](https://github.com/lindemann09)).

## [0.1.0] · 2022-02-26
### ✨ Added
- Initial release (by [Clemens Brunner](https://github.com/cbrnr)).
