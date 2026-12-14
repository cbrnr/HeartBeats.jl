## [UNRELEASED] - YYYY-MM-DD
### Fixed
- Fix off-by-one index error in the T-wave slope check (`reverse_index` could reach 0 when a beat's upslope extends to the first sample) ([#5](https://github.com/cbrnr/HeartBeats.jl/pull/5) by [Mateusz Baran](https://github.com/mateuszbaran))
- Fix errors with a non-integer sampling frequency and with signals shorter than two seconds; also fix the centered crop of the integrated signal, which was one sample short and shifted by one sample for signals with an odd number of samples ([#7](https://github.com/cbrnr/HeartBeats.jl/pull/7) by [Clemens Brunner](https://github.com/cbrnr))

### Changed
- Require DSP 0.8 (the sampling frequency is now passed to `digitalfilter` instead of `Bandpass`) ([#5](https://github.com/cbrnr/HeartBeats.jl/pull/5) by [Mateusz Baran](https://github.com/mateuszbaran))

## [0.1.1] - 2024-09-09
### Fixed
- Fix off-by-one index error in `searchback_index` ([#4](https://github.com/cbrnr/HeartBeats.jl/pull/4) by [Oliver Lindemann](https://github.com/lindemann09))

## [0.1.0] - 2022-02-26
### Added
- Initial release (by [Clemens Brunner](https://github.com/cbrnr))
