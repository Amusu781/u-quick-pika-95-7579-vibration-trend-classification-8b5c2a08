# Vibration Trend Classification and Onset Estimation

[![make.fun](https://img.shields.io/badge/make.fun-bounty-blue)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Python 3.13](https://img.shields.io/badge/python-3.13-blue)](https://www.python.org/)

Entry for the make.fun bounty
[Vibration Trend Classification and Onset Estimation](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08).

`main.py` (Python 3.13, standard library only) reads one JSON line per `.in`
file from `MAKEFUN_INPUT_DIR` (default `/input`) and writes one JSON line
`{"label": ..., "onset_time": ...}` per matching `.out` file to
`MAKEFUN_OUTPUT_DIR` (default `/output`).

## Method

- Work in `log10(value)`.
- Mask low floor readings logged during inactive periods (value below 0.15
  and below 0.45x the median of the upper half of values).
- Smooth with a rolling median (window 7) so isolated glitches and brief
  restart transients do not drive the result.
- Rules A/B: fewer than 15 active readings, or an active span under 14 days,
  is `insufficient_data`.
- Bin the active readings into at most 400 equal-count bins and search the
  best 1-split and 2-split piecewise-median models (sum of absolute
  deviations, with a per-split penalty).
- A level shift counts only if it is at least 0.07 dex and at least 4x a
  robust (MAD-based) standard error of the difference of segment medians.
- Classify from segment levels: a late segment that keeps rising is
  `sustained_rise`; a persistent higher plateau is `step_stable`; a middle
  segment well above both ends with the end returned toward the start is
  `spike_recovery`.
- Onset is the midpoint of the active readings bracketing the change.
- A confirmed change needs at least 6 readings before onset spanning 10 days
  and at least 7 at/after onset spanning 14 days, otherwise
  `insufficient_data`; a clear upward departure only in the last 2-5 readings
  with under 7 days to the end is also `insufficient_data` (rule C).
- Fully deterministic: no randomness, no wall-clock use.

## License

MIT — see `LICENSE`.
