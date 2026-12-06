# Vibration Trend Classification and Onset Estimation

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/fffffkot-alt/vibration-20261206/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/fffffkot-alt/vibration-20261206/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

An original entry in make.fun's
**u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08**
competition: read an irregularly sampled vibration series, identify its
underlying trend, and estimate the start of any lasting or temporary
change.

## The program

`main.py` (Python 3.13, standard library only, deterministic) reads one
JSON line per `.in` file in `MAKEFUN_INPUT_DIR` (default `/input`) and
writes one JSON line per matching `.out` file in `MAKEFUN_OUTPUT_DIR`
(default `/output`).

Input: `{"timestamps": [...], "values": [...]}` — 4 to 30000 readings,
times strictly increasing elapsed days in [0, 3650], values positive.

Output: `{"label": ..., "onset_time": ...}` with one of
`sustained_rise`, `step_stable`, `spike_recovery`, `no_change`,
`insufficient_data`; `onset_time` is a number for a change and `null`
otherwise.

## Method

1. Drop low inactive-floor readings (below 10% of the 90th percentile
   of values); isolated low glitches go with them. What remains is the
   active series.
2. Rules A/B: fewer than 15 active readings, or an active span under
   14 days, is `insufficient_data`.
3. Changepoint scan in log space. A sliding pre-window (last 25 active
   readings) gives a baseline median and quartiles; a candidate onset
   fires when the next 6 readings sit clearly above the pre-window's
   75th percentile, with the threshold adapting to the pre-window's IQR
   (so a bimodal recurring-level baseline needs a genuinely larger
   departure), and the elevation persists into the following window
   (unless the immediate window is a very strong peak, which a
   fast-recovering spike may be). A candidate is rejected when the next
   readings keep returning to the old level (a recurring operating
   level, not a shift).
4. Onset is refined to the first reading that itself rises above the
   local baseline (median of the 10 readings before the trigger) with
   the following readings staying above it, searching back at most
   10 days; the reported onset is the midpoint of the two readings
   bracketing the departure, so an onset inside a sampling gap is the
   gap midpoint.
5. Shape of the post-onset series decides the label: a peak (rolling
   5-reading median) that falls back well below its height is a
   `spike_recovery`; a series still rising through its last quarter is
   a `sustained_rise`; otherwise it is a `step_stable` plateau.
6. Rule C: if no confirmed change exists and only 2–5 elevated
   readings trail at the very end (under 7 days from the departure
   midpoint to the last reading), that is `insufficient_data`, not a
   change. Anything else judgeable with no departure is `no_change`.

## Practice score

8/8 public dev examples pass under the kit's checker (two onsets match
the reference exactly). See the kit's `examples/` for the cases.

## Run it

```sh
mkdir -p /tmp/vib-in /tmp/vib-out
cp <case>.in /tmp/vib-in/
MAKEFUN_INPUT_DIR=/tmp/vib-in MAKEFUN_OUTPUT_DIR=/tmp/vib-out python3 main.py
cat /tmp/vib-out/<case>.out
```
