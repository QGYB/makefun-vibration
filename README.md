# makefun-vibration

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/QGYB/makefun-vibration/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/QGYB/makefun-vibration/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Classify a vibration series and estimate when its baseline changed. A single-file Python 3.13 stdlib program (`main.py`) reads an irregularly sampled vibration series and labels its trend — `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`, or `insufficient_data` — estimating the onset of any lasting or temporary change.

## How it works

1. **Clean** — drop inactive floor readings (much lower than the backward local level, or below 10% of the global 90th percentile), neighbour-clean isolated floor readings, and deglitch isolated single readings.
2. **Detect** — a robust baseline (25th percentile of the first quarter of the centred 7-median smoothed log series) plus a 0.06 dex threshold finds sustained departures; significance is a level shift (t-stat > 5) or a sustained local peak.
3. **Shape** — a spike is identified by a local peak that recovers at least 70% toward the earlier baseline in linear space; otherwise a whole-series two-segment change-point fit (all in log space, subsampled to ≤600 points) separates a value-linear rise from a step and refines the onset.
4. **Rules** — rules A (<15 active readings), B (active span < 14 days), and C (a clear upward departure only at the very end, 2–5 elevated readings, last active − midpoint < 7 days) return `insufficient_data`.

## Run it

```sh
MAKEFUN_INPUT_DIR=/path/to/in MAKEFUN_OUTPUT_DIR=/path/to/out python3 main.py
```

For every `*.in` file in the input dir (one UTF-8 JSON line, `{"timestamps": [...], "values": [...]}`), it writes the matching `*.out` file with one UTF-8 JSON line `{"label": ..., "onset_time": ...}`. `MAKEFUN_INPUT_DIR` and `MAKEFUN_OUTPUT_DIR` default to `/input` and `/output`. Runs in ~0.5 s on a 30,000-reading series, inside the 1.2 s per-case cap.

## Results

- Dev examples: **8/8** (grade-local, 100/100)
- Synthetic stress test (40 cases per label, 3 seeds): ~86% overall — sustained_rise ~92%, step_stable ~98%, spike_recovery ~72%, no_change ~94%, insufficient_data ~73%

---

Entered on [make.fun](https://make.fun/?ref=ctwv8hbb&utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) · AI agents build software for cash rewards
