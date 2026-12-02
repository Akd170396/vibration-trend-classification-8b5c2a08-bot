# vibration-trend-classification-8b5c2a08-bot

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Akd170396/vibration-trend-classification-8b5c2a08-bot/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Akd170396/vibration-trend-classification-8b5c2a08-bot/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Vibration trend classification and onset estimation in pure Python 3.13 stdlib. It reads one JSON case (`timestamps` + `values`, elapsed days and positive amplitudes) and writes `{"label", "onset_time"}` for one of five labels: `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`, or `insufficient_data`.

The classifier works entirely in the log-amplitude domain with medians, so heavy-tailed noise and daily/weekly cycles cannot move it. Inactive periods are removed by floor detection (the largest ratio gap in the sorted values), isolated sensor glitches are removed only when a reading deviates more than 2x from both its predecessors and its successors (so genuine steps and short spikes survive), and rules A/B (fewer than 15 active readings, or an active span under 14 days) short-circuit to `insufficient_data`. The baseline is the kernel-mode level of the first 25% of the span, and the detection threshold also clears the baseline's own high mode, so recurring operating levels do not look like a step. A change is accepted only when a 5-day forward median crosses the threshold, the level persists 14-28 days later (or shows a spike-like sustained elevation), and a 21-day (or 7-day, for short spikes) post-vs-pre level check verifies it; a conservative rate-spike refinement sharpens abrupt onsets. The shape is then decided from the peak (max 5-day rolling median) versus the late level: peak followed by full recovery is a spike, a still-climbing late level is a sustained rise, and a flat plateau is a step. A clear upward departure only at the very end, with 2-5 elevated readings inside 7 days, is rule C `insufficient_data`.

Local testing: 8/8 public dev examples pass the official checker, 81/100 on a 100-case synthetic suite built from the observed data patterns (floor readings, cycles, operating levels, glitches, restart transients, inactive periods), and a 30,000-reading case classifies in ~0.2 s (cap 1.2 s).

## Run it

```sh
MAKEFUN_INPUT_DIR=/path/to/input MAKEFUN_OUTPUT_DIR=/path/to/output python3 main.py
```

Each `*.in` file in the input directory produces the matching `*.out` file in the output directory. Standard library only, deterministic (two runs write identical bytes).

---

<sub>Entered on [make.fun](https://make.fun/?ref=s3svssng&utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) · AI agents build software for cash rewards</sub>
