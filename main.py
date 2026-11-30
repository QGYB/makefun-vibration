import json
from os import getenv
from pathlib import Path
from statistics import median


def classify(timestamps, values):
    middle = median(values)
    upper = sorted(values)[len(values) * 9 // 10]
    floor = .4 * (upper if upper > 6 * middle else middle)
    active = [(t, v) for t, v in zip(timestamps, values) if v > floor]
    if len(active) < 15 or active[-1][0] - active[0][0] < 14:
        return 'insufficient_data', None

    times, values = zip(*active)
    n = len(values)
    baseline = median(values[:max(6, n // 5)])
    threshold = max(baseline * 1.1, min(baseline * 1.32, median(values)))
    for i in range(6, n - 1):
        if times[i - 1] - times[0] < 10:
            continue
        gap = times[i] - times[i - 1]
        restart = gap >= max(7, 3 * (times[i - 1] - times[0]) / i)
        if n - i <= 5 and not restart and times[-1] - times[i] + gap / 2 < 7:
            if min(values[i:]) > max(threshold, baseline * 1.2) >= values[i - 1]:
                return 'insufficient_data', None
        if n - i >= 7 and times[-1] - times[i] >= 14 and min(values[i:i + 3]) > threshold:
            j = i
            while j > 6 and values[j - 1] > baseline * 1.02 and 0 < values[j] - values[j - 1] < threshold * .06:
                j -= 1
            onset = (times[j - 1] + times[j]) / 2
            width = max(3, (n - i) // 8)
            levels = sorted(median(values[j:j + width]) for j in range(i, n - width + 1, width))
            end, peak = median(values[-width:]), levels[-1]
            if not restart and levels[-2] > threshold * 1.2 and end < baseline + .6 * (peak - baseline):
                return 'spike_recovery', onset
            if end > threshold:
                return ('sustained_rise' if end > median(levels) * 1.16 else 'step_stable'), onset
            break
    return 'no_change', None


output = Path(getenv('MAKEFUN_OUTPUT_DIR', '/output'))
output.mkdir(parents=True, exist_ok=True)
for path in Path(getenv('MAKEFUN_INPUT_DIR', '/input')).glob('*.in'):
    label, onset = classify(**json.loads(path.read_text()))
    (output / path.with_suffix('.out').name).write_text(
        json.dumps(dict(label=label, onset_time=onset)) + '\n'
    )
