"""The time structure and the counting model of the NeXus event output (sb_lokioutput_writenexus): pure numpy.

TIME STRUCTURE
The McStas source (ESS_butterfly) simulates ONE pulse, with time-averaged weights: the rays carry the intensity of a
whole second (14 pulses at 14 Hz) in n/s, all attributed to that one simulated pulse. The detection time t of the
Geant4 analysis (and the time of a McStas monitor) is measured from the start of that pulse: it includes the emission
time within the ~2.86 ms pulse and the flight time. A measurement of T seconds is made of
  N = round(14 * T) pulses (at least 1), period exactly 1/14 s, event_time_zero(k) = start + round(k * 1e9 / 14) ns.
Each output neutron is emitted in a pulse k drawn uniformly from 0..N-1; its absolute time is event_time_zero(k) + t,
so it is detected in the last pulse j whose event_time_zero is not later (j = k + floor(t / period) up to the
nanosecond rounding of the pulse times), with event_time_offset = event_time_zero(k) + t - event_time_zero(j) in
[0, period): neutrons slower than one period end up in a later frame, as in reality (frame overlap).
Beyond the last pulse (j >= N) the pulses wrap around cyclically (j -> j - N, same event_time_offset): the run is a
window of a steady pulsed source, so the neutrons of the pulses before the start that arrive in the first frames
replace exactly those lost after the end. No count is lost, and the expected number of events per pulse is the same
for every pulse (the expected total is sum(rate) * T, spread evenly over the N pulses).
Note: N = round(14 T) pulses last N / 14 s; the expected counts use T itself (they differ for T not a multiple of
1/14 s by at most half a pulse).

COUNTING MODEL (weighted simulation events -> unit events as in a measurement)
- poisson: a detection event of weight w (n/s) gives k ~ Poisson(w * T) neutrons (k = 0: dropped); the k copies have
  the same pixel and time in the pulse, each with its own emission pulse. Events with w * T > 1 give correlated
  duplicates (the same pixel and time): the statistical errors of the reduced data are then underestimated (warning
  when their share of the expected counts is not negligible).
- unit: for deweighted input where every event has the same weight 1 / T_sim: each detection event is exactly one
  neutron; w * T must be 1 within a relative tolerance (T defaults to 1 / w), otherwise an error.
Monitors (McStas 1D time histograms, n/s per bin): counts per bin ~ Poisson(rate * T * efficiency), times uniform in
the bin, then the same pulse scheme.
"""
import dataclasses
import re

import numpy as np

PULSE_FREQUENCY_HZ = 14.0
NS_PER_S = 1_000_000_000
PERIOD_NS = NS_PER_S / PULSE_FREQUENCY_HZ  # 71428571.43 ns (the pulse times are rounded to ns)
DUPLICATE_WARNING_FRACTION = 0.01  # warn when this fraction of the expected counts comes from events with w*T > 1


def number_of_pulses(measurement_time_s):
    """N = round(14 T), at least 1."""
    if not measurement_time_s > 0:
        raise ValueError(f'the measurement time must be positive, not {measurement_time_s}')
    return max(1, int(round(PULSE_FREQUENCY_HZ * measurement_time_s)))


def pulse_times_ns(n_pulses):
    """event_time_zero of the pulses relative to the run start [ns] (int64): round(k * 1e9 / 14)."""
    k = np.arange(n_pulses + 1, dtype=np.int64)  # one more: the end of the last pulse
    return (k * NS_PER_S + 7) // 14  # = round(k * 1e9 / 14) (exact integer arithmetic)


def assign_pulses(time_ns, emission_pulse, n_pulses):
    """Detection pulse j and event_time_offset [ns] of neutrons emitted in pulses `emission_pulse` and detected at
    `time_ns` after the start of their pulse (int64 arrays). Returns (j, offset_ns, wrapped): j in 0..N-1 (cyclic wrap
    beyond the last pulse), offset in [0, period), wrapped: the number of events that wrapped around."""
    time_ns = np.asarray(time_ns, dtype=np.int64)
    if time_ns.size and time_ns.min() < 0:
        raise ValueError(f'negative detection times ({time_ns.min()} ns): the times must be from the pulse start')
    k = np.asarray(emission_pulse, dtype=np.int64)
    absolute = (k * NS_PER_S + 7) // 14 + time_ns  # event_time_zero(k) + t
    # the last pulse not later than the absolute time; also beyond the run: the pulse times continue
    frames = absolute // NS_PER_S * 14  # whole seconds = 14 pulses (the pulse times repeat every second)
    rest = absolute - absolute // NS_PER_S * NS_PER_S
    second = pulse_times_ns(14)  # 0..14 pulse times in a second (second[14] = 1e9)
    j_in_second = np.searchsorted(second, rest, side='right') - 1
    j = frames + j_in_second
    offset = rest - second[j_in_second]
    wrapped = int(np.count_nonzero(j >= n_pulses))
    j = j % n_pulses
    return j, offset, wrapped


@dataclasses.dataclass
class EventData:
    """The content of an NXevent_data group: events grouped by pulse (sorted by pulse, then time offset)."""
    event_id: np.ndarray            # (events,)
    event_time_offset: np.ndarray   # (events,) ns
    event_time_zero: np.ndarray     # (pulses,) ns since the run start (add the start time for the file)
    event_index: np.ndarray         # (pulses,) index of the first event of each pulse


def group_by_pulse(pulse, offset_ns, event_id, n_pulses, all_pulses=False):
    """Sort events by pulse (then time offset) and make the NXevent_data arrays. all_pulses: every pulse has an entry
    (also pulses without events), else only the pulses with events (as the ESS file writer)."""
    pulse = np.asarray(pulse, dtype=np.int64)
    offset_ns = np.asarray(offset_ns, dtype=np.int64)
    order = np.lexsort((offset_ns, pulse))
    pulse, offset_ns, event_id = pulse[order], offset_ns[order], np.asarray(event_id)[order]
    pulses = np.arange(n_pulses, dtype=np.int64) if all_pulses else np.unique(pulse)
    index = np.searchsorted(pulse, pulses, side='left').astype(np.int64)
    return EventData(event_id=event_id, event_time_offset=offset_ns,
                     event_time_zero=pulse_times_ns(n_pulses)[pulses], event_index=index)


@dataclasses.dataclass
class CountingResult:
    multiplicity: np.ndarray        # (detection events,) neutrons in the output per detection event
    expected: float                 # sum(w) * T
    drawn: int                      # sum(multiplicity)
    fraction_events_above_one: float    # share of detection events with w * T > 1
    fraction_counts_above_one: float    # share of the expected counts from those events
    notes: list


def poisson_counts(weights, measurement_time_s, rng):
    """k ~ Poisson(w * T) per detection event."""
    weights = np.asarray(weights, dtype=np.float64)
    if weights.size and weights.min() < 0:
        raise ValueError('negative weights')
    mean = weights * measurement_time_s
    k = rng.poisson(mean)
    expected = float(mean.sum())
    above = mean > 1.0
    notes = []
    fraction_counts = float(mean[above].sum() / expected) if expected > 0 else 0.0
    if fraction_counts > DUPLICATE_WARNING_FRACTION:
        notes.append(f'WARNING: {100 * fraction_counts:.3g}% of the expected counts come from detection events with '
                     f'w*T > 1 (up to {mean.max():.3g}): they give correlated duplicates (same pixel and time), so the '
                     'statistical errors of the reduced data are underestimated; simulate more events or a shorter T')
    return CountingResult(multiplicity=k, expected=expected, drawn=int(k.sum()),
                          fraction_events_above_one=float(above.mean()) if weights.size else 0.0,
                          fraction_counts_above_one=fraction_counts, notes=notes)


def unit_time(weights):
    """The measurement time of deweighted input: 1 / the common weight."""
    weights = np.asarray(weights, dtype=np.float64)
    if not weights.size:
        raise ValueError('no detection events: give the measurement time')
    if weights.min() <= 0:
        raise ValueError('unit counting: zero or negative weights')
    return 1.0 / float(np.median(weights))


def unit_counts(weights, measurement_time_s, tolerance=1e-6):
    """Each detection event is one neutron: w * T must be 1 within the relative tolerance."""
    weights = np.asarray(weights, dtype=np.float64)
    mean = weights * measurement_time_s
    if mean.size:
        deviation = float(np.abs(mean - 1.0).max())
        if deviation > tolerance:
            raise ValueError(f'unit counting needs w*T = 1 for every event (deweighted input, T = 1/w), but w*T is '
                             f'{mean.min():.6g}..{mean.max():.6g} (T = {measurement_time_s:g} s; weights '
                             f'{weights.min():.6g}..{weights.max():.6g} n/s): use --counting poisson for weighted input, '
                             'or the measurement time of the deweighting')
    return CountingResult(multiplicity=np.ones(mean.size, dtype=np.int64), expected=float(mean.sum()),
                          drawn=int(mean.size), fraction_events_above_one=0.0, fraction_counts_above_one=0.0, notes=[])


def events_from_detections(pixel_id, time_ms, multiplicity, n_pulses, rng):
    """Unit events of the detection events (each repeated multiplicity times, each copy its own random emission pulse):
    (pixel ids, detection pulse, event_time_offset ns, wrapped)."""
    multiplicity = np.asarray(multiplicity, dtype=np.int64)
    ids = np.repeat(np.asarray(pixel_id), multiplicity)
    time_ns = np.repeat(np.rint(np.asarray(time_ms, dtype=np.float64) * 1e6).astype(np.int64), multiplicity)
    emission = rng.integers(0, n_pulses, size=ids.size)
    pulse, offset, wrapped = assign_pulses(time_ns, emission, n_pulses)
    return ids, pulse, offset, wrapped


# ---------------------------------------------------------------- McStas monitor spectra

_TIME_UNITS = {'s': 1.0, 'sec': 1.0, 'ms': 1e-3, 'us': 1e-6, 'mus': 1e-6, 'µs': 1e-6, 'microseconds': 1e-6,
               'ns': 1e-9}


@dataclasses.dataclass
class MonitorSpectrum:
    edges_s: np.ndarray     # (bins + 1,) time bin edges [s] from the pulse start
    rate: np.ndarray        # (bins,) n/s per bin
    path: str
    header: dict            # the '# key: value' lines of the file
    time_unit: str

    @property
    def total_rate(self):
        return float(self.rate.sum())


def _unit_from_label(label):
    match = re.search(r'\[\s*([^\]]+?)\s*\]', label or '')
    if match and match.group(1).lower() in _TIME_UNITS:
        return match.group(1).lower()
    return None


def read_mcstas_1d(path, time_unit=None):
    """A McStas 1D monitor file (Monitor_nD / TOF_monitor text output): '#' header lines, then the columns x, I, I_err,
    N (x: the bin centres). The time unit: time_unit, else the unit in [] of the xlabel (or xvar/xunit), else seconds
    if all centres are below 1 (else an error). The bin edges: xlimits of the header if it is there (equal bins), else
    from the centres (midpoints; the outer edges half a bin out)."""
    header = {}
    rows = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith('#'):
                key, sep, value = line[1:].partition(':')
                if sep:
                    header[key.strip().lower()] = value.strip()
                continue
            try:
                rows.append([float(x) for x in line.split()])
            except ValueError:
                raise ValueError(f'{path}: not a McStas 1D data line: {line[:80]}') from None
    if not rows:
        raise ValueError(f'{path}: no data lines')
    width = min(len(r) for r in rows)
    if width < 2:
        raise ValueError(f'{path}: need at least the columns x and I')
    data = np.array([r[:width] for r in rows], dtype=np.float64)
    if 'array_2d' in header.get('type', ''):
        raise ValueError(f'{path}: a 2D McStas monitor (type {header["type"]}): give a 1D time histogram')
    centres, rate = data[:, 0], data[:, 1]
    unit = (time_unit or _unit_from_label(header.get('xlabel')) or _unit_from_label(header.get('xunit'))
            or _unit_from_label(header.get('xvar')))
    if unit is None:
        if centres.max() < 1.0:
            unit = 's'
        else:
            raise ValueError(f'{path}: the time unit is not in the header (xlabel "{header.get("xlabel")}"): give it '
                             '(e.g. --monitor-time-unit us)')
    if unit not in _TIME_UNITS:
        raise ValueError(f'{path}: unknown time unit "{unit}" (one of {", ".join(_TIME_UNITS)})')
    scale = _TIME_UNITS[unit]
    if 'xlimits' in header and len(header['xlimits'].split()) >= 2:
        lo, hi = (float(x) for x in header['xlimits'].split()[:2])
        edges = np.linspace(lo, hi, centres.size + 1)
        if not np.allclose(0.5 * (edges[1:] + edges[:-1]), centres, rtol=1e-6, atol=1e-9 * max(abs(hi), 1.0) + 1e-12):
            raise ValueError(f'{path}: the x column does not fit the xlimits {lo:g} {hi:g} with {centres.size} bins')
    elif centres.size == 1:
        raise ValueError(f'{path}: one bin and no xlimits: the bin width is unknown')
    else:
        mid = 0.5 * (centres[1:] + centres[:-1])
        edges = np.concatenate([[centres[0] - (mid[0] - centres[0])], mid, [centres[-1] + (centres[-1] - mid[-1])]])
    if np.any(np.diff(edges) <= 0):
        raise ValueError(f'{path}: the time bins are not increasing')
    if np.any(rate < 0):
        raise ValueError(f'{path}: negative intensities')
    edges_s = edges * scale
    if edges_s[0] < 0:
        raise ValueError(f'{path}: negative times ({edges_s[0]:g} s): the times must be from the pulse start')
    return MonitorSpectrum(edges_s=edges_s, rate=rate, path=str(path), header=header, time_unit=unit)


def monitor_detections(spectrum, measurement_time_s, efficiency, rng):
    """Unit monitor events of a spectrum: counts per bin ~ Poisson(rate * T * efficiency), times uniform in the bin.
    Returns (times [ms], expected counts)."""
    mean = spectrum.rate * measurement_time_s * efficiency
    counts = rng.poisson(mean)
    lo = np.repeat(spectrum.edges_s[:-1], counts)
    width = np.repeat(np.diff(spectrum.edges_s), counts)
    times_s = lo + rng.random(lo.size) * width
    return times_s * 1e3, float(mean.sum())
