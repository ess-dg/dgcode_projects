"""NeXus event output of a LOKI simulation, for the ESS scipp reduction (esssans: ess.loki.LokiWorkflow).

  sb_lokioutput_writenexus DETECTION [DETECTION ...] --template TEMPLATE.hdf -o OUT.hdf -T SECONDS [options]

Writes a NeXus event file that esssans reduces like measured LoKI data: the simulated detection events of the Geant4
analysis (sb_loki_ana: detectionEvents.mcpl, one particle per detection, ekin = pixel id, time [ms] from the start of
the simulated pulse, weight = rate [n/s]) as unit events of a measurement of T seconds at 14 Hz, and the beam monitors
beam_monitor_m1 (incident) and beam_monitor_m3 (transmission) from McStas 1D time histograms.

DETECTION: detection files (detectionEvents.mcpl[.gz]) or directories that hold one (simanachain output directories:
their runana/). Several inputs (e.g. the jobs of one cluster run, each a part of the same McStas files, or the
frontmid and the rear McStas outputs) are added up: their weights are rates of the same measurement. Independent
repetitions of a whole simulation must be averaged instead: --scale 1/repetitions. They must have the same geometry
(recorded in their headers: bank calibration, detector carriage, pixels per straw = 512 for the LoKI files).
Weights: in n/s when MCPLGen divided them by the McStas initial_ray_count (simple-build-dgcode >= 2.1.0, recorded in
the header), divided here otherwise (older runs, with the initial_ray_count of the header).

TEMPLATE (--template): by default a measured LoKI NeXus file, or a stripped copy of one (its events are not used): the
output has its structure, attributes and static data (geometry, pixel offsets, pixel shapes, transformations, other
components), with:
- every NXevent_data replaced: the banks loki_detector_<b>/detector_events with the simulated events (banks without
  events: valid empty event data), beam_monitor_m1/m3 monitor_events from --monitor spectra, all other event data
  empty; dtypes and attributes as in the template;
- every NXlog reduced to one entry at the run start (the reduction rejects time-dependent transformations): the value
  the log had at the start of the template run (its last entry not later than the template's start_time, else its
  first entry); alarm/connection/cue series emptied; min/max/average = that value. Empty NXlogs of transformations
  (e.g. detector_carriage/transformations/motion of the measured files) get the value of the `value` log of their
  positioner. The detector carriage (its NXlogs) is set to the detector_carriage_mm of the simulation (recorded in the
  detection files, or --detector-carriage without them), so that the file has the simulated rear bank position;
- the source at --source-distance (default 23.5 m, the McStas model) upstream of the sample (the measured files have
  the source at the origin), the sample at the origin (the McStas sample = the origin of the simulation);
- the monitors with spectra at --monitor-z (else the template position);
- /entry/start_time, end_time and title of the simulated run; NXuser groups dropped (--keep-users keeps them);
- /entry/simulation (NXcollection): the provenance (inputs, settings, seeds, counting mode, totals, geometry check).
With --pixel-positions simulation, the pixel offsets of the banks are replaced by the pixel centres of the simulated
geometry (through the template's transformation chains); by default the template positions are kept (as for measured
data). The geometry check (sb_lokioutput_nexusgeometry, run here unless --no-geometry-check) prints the offsets between
the pixel positions of the output file and the simulated geometry.
Without a template (--no-template): a minimal NeXus file (entry, instrument, source, sample, the 9 banks with the pixel
centres of the simulated geometry and cylindrical pixel shapes, the monitors at --monitor-z).

Time structure and counting model (--counting poisson|unit, --seed): see LokiOutput/python/NexusEvents.py.
Monitors: --monitor m1 FILE --monitor-z m1 -8.4 --monitor-efficiency m1 1e-5 (McStas 1D text output: '#' header, columns
t, I, I_err, N; I in n/s per bin; t in the unit of the xlabel, or --monitor-time-unit). The efficiency is the fraction of
the beam the monitor counts (default 1e-5: real beam monitors count a small fraction, and a McStas incident beam of
~4e10 n/s would otherwise give ~4e5 monitor events per second; only ratios matter for the reduction, but the counts
stay realistic and the file small; a WARNING above 5e7 events of a monitor).
"""
import datetime
import glob
import os
import re
import sys

import h5py
import numpy as np

import LokiOutput.NexusEvents as NE
import LokiOutput.NexusGeometry as NG
import LokiOutput.EmptyCarriageLogFix as EmptyCarriageLogFix

NUMBER_OF_BANKS = 9
MONITORS = [f'beam_monitor_m{i}' for i in range(5)]
DEFAULT_SOURCE_DISTANCE_M = 23.5
DEFAULT_MONITOR_EFFICIENCY = 1e-5
MONITOR_EVENTS_WARNING = 50_000_000
INSTRUMENT = '/entry/instrument'
EVENT_DTYPES = dict(event_id=np.uint32, event_time_offset=np.uint32, event_time_zero=np.uint64, event_index=np.int64)
# monitor positions without a template (--monitor-z sets others): those of the LoKI NeXus files (ESS template, 2026)
MINIMAL_MONITOR_Z_M = dict(beam_monitor_m0=-16.8, beam_monitor_m1=-8.4, beam_monitor_m2=-2.04, beam_monitor_m3=0.2,
                           beam_monitor_m4=0.0)
STRAW_RADIUS_M = 0.00375  # pixel shapes without a template (G4GeoLoki BcsTube straw outer radius)


# ------------------------------------------------------------------------------------------------ detection input

def find_detection_file(path):
    if os.path.isfile(path):
        return path
    for pattern in ('runana/detectionEvents.mcpl*', 'detectionEvents.mcpl*'):
        files = sorted(glob.glob(os.path.join(path, pattern)))
        if len(files) == 1:
            return files[0]
    raise ValueError(f'{path}: not a file, and no single detectionEvents.mcpl[.gz] in it or in its runana/')


class Detections:
    """The detection events of the inputs that give neutrons in the output (multiplicity > 0)."""

    def __init__(self):
        self.pixel = []      # 0-based pixel ids
        self.time_ms = []
        self.count = []      # neutrons in the output per detection event
        self.n_detection = 0
        self.sum_weight = 0.0
        self.expected = 0.0
        self.expected_above_one = 0.0
        self.n_above_one = 0
        self.max_mean = 0.0
        self.files = []      # (path, events, sum of weights in n/s, normalisation note)
        self.geometry = None
        self.metadata = []

    def arrays(self):
        cat = lambda x, dtype: np.concatenate(x).astype(dtype) if x else np.zeros(0, dtype)
        return cat(self.pixel, np.int64), cat(self.time_ms, np.float64), cat(self.count, np.int64)


def read_detections(paths, measurement_time_s, counting, rng, scale=1.0, unit_tolerance=1e-6, out=print):
    """Read the detection files (block by block) and draw the output multiplicities. measurement_time_s None (unit
    counting only): 1 / the common weight. Returns (Detections, measurement time)."""
    import mcpl
    import LOKI.McplMetadata as McplMetadata
    det = Detections()
    files = [find_detection_file(p) for p in paths]
    for path in files:
        meta = McplMetadata.read(path)
        if meta.kind != 'detection':
            raise ValueError(f'{path}: not a detection file of the LOKI analysis (source "{meta.source}")')
        geometry = NG.geometry_from_detection_file(path)
        if det.geometry is None:
            det.geometry = geometry
        elif geometry != det.geometry:
            raise ValueError(f'{path}: another geometry than {files[0]} (bank calibration, detector carriage or '
                             'pixels per straw): only detection files of the same geometry can be added up')
        divisor, note = 1.0, 'weights in n/s (divided by MCPLGen)'
        if not meta.weights_divided:
            if meta.initial_ray_count:
                divisor, note = meta.initial_ray_count, f'weights divided here by initial_ray_count {meta.initial_ray_count:g}'
            else:
                note = 'WARNING: no McStas normalisation in the header: the weights are taken as rates in n/s as they are'
        factor = scale / divisor
        n, sum_w = 0, 0.0
        f = mcpl.MCPLFile(path, blocklength=1_000_000)
        for block in f.particle_blocks:
            w = np.asarray(block.weight, dtype=np.float64) * factor
            pixel = np.rint(np.asarray(block.ekin, dtype=np.float64)).astype(np.int64)
            t = np.asarray(block.time, dtype=np.float64)
            n += w.size
            sum_w += float(w.sum())
            if counting == 'unit':  # keep all; checked when T is known
                det.pixel.append(pixel), det.time_ms.append(t), det.count.append(w)
                continue
            result = NE.poisson_counts(w, measurement_time_s, rng)
            mean = w * measurement_time_s
            det.expected += result.expected
            above = mean > 1.0
            det.n_above_one += int(above.sum())
            det.expected_above_one += float(mean[above].sum())
            det.max_mean = max(det.max_mean, float(mean.max()) if mean.size else 0.0)
            keep = result.multiplicity > 0
            det.pixel.append(pixel[keep]), det.time_ms.append(t[keep]), det.count.append(result.multiplicity[keep])
        det.metadata.append(meta)
        det.n_detection += n
        det.sum_weight += sum_w
        det.files.append((path, n, sum_w, note))
        out(f'  {path}: {n} detection events, {sum_w:.6g} n/s; {note}')
    if counting == 'unit':
        weights = np.concatenate(det.count) if det.count else np.zeros(0)
        if measurement_time_s is None:
            measurement_time_s = NE.unit_time(weights)
        result = NE.unit_counts(weights, measurement_time_s, unit_tolerance)
        det.count = [result.multiplicity]
        det.expected = result.expected
    if det.geometry is None:
        raise ValueError('no detection file')
    return det, measurement_time_s


# ------------------------------------------------------------------------------------------------ helpers

def _text(value):
    return NG._text(value)


def nx_class(obj):
    return _text(obj.attrs.get('NX_class', b''))


def iso_to_ns(text):
    """ns since 1970 of an ISO 8601 time (with Z or an offset; naive: UTC)."""
    t = datetime.datetime.fromisoformat(text.strip().replace('Z', '+00:00'))
    if t.tzinfo is None:
        t = t.replace(tzinfo=datetime.timezone.utc)
    epoch = datetime.datetime(1970, 1, 1, tzinfo=datetime.timezone.utc)
    delta = t - epoch
    return (delta.days * 86400 + delta.seconds) * NE.NS_PER_S + delta.microseconds * 1000


def ns_to_iso(ns):
    t = datetime.datetime(1970, 1, 1, tzinfo=datetime.timezone.utc) + datetime.timedelta(microseconds=ns // 1000)
    return t.strftime('%Y-%m-%dT%H:%M:%S.') + f'{t.microsecond // 1000:03d}Z'


_TIME_SCALE = {'ns': 1, 'us': 1000, 'ms': 1_000_000, 's': NE.NS_PER_S, 'second': NE.NS_PER_S}


def _time_ns(dataset):
    """A time dataset as ns since 1970 (its units and start attributes; integer arithmetic for integer times)."""
    unit = _text(dataset.attrs.get('units', 'ns'))
    start = _text(dataset.attrs.get('start', '1970-01-01T00:00:00Z'))
    values = np.asarray(dataset[()])
    scale = _TIME_SCALE.get(unit, 1)
    if np.issubdtype(values.dtype, np.integer):
        return values.astype(np.int64) * scale + iso_to_ns(start)
    return np.rint(values.astype(np.float64) * scale).astype(np.int64) + iso_to_ns(start)


def _ns_to_dataset_time(ns, dataset):
    """ns since 1970 as a one-entry array in the units, start and dtype of a time dataset."""
    unit = _text(dataset.attrs.get('units', 'ns'))
    start = _text(dataset.attrs.get('start', '1970-01-01T00:00:00Z'))
    relative = int(ns) - iso_to_ns(start)
    scale = _TIME_SCALE.get(unit, 1)
    if np.issubdtype(dataset.dtype, np.integer):
        return np.asarray([relative // scale], dtype=dataset.dtype)
    return np.asarray([relative / scale], dtype=dataset.dtype)


def _copy_attrs(src, dst):
    for key, value in src.attrs.items():
        dst.attrs[key] = value


def _replace(group, name, data, like=None, **kw):
    """Create (or replace) a dataset, with the attributes of `like` (a dataset of the template)."""
    attrs = dict(like.attrs) if like is not None else {}
    if name in group:
        del group[name]
    d = group.create_dataset(name, data=data, **kw)
    for key, value in attrs.items():
        d.attrs[key] = value
    return d


def _set_string(group, name, text):
    if name in group:
        del group[name]
    group.create_dataset(name, data=text, dtype=h5py.string_dtype())


# ------------------------------------------------------------------------------------------------ template copy

class TemplateCopy:
    """Copy of the template file with the NXlogs reduced to one entry and the NXevent_data left for later (recorded,
    created empty)."""

    def __init__(self, src, dst, start_ns, keep_users=False, out=print):
        self.src, self.dst = src, dst
        self.start_ns = start_ns
        self.keep_users = keep_users
        self.out = out
        self.reference_ns = iso_to_ns(_text(src['/entry/start_time'][()])) if '/entry/start_time' in src else None
        self.event_groups = []     # paths of the NXevent_data groups
        self.logs = []             # (path, entries in the template, value written or None)
        self.dropped = []

    def run(self):
        _copy_attrs(self.src, self.dst)
        self._group(self.src, self.dst)

    def _group(self, src, dst):
        _copy_attrs(src, dst)
        for name in src:
            link = src.get(name, getlink=True)
            if isinstance(link, h5py.SoftLink):
                dst[name] = h5py.SoftLink(link.path)
                continue
            if isinstance(link, h5py.ExternalLink):
                dst[name] = h5py.ExternalLink(link.filename, link.path)
                continue
            obj = src[name]
            if isinstance(obj, h5py.Dataset):
                self.src.copy(obj, dst, name=name)
                continue
            cls = nx_class(obj)
            if cls == 'NXuser' and not self.keep_users:
                self.dropped.append(obj.name)
                continue
            if cls == 'NXevent_data':
                self._event_data(obj, dst.create_group(name))
            elif cls == 'NXlog':
                self._log(obj, dst.create_group(name))
            else:
                self._group(obj, dst.create_group(name))

    def _event_data(self, src, dst):
        """Empty event data, the dtypes and attributes of the template (filled later)."""
        _copy_attrs(src, dst)
        self.event_groups.append(src.name)
        for name, obj in src.items():
            if isinstance(obj, h5py.Dataset):
                d = dst.create_dataset(name, shape=(0,) + obj.shape[1:], dtype=obj.dtype, maxshape=(None,) + obj.shape[1:],
                                       chunks=True)
                _copy_attrs(obj, d)
            else:
                self._group(obj, dst.create_group(name))
        for name, dtype in EVENT_DTYPES.items():
            if name not in dst:
                d = dst.create_dataset(name, shape=(0,), dtype=dtype, maxshape=(None,), chunks=True)
                if name in ('event_time_offset', 'event_time_zero'):
                    d.attrs['units'] = 'ns'
                if name == 'event_time_zero':
                    d.attrs['start'] = '1970-01-01T00:00:00Z'

    def _log(self, src, dst):
        """One entry: the value at the start of the template run, at the start of the simulated run."""
        _copy_attrs(src, dst)
        n = src['time'].shape[0] if 'time' in src and src['time'].ndim == 1 else None
        index = None
        if n:
            index = 0
            if self.reference_ns is not None:
                times = _time_ns(src['time'])
                before = np.flatnonzero(times <= self.reference_ns)
                index = int(before[-1]) if before.size else 0
        written = None
        sublogs = _sublogs(src)
        for name, obj in src.items():
            if not isinstance(obj, h5py.Dataset):
                self._group(obj, dst.create_group(name))
                continue
            if name == 'time' and index is not None:
                _replace(dst, name, _ns_to_dataset_time(self.start_ns, obj), like=obj, maxshape=(None,), chunks=True)
            elif obj.ndim == 0 or index is None:
                self.src.copy(obj, dst, name=name)
            elif any(name.startswith(prefix) for prefix in sublogs):  # alarm_*, connection_status*: emptied
                d = dst.create_dataset(name, shape=(0,) + obj.shape[1:], dtype=obj.dtype,
                                       maxshape=(None,) + obj.shape[1:], chunks=True)
                _copy_attrs(obj, d)
            elif obj.shape[0] == n:  # value and other series of the log time: the selected entry
                _replace(dst, name, obj[index:index + 1], like=obj, maxshape=(None,) + obj.shape[1:], chunks=True)
                if name == 'value':
                    written = obj[index]
            else:  # cue_index, ...: emptied
                d = dst.create_dataset(name, shape=(0,) + obj.shape[1:], dtype=obj.dtype,
                                       maxshape=(None,) + obj.shape[1:], chunks=True)
                _copy_attrs(obj, d)
        if written is not None and np.issubdtype(np.asarray(written).dtype, np.number):
            for name in ('average_value', 'minimum_value', 'maximum_value'):
                if name in dst and dst[name].ndim == 0:
                    _replace(dst, name, np.asarray(written).astype(dst[name].dtype), like=dst[name])
        self.logs.append((src.name, n, written))


def _sublogs(group):
    """The prefixes of the extra time series of an NXlog (alarm_time -> alarm_, ...): scippnexus reads them apart."""
    return [name[:-len('_time')] for name in group if name.endswith('_time')]  # as scippnexus (NXlog)


def set_log_value(group, value, unit, time_ns):
    """Make an NXlog a single entry with this value (in `unit`, converted to the log's units for lengths); other series
    of the log time that do not have one entry are removed (scippnexus could not read the log as a time series)."""
    sublogs = _sublogs(group)
    for name in list(group):
        d = group[name]
        if (isinstance(d, h5py.Dataset) and d.ndim >= 1 and name not in ('time', 'value') and d.shape[0] != 1
                and not any(name.startswith(prefix) for prefix in sublogs) and d.shape[0] > 0):
            del group[name]
    target_unit = _text(group['value'].attrs.get('units', '')) if 'value' in group else (unit or '')
    if unit and target_unit and unit != target_unit:
        lengths = NG._LENGTH
        if unit not in lengths or target_unit not in lengths:
            raise ValueError(f'{group.name}: cannot convert {unit} to {target_unit}')
        value = value * lengths[unit] / lengths[target_unit]
    if 'value' in group:
        like = group['value']
        dtype = like.dtype
        _replace(group, 'value', np.asarray([value], dtype=dtype), like=like, maxshape=(None,), chunks=True)
    else:
        d = group.create_dataset('value', data=np.asarray([value], dtype=np.float64), maxshape=(None,), chunks=True)
        d.attrs['units'] = unit or ''
    if 'time' in group:
        like = group['time']
        _replace(group, 'time', _ns_to_dataset_time(time_ns, like), like=like, maxshape=(None,), chunks=True)
    else:
        d = group.create_dataset('time', data=np.asarray([time_ns], dtype=np.uint64), maxshape=(None,), chunks=True)
        d.attrs['units'], d.attrs['start'] = 'ns', '1970-01-01T00:00:00Z'
    for name in ('average_value', 'minimum_value', 'maximum_value'):
        if name in group and group[name].ndim == 0:
            _replace(group, name, np.asarray(group['value'][0]).astype(group[name].dtype), like=group[name])


def _start_ns(f):
    return iso_to_ns(_text(f['/entry/start_time'][()])) if '/entry/start_time' in f else 0


def set_carriage(f, carriage_mm, direction=None, out=print):
    """Set the detector carriage position [mm]: all NXlogs of /entry/instrument/detector_carriage. With direction (the
    carriage direction of the simulated geometry, a unit vector): a WARNING if the vector of such a transformation differs
    from it (e.g. a template moving the carriage along the beam). The vector is kept: the carriage zero position of the
    template belongs to it (the geometry check shows where bank 0 is); set the geometry of the template with
    loki-nexus-set-geometry (loki-geometry), which sets both."""
    group = f.get(f'{INSTRUMENT}/detector_carriage')
    if group is None:
        raise ValueError('the file has no detector_carriage')
    logs = []
    group.visititems(lambda name, obj: logs.append(obj) if isinstance(obj, h5py.Group) and nx_class(obj) == 'NXlog'
                     and 'idle_flag' not in name else None)
    for log in logs:
        set_log_value(log, carriage_mm, 'mm', _start_ns(f))
    out(f'  detector carriage at {carriage_mm:g} mm: ' + ', '.join(log.name.split('detector_carriage/')[-1] for log in logs))
    if direction is None:
        return
    direction = np.asarray(direction, dtype=np.float64)
    for log in logs:
        if 'transformation_type' not in log.attrs:
            continue
        vector = np.asarray(log.attrs.get('vector', [np.nan] * 3), np.float64)
        if not np.abs(vector / np.linalg.norm(vector) - direction).max() <= 1e-6:  # (the direction of the vector)
            out(f'  WARNING: {log.name}: the carriage vector of the template ({", ".join(f"{v:.10g}" for v in vector)}) is '
                f'not the carriage direction of the simulated geometry ({", ".join(f"{v:.10g}" for v in direction)}): '
                'bank 0 moves with the carriage as in the template (see the geometry check); loki-nexus-set-geometry '
                '(loki-geometry) sets the geometry of the template')


def carriage_mm(f):
    path = f'{INSTRUMENT}/detector_carriage/value'
    if path in f and 'value' in f[path] and f[path]['value'].shape[0]:
        d = f[path]['value']
        return float(d[0]) * NG._LENGTH.get(_text(d.attrs.get('units', 'mm')), 1e-3) * 1e3
    return None


def _new_translation(group, name, value, vector, unit='m'):
    """A transformation dataset (translation, depends_on '.') in group/transformations; depends_on of the group -> it."""
    tr = group.require_group('transformations')
    if 'NX_class' not in tr.attrs:
        tr.attrs['NX_class'] = 'NXtransformations'
    if name in tr:
        del tr[name]
    d = tr.create_dataset(name, data=np.float64(value))
    d.attrs['units'] = unit
    d.attrs['vector'] = np.asarray(vector, dtype=np.float64)
    d.attrs['transformation_type'] = 'translation'
    d.attrs['depends_on'] = '.'
    _set_string(group, 'depends_on', d.name)
    return d


def set_source(f, distance_m, out=print):
    source = f.get(f'{INSTRUMENT}/source')
    if source is None:
        source = f[INSTRUMENT].create_group('source')
        source.attrs['NX_class'] = 'NXsource'
        _set_string(source, 'name', 'moderator')
        _set_string(source, 'type', 'Spallation Neutron Source')
        _set_string(source, 'probe', 'neutron')
    before = NG.component_position(f, source.name) if 'depends_on' in source else np.zeros(3)
    _new_translation(source, 'simulated_source_position', distance_m, (0.0, 0.0, -1.0))
    out(f'  source: {distance_m:g} m upstream of the sample (template: at {_vec(before)} m)')


def check_sample(f, out=print):
    sample = f.get('/entry/sample')
    if sample is None:
        sample = f['/entry'].create_group('sample')
        sample.attrs['NX_class'] = 'NXsample'
        _set_string(sample, 'depends_on', '.')
        return
    position = NG.component_position(f, sample.name) if 'depends_on' in sample else np.zeros(3)
    if np.abs(position).max() > 1e-9:
        _set_string(sample, 'depends_on', '.')
        out(f'  sample: at the origin (the template had it at {_vec(position)} m)')


def set_monitor_position(f, monitor, z_m, out=print):
    group = f[f'{INSTRUMENT}/{monitor}']
    before = NG.component_position(f, group.name) if 'depends_on' in group else None
    _new_translation(group, 'simulated_position', z_m, (0.0, 0.0, 1.0))
    out(f'  {monitor}: at z = {z_m:g} m (template: {_vec(before) if before is not None else "no position"})')


def _vec(v):
    return '(' + ', '.join(f'{x:.6g}' for x in v) + ')'


# ------------------------------------------------------------------------------------------------ minimal file

def write_minimal_structure(f, helper, pixels, positions, out=print):
    """A minimal LoKI NeXus structure without a template: banks with the simulated pixel centres (no transformation)."""
    entry = f.create_group('entry')
    entry.attrs['NX_class'] = 'NXentry'
    instrument = entry.create_group('instrument')
    instrument.attrs['NX_class'] = 'NXinstrument'
    _set_string(instrument, 'name', 'LOKI')
    for bank in range(NUMBER_OF_BANKS):
        first, n = helper.getBankPixelOffset(bank), helper.getNumberOfPixels(bank)
        g = instrument.create_group(f'loki_detector_{bank}')
        g.attrs['NX_class'] = 'NXdetector'
        _set_string(g, 'depends_on', '.')
        g.create_dataset('detector_number', data=(first + 1 + np.arange(n)).astype(np.int32), compression='gzip')
        p = positions[first:first + n]
        for axis, name in enumerate('xyz'):
            d = g.create_dataset(f'{name}_pixel_offset', data=p[:, axis].astype(np.float32), compression='gzip')
            d.attrs['units'] = 'm'
        # the pixel shape: a cylinder along the straw (first -> second pixel of the first straw), the straw radius
        axis = p[1] - p[0]
        length = np.linalg.norm(axis)
        perpendicular = np.cross(axis, [0.0, 0.0, 1.0] if abs(axis[2]) < 0.9 * length else [1.0, 0.0, 0.0])
        perpendicular *= STRAW_RADIUS_M / np.linalg.norm(perpendicular)
        shape = g.create_group('pixel_shape')
        shape.attrs['NX_class'] = 'NXcylindrical_geometry'
        v = shape.create_dataset('vertices', data=np.array([np.zeros(3), perpendicular, axis], dtype=np.float32))
        v.attrs['units'] = 'm'
        shape.create_dataset('cylinders', data=np.array([[0, 1, 2]], dtype=np.int32))
        events = g.create_group('detector_events')
        events.attrs['NX_class'] = 'NXevent_data'
    for monitor in MONITORS:
        g = instrument.create_group(monitor)
        g.attrs['NX_class'] = 'NXmonitor'
        _set_string(g, 'name', monitor)
        _new_translation(g, 'simulated_position', MINIMAL_MONITOR_Z_M[monitor], (0.0, 0.0, 1.0))
        events = g.create_group('monitor_events')
        events.attrs['NX_class'] = 'NXevent_data'
    sample = entry.create_group('sample')
    sample.attrs['NX_class'] = 'NXsample'
    _set_string(sample, 'depends_on', '.')
    _set_string(sample, 'name', 'simulated sample')


# ------------------------------------------------------------------------------------------------ events

def write_event_data(group, events, start_ns, compression='gzip'):
    """Fill an NXevent_data group (dtypes of the existing datasets, else EVENT_DTYPES; attributes kept)."""
    data = dict(event_id=events.event_id, event_time_offset=events.event_time_offset,
                event_time_zero=events.event_time_zero + start_ns, event_index=events.event_index)
    for name, values in data.items():
        like = group.get(name)
        dtype = like.dtype if like is not None else EVENT_DTYPES[name]
        values = np.asarray(values)
        if values.size:
            info = np.iinfo(dtype)
            if values.min() < info.min or values.max() > info.max:
                raise ValueError(f'{group.name}/{name}: values out of the range of {dtype}')
        kw = dict(maxshape=(None,), chunks=(min(max(values.size, 1), 1 << 20),))
        if compression and values.size > 1000:
            kw.update(compression=compression, shuffle=True)
        d = _replace(group, name, values.astype(dtype), like=like, **kw)
        if like is None and name in ('event_time_offset', 'event_time_zero'):
            d.attrs['units'] = 'ns'
        if like is None and name == 'event_time_zero':
            d.attrs['start'] = '1970-01-01T00:00:00Z'
    for name in list(group):  # cue_index, cue_timestamp_zero, ...: emptied
        like = group[name]
        if name not in data and isinstance(like, h5py.Dataset) and like.ndim >= 1 and like.shape[0] > 0:
            _replace(group, name, np.zeros((0,) + like.shape[1:], like.dtype), like=like, maxshape=(None,) + like.shape[1:],
                     chunks=True)


def empty_events():
    return NE.EventData(event_id=np.zeros(0, np.int64), event_time_offset=np.zeros(0, np.int64),
                        event_time_zero=np.zeros(0, np.int64), event_index=np.zeros(0, np.int64))


def monitor_name(name):
    name = name.strip()
    if re.fullmatch(r'm\d', name):
        name = 'beam_monitor_' + name
    if name not in MONITORS:
        raise ValueError(f'unknown monitor "{name}" (one of {", ".join(MONITORS)} or m0..m4)')
    return name


# ------------------------------------------------------------------------------------------------ the writer

def write(args, out=print):
    rng = np.random.default_rng(args.seed)
    if args.inputs:
        out('Detection files:')
        det, T = read_detections(args.inputs, args.time, args.counting, rng, args.scale, args.unit_tolerance, out)
    else:  # e.g. an empty beam run: monitors only (the beamstop absorbs the direct beam), empty detector event data
        out('No detection file: empty detector event data (monitors only)')
        det, T = Detections(), args.time
        det.geometry = NG.given_geometry(args.detector_carriage if args.detector_carriage is not None else 0.0,
                                         args.bank_calibration, args.pixels_per_straw)
        if args.detector_carriage is None:
            args.no_geometry_check = True  # the bank pixel ids do not depend on it, the positions do
    n_pulses = NE.number_of_pulses(T)
    geometry = det.geometry
    pixels = geometry['straw_pixel_number']
    simulated, helper = NG.simulated_pixel_positions(geometry)
    pixel, time_ms, count = det.arrays()
    if args.time_shift_us:
        time_ms = time_ms + args.time_shift_us * 1e-3
    ids, pulse, offset, wrapped = NE.events_from_detections(pixel, time_ms, count, n_pulses, rng)
    totals = dict(detection_events=det.n_detection, sum_weights_n_per_s=det.sum_weight, expected_events=det.expected,
                  output_events=int(ids.size), wrapped_events=wrapped)
    out(f'Measurement: T = {T:g} s, {n_pulses} pulses at 14 Hz; counting: {args.counting} (seed {args.seed})')
    out(f'  detection events {det.n_detection}, sum of weights {det.sum_weight:.6g} n/s -> expected {det.expected:.6g} '
        f'neutrons, drawn {ids.size}; {wrapped} wrapped from beyond the last pulse to the first pulses')
    if args.counting == 'poisson':
        frac_events = det.n_above_one / det.n_detection if det.n_detection else 0.0
        frac_counts = det.expected_above_one / det.expected if det.expected else 0.0
        totals.update(fraction_detection_events_wT_above_1=frac_events, fraction_expected_counts_wT_above_1=frac_counts,
                      max_wT=det.max_mean)
        out(f'  detection events with w*T > 1: {100 * frac_events:.3g}% of the events, {100 * frac_counts:.3g}% of the '
            f'expected counts (max w*T {det.max_mean:.3g})')
        if frac_counts > NE.DUPLICATE_WARNING_FRACTION:
            out('  WARNING: a non-negligible part of the counts comes from detection events with w*T > 1: they give '
                'correlated duplicates (same pixel and time), so the statistical errors of the reduced data are '
                'underestimated (simulate more events, or a shorter measurement time)')
    # monitors
    monitor_events = {}
    monitor_info = {}
    for name, path in args.monitor:
        name = monitor_name(name)
        spectrum = NE.read_mcstas_1d(path, args.monitor_time_unit)
        efficiency = args.monitor_efficiency.get(name, DEFAULT_MONITOR_EFFICIENCY)
        times_ms, expected = NE.monitor_detections(spectrum, T, efficiency, rng)
        if args.time_shift_us:
            times_ms = times_ms + args.time_shift_us * 1e-3
        _, mpulse, moffset, mwrapped = NE.events_from_detections(np.zeros(times_ms.size, np.int64), times_ms,
                                                                np.ones(times_ms.size, np.int64), n_pulses, rng)
        monitor_events[name] = NE.group_by_pulse(mpulse, moffset, np.zeros(mpulse.size, np.int64), n_pulses,
                                                 args.all_pulses)
        monitor_info[name] = dict(file=os.path.abspath(path), efficiency=efficiency, total_rate_n_per_s=spectrum.total_rate,
                                  expected_events=expected, events=int(times_ms.size), time_unit=spectrum.time_unit,
                                  time_range_ms=f'{spectrum.edges_s[0] * 1e3:g} - {spectrum.edges_s[-1] * 1e3:g}',
                                  mcstas_position=spectrum.header.get('position', ''))
        out(f'Monitor {name}: {path}: {spectrum.total_rate:.6g} n/s in {spectrum.rate.size} bins '
            f'({monitor_info[name]["time_range_ms"]} ms), efficiency {efficiency:g} -> expected {expected:.6g}, drawn '
            f'{times_ms.size} events')
        if times_ms.size > MONITOR_EVENTS_WARNING:
            out(f'  WARNING: {times_ms.size} events of {name}: a large file; a smaller --monitor-efficiency keeps it small')
    for name in args.monitor_z:
        if monitor_name(name) not in monitor_events:
            out(f'  NOTE: --monitor-z for {name} without a spectrum: its position is set, its events are empty')
    # the file
    start_ns = None
    if args.start_time:
        start_ns = iso_to_ns(args.start_time)
    template = None
    if args.template:
        template = h5py.File(args.template, 'r')
        if start_ns is None and '/entry/start_time' in template:
            start_ns = iso_to_ns(_text(template['/entry/start_time'][()]))
    if start_ns is None:
        start_ns = iso_to_ns(datetime.datetime.now(datetime.timezone.utc).replace(microsecond=0).isoformat())
    end_ns = start_ns + int(round(n_pulses * NE.PERIOD_NS))
    out(f'Writing {args.output}' + (f' (template {args.template})' if template else ' (no template)'))
    with h5py.File(args.output, 'w') as f:
        if template:
            copy = TemplateCopy(template, f, start_ns, args.keep_users, out)
            copy.run()
            template.close()
            if copy.dropped:
                out(f'  dropped {len(copy.dropped)} NXuser group(s) of the template (--keep-users keeps them)')
            multi = [p for p, n, _ in copy.logs if n and n > 1]
            out(f'  {len(copy.logs)} NXlogs reduced to one entry at the run start ({len(multi)} had several entries)')
            EmptyCarriageLogFix.fill_empty_transformation_logs(f, out)  # (a workaround, see the module)
        else:
            write_minimal_structure(f, helper, pixels, simulated, out)
        entry = f['/entry']
        if template is not None and (args.inputs or args.detector_carriage is not None):  # the simulated carriage
            set_carriage(f, geometry['detector_carriage_mm'], helper.getCarriageDirection(), out)
        elif template is not None:
            out(f'  detector carriage: {carriage_mm(f)} mm (from the template: no simulated carriage without detection '
                'files and --detector-carriage)')
        set_source(f, args.source_distance, out)
        check_sample(f, out)
        for name, z in args.monitor_z.items():
            set_monitor_position(f, monitor_name(name), z, out)
        _set_string(entry, 'start_time', ns_to_iso(start_ns))
        _set_string(entry, 'end_time', ns_to_iso(end_ns))
        _set_string(entry, 'title', args.title or f'dgcode LOKI simulation ({os.path.basename(args.output)})')
        # banks
        bank_counts = {}
        bank_of = np.searchsorted([helper.getBankPixelOffset(b) for b in range(1, NUMBER_OF_BANKS)], ids, side='right')
        for bank in range(NUMBER_OF_BANKS):
            path = f'{INSTRUMENT}/loki_detector_{bank}'
            first, n = helper.getBankPixelOffset(bank), helper.getNumberOfPixels(bank)
            numbers = np.asarray(f[f'{path}/detector_number'][()]).reshape(-1)
            if numbers.size != n or not np.array_equal(numbers, first + 1 + np.arange(n)):
                raise ValueError(f'{path}/detector_number: {numbers.size} pixels {numbers.min()}..{numbers.max()}, but the '
                                 f'simulated bank {bank} has the pixel ids {first}..{first + n - 1} (+1 = {first + 1}..'
                                 f'{first + n}; {pixels} pixels per straw: the LoKI files need analysis_straw_pixel_number=512)')
            sel = bank_of == bank
            if 'detector_events' not in f[path]:
                f[path].create_group('detector_events').attrs['NX_class'] = 'NXevent_data'
            events = NE.group_by_pulse(pulse[sel], offset[sel], ids[sel] + 1, n_pulses, args.all_pulses)
            write_event_data(f[f'{path}/detector_events'], events, start_ns)
            bank_counts[bank] = int(sel.sum())
            if args.pixel_positions == 'simulation' and template is not None:
                m = NG.component_matrix(f, path)
                local = (simulated[first:first + n] - m[:3, 3]) @ np.linalg.inv(m[:3, :3]).T
                for axis, name in enumerate('xyz'):
                    like = f[f'{path}/{name}_pixel_offset']
                    scale = NG._LENGTH[_text(like.attrs.get('units', 'm'))]
                    _replace(f[path], f'{name}_pixel_offset', (local[:, axis] / scale).astype(like.dtype), like=like,
                             compression='gzip')
        out('  events per bank: ' + ', '.join(f'{b}: {c}' for b, c in bank_counts.items()))
        if args.pixel_positions == 'simulation' and template is not None:
            out('  pixel offsets of the banks replaced by the pixel centres of the simulated geometry')
        # monitors and all other event data
        for monitor in MONITORS:
            path = f'{INSTRUMENT}/{monitor}'
            if path not in f:
                if monitor in monitor_events:
                    raise ValueError(f'{monitor}: not in the template')
                continue
            events_path = f'{path}/monitor_events'
            if events_path not in f:
                f[path].create_group('monitor_events').attrs['NX_class'] = 'NXevent_data'
            write_event_data(f[events_path], monitor_events.get(monitor, empty_events()), start_ns)
        filled = {f'{INSTRUMENT}/loki_detector_{b}/detector_events' for b in range(NUMBER_OF_BANKS)}
        filled |= {f'{INSTRUMENT}/{m}/monitor_events' for m in MONITORS}
        others = []
        f.visititems(lambda name, obj: others.append(obj.name) if isinstance(obj, h5py.Group)
                     and nx_class(obj) == 'NXevent_data' and obj.name not in filled else None)
        for path in others:
            write_event_data(f[path], empty_events(), start_ns)
        for monitor in MONITORS:
            path = f'{INSTRUMENT}/{monitor}'
            if path in f and 'depends_on' in f[path]:
                try:
                    out(f'  {monitor}: at {_vec(NG.component_position(f, path))} m'
                        + (f', {monitor_info[monitor]["events"]} events' if monitor in monitor_info else ', no events'))
                except NG.ChainError as error:
                    out(f'  {monitor}: position not resolved ({error})')
        # geometry check
        check = {}
        if not args.no_geometry_check:
            check = NG.compare(f, geometry, out=out)
        # provenance
        sim = entry.require_group('simulation')
        sim.attrs['NX_class'] = 'NXcollection'
        info = dict(
            description='Simulated LoKI measurement: dgcode LOKI Geant4 detection events (McStas -> MCPL -> Geant4), '
                        'written by sb_lokioutput_writenexus (LokiOutput/python/NexusOutput.py). Every neutron is a '
                        'unit event; time structure and counting model: LokiOutput/python/NexusEvents.py',
            created=datetime.datetime.now().isoformat(timespec='seconds'),
            command=' '.join(sys.argv),
            template=os.path.abspath(args.template) if args.template else 'none (minimal structure)',
            detection_files='none (monitors only)' if not det.files else '\n'.join(f'{os.path.abspath(p)}: {n} events, {w:.9g} n/s; {note}' for p, n, w, note in det.files),
            measurement_time_s=float(T), pulses=n_pulses, pulse_frequency_Hz=NE.PULSE_FREQUENCY_HZ,
            counting=args.counting, seed=args.seed, weight_scale=args.scale, time_shift_us=args.time_shift_us,
            frame_wrapping='cyclic: neutrons detected beyond the last pulse are counted in the first pulses',
            source_distance_m=args.source_distance,
            detector_carriage_mm=carriage_mm(f) if carriage_mm(f) is not None else np.nan,
            pixel_positions=args.pixel_positions if template is not None else 'simulation',
            bank_calibration=geometry['bank_calibration'], bank_calibration_text=geometry['bank_calibration_text'],
            pixels_per_straw=pixels,
            all_pulses=bool(args.all_pulses),
            **{f'total_{k}': v for k, v in totals.items()},
            **{k: v for k, v in args.attributes.items()})
        for name, mi in monitor_info.items():
            info.update({f'{name}_{k}': v for k, v in mi.items()})
        for bank, r in check.items():
            info[f'geometry_check_bank{bank}'] = (f'median {r["median"] * 1e3:.3f} mm, max {r["max"] * 1e3:.3f} mm, median '
                                                  f'offset {_vec(r["median_vector"] * 1e3)} mm (template - simulation), '
                                                  f'best pixel order: {r["best_order"]}')
        for key, value in info.items():
            if isinstance(value, str):
                _set_string(sim, key, value)
            else:
                sim.create_dataset(key, data=value)
        meta = det.metadata[0] if det.metadata else None
        if meta is not None:
            _set_string(sim, 'mcstas_instrument', f'{meta.instrument or ""} (McStas {meta.mcstas_version or "?"})')
            _set_string(sim, 'mcstas_cmd_line', meta.cmd_line or '')
            _set_string(sim, 'geant4_settings', '\n'.join(f'{k}={v}' for k, v in meta.geant4.items() if k != 'bank_calibration_text'))
    out(f'Created {args.output}: {ids.size} events in {n_pulses} pulses ({ns_to_iso(start_ns)} - {ns_to_iso(end_ns)})')


def _is_attribute(argument):
    return re.match(r'\w+=', argument) is not None and not os.path.exists(argument)


def build_parser():
    import argparse
    p = argparse.ArgumentParser(prog='sb_lokioutput_writenexus', description=__doc__.split('\n')[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    p.add_argument('inputs', nargs='*', metavar='DETECTION|KEY=VALUE',
                   help='detection files (detectionEvents.mcpl[.gz]) or directories with one (none: a file with empty '
                        'detector event data, e.g. an empty beam run with monitors only); KEY=VALUE: provenance '
                        'entries of /entry/simulation')
    p.add_argument('-o', '--output', required=True, help='the NeXus file to write')
    t = p.add_mutually_exclusive_group(required=True)
    t.add_argument('--template', help='template NeXus file (a measured LoKI file or a stripped copy)')
    t.add_argument('--no-template', action='store_true', help='write a minimal file without a template')
    p.add_argument('-T', '--time', type=float, default=None, metavar='SECONDS',
                   help='measurement time (required for poisson counting; unit counting: default 1/weight)')
    p.add_argument('--counting', choices=('poisson', 'unit'), default='poisson',
                   help='poisson: k ~ Poisson(w*T) neutrons per detection event (default); unit: every event is one '
                        'neutron (deweighted input, w*T = 1)')
    p.add_argument('--unit-tolerance', type=float, default=1e-6, help='relative tolerance of w*T = 1 (unit counting)')
    p.add_argument('--seed', type=int, default=1, help='random seed (default 1): the same seed and inputs give the same file')
    p.add_argument('--scale', type=float, default=1.0, help='factor on all detection weights (e.g. 1/repetitions)')
    p.add_argument('--monitor', nargs=2, action='append', default=[], metavar=('NAME', 'FILE'),
                   help='McStas 1D time histogram (n/s per bin) of a monitor: m1 (incident), m3 (transmission), ...')
    p.add_argument('--monitor-z', nargs=2, action='append', default=[], metavar=('NAME', 'Z'),
                   help='monitor position along the beam relative to the sample [m] (negative: upstream)')
    p.add_argument('--monitor-efficiency', nargs=2, action='append', default=[], metavar=('NAME', 'EFF'),
                   help=f'fraction of the beam a monitor counts (default {DEFAULT_MONITOR_EFFICIENCY:g})')
    p.add_argument('--monitor-time-unit', default=None, metavar='UNIT',
                   help='time unit of the monitor files (s, ms, us; default: from the xlabel of the header)')
    p.add_argument('--source-distance', type=float, default=DEFAULT_SOURCE_DISTANCE_M, metavar='M',
                   help=f'source to sample distance [m] (default {DEFAULT_SOURCE_DISTANCE_M:g}, the McStas model)')
    p.add_argument('--pixel-positions', choices=('template', 'simulation'), default='template',
                   help='bank pixel positions: those of the template (default), or the simulated pixel centres')
    p.add_argument('--start-time', default=None, metavar='ISO',
                   help='run start, e.g. 2026-11-13T12:00:00Z (default: the start_time of the template, else now)')
    p.add_argument('--time-shift-us', type=float, default=0.0, metavar='US',
                   help='added to all detection and monitor times (default 0: the McStas time origin = event_time_zero)')
    p.add_argument('--all-pulses', action='store_true',
                   help='an event_time_zero entry for every pulse (default: only pulses with events, as the file writer)')
    p.add_argument('--keep-users', action='store_true', help='keep the NXuser groups of the template')
    p.add_argument('--title', default=None, help='/entry/title (default: dgcode LOKI simulation (OUT))')
    import G4GeoLoki.LokiAimHelper as LokiAim
    g = p.add_argument_group('the simulated geometry without detection files (else recorded in their headers)')
    g.add_argument('--detector-carriage', type=float, default=None, metavar='MM',
                   help='detector_carriage_mm (the rear bank position: for the file, the geometry check and '
                        '--pixel-positions simulation)')
    g.add_argument('--bank-calibration', default=LokiAim.DEFAULT_BANK_CALIBRATION, metavar='NAME',
                   help=f'bank_calibration (default {LokiAim.DEFAULT_BANK_CALIBRATION})')
    g.add_argument('--pixels-per-straw', type=int, default=512, help='pixels per straw (default 512, as the LoKI files)')
    p.add_argument('--no-geometry-check', action='store_true', help='skip the geometry consistency check')
    return p


def main(argv=None):
    parser = build_parser()
    args = parser.parse_intermixed_args(argv)
    args.attributes = dict(i.split('=', 1) for i in args.inputs if _is_attribute(i))
    args.inputs = [i for i in args.inputs if not _is_attribute(i)]
    if not args.inputs and args.time is None:
        parser.error('without detection files, give the measurement time (-T SECONDS)')
    if args.inputs and (args.detector_carriage is not None):
        parser.error('--detector-carriage: only without detection files (their headers record the geometry)')
    if not args.inputs and args.detector_carriage is None and (args.no_template or args.pixel_positions == 'simulation'):
        parser.error('without detection files, the simulated pixel positions need --detector-carriage')
    if args.counting == 'poisson' and args.time is None:
        parser.error('poisson counting needs the measurement time (-T SECONDS)')
    try:
        args.monitor_z = {monitor_name(n): float(z) for n, z in args.monitor_z}
        args.monitor_efficiency = {monitor_name(n): float(e) for n, e in args.monitor_efficiency}
        write(args)
    except (ValueError, KeyError, OSError, NG.ChainError) as error:
        parser.exit(1, f'ERROR: {error}\n')


if __name__ == '__main__':
    main()
