"""Synthetic inputs of sb_lokioutput_writenexus, for tests and checks without Geant4 or external files.

- write_detection_file: a detection file as written by the LOKI analysis (LOKI/DetectionFileCreator: one particle per
  detection, ekin = pixel id, time [ms], weight [n/s]) with its header user data, through the MCPL C library (ctypes);
- write_template: a small LoKI-like NeXus template (the 9 banks with their detector numbers and the pixel centres of a
  geometry, a detector carriage with a time-dependent NXlog, monitors, source, sample, an NXuser), like the measured
  files in structure;
- write_mcstas_1d: a McStas 1D time histogram (Monitor_nD text output);
- realistic_detections: detection events with SANS-like times (wavelengths -> flight times).
"""
import ctypes

import numpy as np

DETECTION_SOURCE = 'LOKI/DetectionFileCreator Class'
NEUTRON_MASS_PLANCK = 252.77804  # us / (m * angstrom): flight time [us] = 252.778 * L [m] * lambda [angstrom]


class _Particle(ctypes.Structure):
    _pack_ = 1
    _fields_ = [('ekin', ctypes.c_double), ('polarisation', ctypes.c_double * 3), ('position', ctypes.c_double * 3),
                ('direction', ctypes.c_double * 3), ('time', ctypes.c_double), ('weight', ctypes.c_double),
                ('pdgcode', ctypes.c_int32), ('userflags', ctypes.c_uint32)]


class _OutFile(ctypes.Structure):
    _fields_ = [('internal', ctypes.c_void_p)]


def _libmcpl():
    import subprocess
    path = subprocess.run(['mcpl-config', '--show', 'libpath'], capture_output=True, text=True, check=True).stdout.strip()
    lib = ctypes.CDLL(path)
    lib.mcpl_create_outfile.restype = _OutFile
    lib.mcpl_create_outfile.argtypes = [ctypes.c_char_p]
    lib.mcpl_hdr_set_srcname.argtypes = [_OutFile, ctypes.c_char_p]
    lib.mcpl_hdr_add_comment.argtypes = [_OutFile, ctypes.c_char_p]
    lib.mcpl_hdr_add_data.argtypes = [_OutFile, ctypes.c_char_p, ctypes.c_uint32, ctypes.c_char_p]
    lib.mcpl_enable_universal_pdgcode.argtypes = [_OutFile, ctypes.c_int32]
    lib.mcpl_enable_universal_weight.argtypes = [_OutFile, ctypes.c_double]
    lib.mcpl_get_empty_particle.restype = ctypes.POINTER(_Particle)
    lib.mcpl_get_empty_particle.argtypes = [_OutFile]
    lib.mcpl_add_particle.argtypes = [_OutFile, ctypes.POINTER(_Particle)]
    lib.mcpl_close_outfile.argtypes = [_OutFile]
    return lib


def detection_user_data(geometry, weights_divided=True, extra=None):
    """The header user data of a detection file of the analysis (the GRIFF user data of the simulation)."""
    data = dict(analysis_straw_pixel_number=str(geometry['straw_pixel_number']),
                detector_carriage_mm=repr(float(geometry['detector_carriage_mm'])),
                bank_calibration=geometry['bank_calibration'], bank_shifts_mm='',
                bank_calibration_text=geometry['bank_calibration_text'], aiming_bank_id='',
                nominal_source_sample_distance_meters='23.5', mcpl_universal_weight='0',
                mcpl_source='mcstas 3.5.1 LOKI_synthetic', mcpl_comments='Output by COMPONENT: mcpl_out_rear',
                mcpl_weights_divided_by_initial_ray_count='1' if weights_divided else '0',
                mcpl_stat_sum_initial_ray_count=repr(1e6))
    data.update(extra or {})
    return data


def write_detection_file(path, pixel_id, time_ms, weight, user_data, weighted=True):
    """A detection file as the analysis writes it (universal pdgcode 99; weights stored unless weighted=False)."""
    lib = _libmcpl()
    f = lib.mcpl_create_outfile(str(path).encode())
    lib.mcpl_hdr_set_srcname(f, DETECTION_SOURCE.encode())
    lib.mcpl_hdr_add_comment(f, b'Particles in this file are actually detection events, and ekins are pixel ID\'s. '
                                b'Created with the DetectionFileCreator class.')
    lib.mcpl_enable_universal_pdgcode(f, 99)
    if not weighted:
        lib.mcpl_enable_universal_weight(f, 1.0)
    for key, value in user_data.items():
        blob = value.encode()
        lib.mcpl_hdr_add_data(f, key.encode(), len(blob), blob)
    p = lib.mcpl_get_empty_particle(f)
    p.contents.direction[2] = 1.0
    for pid, t, w in zip(np.asarray(pixel_id), np.asarray(time_ms, dtype=np.float64), np.asarray(weight, dtype=np.float64)):
        p.contents.ekin = float(pid)
        p.contents.time = float(t)
        p.contents.weight = float(w)
        lib.mcpl_add_particle(f, p)
    lib.mcpl_close_outfile(f)


def write_mcstas_1d(path, edges, intensity, unit='s', with_xlimits=True, title='Time_Of_Flight monitor'):
    """A McStas 1D monitor file: header, then the columns t (bin centres), I (n/s per bin), I_err, N."""
    edges = np.asarray(edges, dtype=np.float64)
    centres = 0.5 * (edges[1:] + edges[:-1])
    lines = ['# Format: McCode with text headers', '# URL: http://www.mccode.org', '# Creator: McStas 3.5.1',
             f'# type: array_1d({centres.size})', '# component: synthetic_monitor', '# position: 0 0 15.1',
             f'# title: {title}', '# Ncount: 1000000', '# xvar: t', '# yvar: (I,I_err)',
             f'# xlabel: Time-of-flight [{unit}]', '# ylabel: Intensity [n/s/bin]']
    if with_xlimits:
        lines.append(f'# xlimits: {edges[0]:.10g} {edges[-1]:.10g}')
    lines.append('# variables: t I I_err N')
    for c, i in zip(centres, intensity):
        lines.append(f'{c:.10g} {i:.10g} {0.01 * i:.6g} {100}')
    with open(path, 'w') as f:
        f.write('\n'.join(lines) + '\n')


def realistic_detections(helper, n, rng, bank=0, wavelength=(3.0, 11.0), source_distance_m=23.5, pulse_ms=2.86):
    """n detection events in a bank: random pixels, times = emission in the pulse + flight time over the source ->
    sample -> pixel path for wavelengths uniform in the range. Returns (pixel ids, times [ms], wavelengths)."""
    first, size = helper.getBankPixelOffset(bank), helper.getNumberOfPixels(bank)
    pid = first + rng.integers(0, size, n)
    pos = np.array([helper.getPixelCentreCoordinates(int(i)) for i in pid]) / 1000.0
    length = source_distance_m + np.linalg.norm(pos, axis=1)
    lam = rng.uniform(*wavelength, n)
    t_ms = rng.uniform(0.0, pulse_ms, n) + NEUTRON_MASS_PLANCK * length * lam * 1e-3
    return pid, t_ms, lam


def write_template(path, helper, pixels, positions, carriage_mm=4999.96, start_time='2026-10-23T12:51:49.503Z',
                   carriage_entries=3, carriage_vector=None):
    """A small LoKI-like NeXus template: as the measured files in structure (banks with detector numbers, pixel offsets
    relative to their transformation chains, bank 0 on the detector carriage NXlog, empty NXevent_data of the file
    writer's dtypes, monitors with positions, source at the origin, sample, an NXuser and a time-dependent log)."""
    import h5py

    def string(group, name, text):
        group.create_dataset(name, data=text, dtype=h5py.string_dtype())

    def nxlog(group, name, values, unit, times_ns, **attrs):
        g = group.create_group(name)
        g.attrs['NX_class'] = 'NXlog'
        for k, v in attrs.items():
            g.attrs[k] = v
        t = g.create_dataset('time', data=np.asarray(times_ns, dtype=np.uint64), maxshape=(None,))
        t.attrs['units'], t.attrs['start'] = 'ns', '1970-01-01T00:00:00Z'
        v = g.create_dataset('value', data=np.asarray(values, dtype=np.float64), maxshape=(None,))
        v.attrs['units'] = unit
        for k in ('average_value', 'minimum_value', 'maximum_value'):
            d = g.create_dataset(k, data=np.float64(np.mean(values) if len(values) else 0.0))
            d.attrs['units'] = unit
        for k, dtype in (('alarm_severity', np.int16), ('alarm_time', np.uint64), ('connection_status', np.int16),
                         ('connection_status_time', np.uint64)):  # the extra series of the file writer (f144)
            g.create_dataset(k, data=np.zeros(2, dtype), maxshape=(None,))
        g.create_dataset('cue_index', data=np.zeros(3, np.int32), maxshape=(None,))
        return g

    def events(group, name):
        g = group.create_group(name)
        g.attrs.update({'NX_class': 'NXevent_data', 'source': 'caen', 'topic': 'synthetic', 'writer_module': 'ev44'})
        for k, dtype in (('event_id', np.int32), ('event_index', np.int64), ('event_time_offset', np.int32),
                         ('event_time_zero', np.uint64)):
            d = g.create_dataset(k, data=np.zeros(4, dtype), maxshape=(None,))  # stale content: must be replaced
            if k in ('event_time_offset', 'event_time_zero'):
                d.attrs['units'] = 'ns'
            if k == 'event_time_zero':
                d.attrs['start'] = '1970-01-01T00:00:00Z'
        g.create_dataset('cue_index', data=np.zeros(2, np.int32), maxshape=(None,))
        return g

    def translation(group, name, value, vector, depends_on='.', unit='m'):
        d = group.create_dataset(name, data=np.float32(value))
        d.attrs.update({'units': unit, 'vector': np.asarray(vector, np.float32), 'transformation_type': 'translation',
                        'depends_on': depends_on})
        return d

    import LokiOutput.NexusOutput as NO
    start_ns = NO.iso_to_ns(start_time)
    with h5py.File(path, 'w') as f:
        entry = f.create_group('entry')
        entry.attrs['NX_class'] = 'NXentry'
        string(entry, 'start_time', start_time)
        string(entry, 'end_time', '2026-10-26T07:53:18.798Z')
        string(entry, 'title', 'synthetic template')
        user = entry.create_group('user_Someone')
        user.attrs['NX_class'] = 'NXuser'
        string(user, 'name', 'Some One')
        inst = entry.create_group('instrument')
        inst.attrs['NX_class'] = 'NXinstrument'
        string(inst, 'name', 'LOKI')
        # detector carriage: an NXlog with several entries (the value at the template start is carriage_mm)
        car = inst.create_group('detector_carriage')
        car.attrs['NX_class'] = 'NXpositioner'
        tr = car.create_group('transformations')
        tr.attrs['NX_class'] = 'NXtransformations'
        translation(tr, 'detector_carriage_zero', 0.0, (0, 0, 1))
        times = start_ns + np.arange(carriage_entries) * 1_000_000_000 - (carriage_entries - 1) * 2_000_000_000
        values = np.linspace(carriage_mm - 100.0 * (carriage_entries - 1), carriage_mm, carriage_entries)
        values = np.concatenate([values, [carriage_mm + 500.0]])  # an entry after the start (ignored)
        times = np.concatenate([times, [start_ns + 3_600_000_000_000]])
        nxlog(car, 'value', values, 'mm', times, source='LOKI-DtCar1:MC-LinX-01:Mtr.RBV')
        # the carriage moves bank 0 along the carriage direction of the simulated geometry (as loki-geometry's files),
        # or along carriage_vector (e.g. (0, 0, 1), the ESS template of 2026)
        direction = np.array(helper.getCarriageDirection() if carriage_vector is None else carriage_vector, dtype=float)
        motion = nxlog(tr, 'motion', [], 'mm', [], depends_on='/entry/instrument/detector_carriage/transformations/detector_carriage_zero',
                       transformation_type='translation', vector=direction.astype(np.float32))
        # banks: bank 0 on the carriage (its positions at the carriage zero position: the simulated positions moved back
        # by the simulated carriage), the others with a fixed translation
        for bank in range(9):
            first, n = helper.getBankPixelOffset(bank), helper.getNumberOfPixels(bank)
            g = inst.create_group(f'loki_detector_{bank}')
            g.attrs['NX_class'] = 'NXdetector'
            p = positions[first:first + n].copy()
            tg = g.create_group('transformations')
            tg.attrs['NX_class'] = 'NXtransformations'
            if bank == 0:
                translation(tg, 'translation', 0.0, (0.1, 0.2, 0.3), depends_on=motion.name)
                p -= helper.getDetectorCarriage() / 1000.0 * direction  # the carriage motion adds it back
            else:
                shift = np.array([0.0, 0.0, 1.0])
                translation(tg, 'translation', 1.0, shift)
                p -= shift
            string(g, 'depends_on', f'/entry/instrument/loki_detector_{bank}/transformations/translation')
            g.create_dataset('detector_number', data=(first + 1 + np.arange(n)).astype(np.int32), compression='gzip')
            for axis, name in enumerate('xyz'):
                d = g.create_dataset(f'{name}_pixel_offset', data=p[:, axis].astype(np.float32), compression='gzip')
                d.attrs['units'] = 'm'
            shape = g.create_group('pixel_shape')
            shape.attrs['NX_class'] = 'NXcylindrical_geometry'
            v = shape.create_dataset('vertices', data=np.array([[0, 0, 0], [0, 0.003, 0], [-1.0 / pixels, 0, 0]],
                                                                np.float32))
            v.attrs['units'] = 'm'
            shape.create_dataset('cylinders', data=np.array([[0, 1, 2]], np.int32))
            events(g, 'detector_events')
        for i, z in enumerate((-16.8, -8.4, -2.04, 0.2, 0.0)):
            g = inst.create_group(f'beam_monitor_m{i}')
            g.attrs['NX_class'] = 'NXmonitor'
            string(g, 'name', f'beam_monitor_m{i}')
            tg = g.create_group('transformations')
            tg.attrs['NX_class'] = 'NXtransformations'
            translation(tg, f'trans_{16 + i}', abs(z), (0, 0, -1 if z < 0 else 1))
            string(g, 'depends_on', f'/entry/instrument/beam_monitor_m{i}/transformations/trans_{16 + i}')
            events(g, 'monitor_events')
        src = inst.create_group('source')
        src.attrs['NX_class'] = 'NXsource'
        string(src, 'depends_on', '.')
        string(src, 'name', 'accelerator')
        string(src, 'probe', 'proton')
        string(src, 'type', 'Spallation Neutron Source')
        nxlog(src, 'pulse_charge', np.arange(50, dtype=np.float64), 'uC', start_ns - 25 * 71_428_571 + np.arange(50) * 71_428_571)
        sample = entry.create_group('sample')
        sample.attrs['NX_class'] = 'NXsample'
        tg = sample.create_group('transformations')
        tg.attrs['NX_class'] = 'NXtransformations'
        translation(tg, 'trans_11', 0.0, (0, 0, 1))
        string(sample, 'depends_on', '/entry/sample/transformations/trans_11')
