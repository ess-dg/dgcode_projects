"""Positions in a NeXus file (the transformation chains, with numpy only) and the geometry consistency check.

  sb_lokioutput_nexusgeometry NEXUSFILE [DETECTIONFILE] [--detector-carriage MM --bank-calibration NAME]
                                        [--file-carriage MM] [--pixels-per-straw N]

The check compares, pixel id by pixel id, the pixel positions of a LoKI NeXus file (e.g. a measured file used as the
template of sb_lokioutput_writenexus: the pixel offsets of the file writer through the full transformation chain of
each bank) with the pixel centres of the simulated geometry (G4GeoLoki AimHelper: bank calibration, detector carriage
and pixels per straw, from the header of a detection file of the analysis or given with the options), and
prints the offsets per bank (median and maximum distance, median offset vector). The same pixel id must be the same
physical pixel: the check also tells which straw order (the LoKI readout order or its reverse) and which pixel order
along the straws fit the file best.

The transformation chains are resolved as scippnexus does (ess.reduce: value * vector; translation or rotation; the
offset attribute applied first; NXlog values: their entry at /entry/start_time if they have several, or --log-entry;
an empty NXlog of a transformation, e.g. detector_carriage/transformations/motion of the measured files, takes the
value of its positioner's `value` log, as sb_lokioutput_writenexus does: a workaround, EmptyCarriageLogFix.py): no
scipp needed.
"""
import posixpath

import numpy as np

STRAWS_PER_TUBE = 7
NUMBER_OF_BANKS = 9


def _text(value):
    if isinstance(value, bytes):
        return value.decode()
    if isinstance(value, np.ndarray) and value.shape == ():
        return _text(value[()])
    return str(value)


def _attr(obj, name, default=None):
    if name not in obj.attrs:
        return default
    value = obj.attrs[name]
    return _text(value) if isinstance(value, (bytes, str, np.bytes_)) else value


_LENGTH = {'m': 1.0, 'metre': 1.0, 'meter': 1.0, 'mm': 1e-3, 'cm': 1e-2, 'um': 1e-6, 'nm': 1e-9}
_ANGLE = {'rad': 1.0, 'radian': 1.0, 'radians': 1.0, 'deg': np.pi / 180, 'degree': np.pi / 180,
          'degrees': np.pi / 180}


def _translation(v):
    m = np.eye(4)
    m[:3, 3] = v
    return m


def _rotation(rotvec):
    """Rotation matrix of a rotation vector (angle [rad] * axis), Rodrigues."""
    angle = np.linalg.norm(rotvec)
    m = np.eye(4)
    if angle == 0.0:
        return m
    k = rotvec / angle
    kx = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    m[:3, :3] = np.eye(3) + np.sin(angle) * kx + (1 - np.cos(angle)) * kx @ kx
    return m


class ChainError(ValueError):
    pass


def log_value(group, entry=None):
    """The value of an NXlog with a single entry (or the given entry index), and its unit. An empty NXlog of a
    transformation: the value of the `value` NXlog of its positioner (a workaround, see EmptyCarriageLogFix.py)."""
    value = group['value']
    if value.shape[0] == 0:
        import LokiOutput.EmptyCarriageLogFix as EmptyCarriageLogFix
        source = EmptyCarriageLogFix.positioner_log(group)
        if source is not None:
            return log_value(source, entry)
        raise ChainError(f'{group.name}: empty NXlog in a transformation chain')
    if value.shape[0] > 1 and entry is None:
        entry = _entry_at_start(group)
        if entry is None:
            raise ChainError(f'{group.name}: time-dependent NXlog ({value.shape[0]} entries) in a transformation chain')
    return float(value[0 if value.shape[0] == 1 else entry]), _attr(value, 'units', '')


def _entry_at_start(group):
    """The entry of a time-dependent NXlog at the start of the run (its last entry not later than /entry/start_time,
    else its first), as sb_lokioutput_writenexus selects it; None without a start time."""
    f = group.file
    if '/entry/start_time' not in f or 'time' not in group:
        return None
    import LokiOutput.NexusOutput as NexusOutput
    start = NexusOutput.iso_to_ns(_text(f['/entry/start_time'][()]))
    before = np.flatnonzero(NexusOutput._time_ns(group['time']) <= start)
    return int(before[-1]) if before.size else 0


CARRIAGE = '/entry/instrument/detector_carriage/'


def transformation_matrix(obj, log_entry=None, carriage_mm=None):
    """The 4x4 matrix of one transformation (a dataset or an NXlog group), lengths in m. carriage_mm: the value of the
    NXlogs of the detector carriage (instead of the file's)."""
    kind = _attr(obj, 'transformation_type')
    if hasattr(obj, 'keys') and carriage_mm is not None and obj.name.startswith(CARRIAGE):
        value, unit = carriage_mm, 'mm'
    elif hasattr(obj, 'keys'):  # NXlog
        value, unit = log_value(obj, log_entry)
    else:
        value, unit = float(np.asarray(obj[()]).reshape(-1)[0]), _attr(obj, 'units', '')
    vector = np.asarray(obj.attrs['vector'], dtype=np.float64)
    if kind == 'translation':
        if unit not in _LENGTH:
            raise ChainError(f'{obj.name}: unknown length unit "{unit}"')
        m = _translation(value * _LENGTH[unit] * vector)
    elif kind == 'rotation':
        if unit not in _ANGLE:
            raise ChainError(f'{obj.name}: unknown angle unit "{unit}"')
        m = _rotation(value * _ANGLE[unit] * vector)
    else:
        raise ChainError(f'{obj.name}: transformation_type "{kind}"')
    if 'offset' in obj.attrs:
        offset = np.asarray(obj.attrs['offset'], dtype=np.float64)
        if np.any(offset) and 'offset_units' not in obj.attrs:  # (required by NeXus with an offset: no guessing)
            raise ChainError(f'{obj.name}: an offset without offset_units')
        offset_unit = _attr(obj, 'offset_units', 'm')
        if offset_unit not in _LENGTH:
            raise ChainError(f'{obj.name}: unknown offset_units "{offset_unit}"')
        m = m @ _translation(offset * _LENGTH[offset_unit])
    return m


def _resolve(base_group_path, path):
    return path if path.startswith('/') else posixpath.normpath(posixpath.join(base_group_path, path))


def chain(h5file, component_path):
    """The transformations of a component (its depends_on chain): a list of HDF5 paths, first applied last."""
    component = h5file[component_path]
    if 'depends_on' not in component:
        return []
    paths = []
    target = _text(component['depends_on'][()])
    base = component.name
    while target and target != '.':
        path = _resolve(base, target)
        if path in paths:
            raise ChainError(f'{component_path}: circular depends_on chain at {path}')
        if path not in h5file:
            raise ChainError(f'{component_path}: depends_on target {path} not in the file')
        paths.append(path)
        obj = h5file[path]
        target = _attr(obj, 'depends_on', '.')
        base = posixpath.dirname(path)
    return paths


def component_matrix(h5file, component_path, log_entry=None, carriage_mm=None):
    """The combined 4x4 matrix of a component's transformation chain (identity without depends_on)."""
    m = np.eye(4)
    for path in chain(h5file, component_path):
        m = m @ transformation_matrix(h5file[path], log_entry, carriage_mm)
    return m


def component_position(h5file, component_path, log_entry=None):
    """The position [m] of a component (its origin through the chain)."""
    return component_matrix(h5file, component_path, log_entry)[:3, 3].copy()


def pixel_positions(h5file, detector_path, log_entry=None, carriage_mm=None):
    """(detector_number, positions [m] (n, 3)) of an NXdetector: the pixel offsets through the transformation chain."""
    g = h5file[detector_path]
    offsets = []
    for axis in 'xyz':
        name = f'{axis}_pixel_offset'
        if name in g:
            offsets.append(np.asarray(g[name][()], dtype=np.float64).reshape(-1) * _LENGTH[_attr(g[name], 'units', 'm')])
        else:
            offsets.append(None)
    n = next(o.size for o in offsets if o is not None)
    local = np.stack([o if o is not None else np.zeros(n) for o in offsets], axis=1)
    m = component_matrix(h5file, detector_path, log_entry, carriage_mm)
    positions = local @ m[:3, :3].T + m[:3, 3]
    return np.asarray(g['detector_number'][()]).reshape(-1), positions


def simulated_pixel_positions(geometry):
    """The pixel centres [m] of the simulated geometry (pixel-id order) and its AimHelper; geometry: the dict of
    Hdf5Output (detector_carriage_mm, straw_pixel_number, bank_calibration, bank_calibration_text)."""
    import LokiOutput.Hdf5Output as Hdf5Output
    helper = Hdf5Output.aim_helper(geometry)
    return Hdf5Output.pixel_positions(helper, geometry['straw_pixel_number']), helper


def _orders(n, pixels):
    """Alternative orders of the pixel ids of a bank: index arrays mapping our local index to the other convention."""
    local = np.arange(n)
    pixel = local % pixels
    straw = local // pixels % STRAWS_PER_TUBE
    tube = local // (pixels * STRAWS_PER_TUBE)
    def index(t, s, p):
        return (t * STRAWS_PER_TUBE + s) * pixels + p
    return {'as is': local,
            'straws reversed': index(tube, STRAWS_PER_TUBE - 1 - straw, pixel),
            'pixels reversed': index(tube, straw, pixels - 1 - pixel),
            'straws and pixels reversed': index(tube, STRAWS_PER_TUBE - 1 - straw, pixels - 1 - pixel)}


def compare(h5file, geometry, instrument='/entry/instrument', log_entry=None, carriage_mm=None, out=print):
    """Compare the pixel positions of the banks of a NeXus file with the simulated geometry; prints a table and
    returns {bank: dict(n, median, max, median_vector, best_order, orders)} (distances in m)."""
    simulated, helper = simulated_pixel_positions(geometry)
    pixels = geometry['straw_pixel_number']
    results = {}
    out(f'Geometry check: {h5file.filename} vs the simulated geometry (bank_calibration '
        f'{geometry["bank_calibration"]}, detector_carriage_mm {geometry["detector_carriage_mm"]:g}, '
        f'{pixels} pixels per straw); offsets = file - simulation, per pixel id')
    out(f'  {"bank":>4} {"pixels":>8} {"first id":>9} {"median [mm]":>11} {"max [mm]":>9}   median offset x, y, z [mm]'
        '   best order (median [mm] of the alternatives)')
    for bank in range(NUMBER_OF_BANKS):
        path = f'{instrument}/loki_detector_{bank}'
        if path not in h5file:
            out(f'  {bank:>4}  not in the file')
            continue
        try:
            numbers, positions = pixel_positions(h5file, path, log_entry, carriage_mm)
        except ChainError as error:
            out(f'  {bank:>4}  ERROR: {error}')
            continue
        first, n = helper.getBankPixelOffset(bank), helper.getNumberOfPixels(bank)
        if numbers.size != n or not np.array_equal(numbers, first + 1 + np.arange(n)):
            out(f'  {bank:>4}  detector_number is not {first + 1}..{first + n} (the pixel ids of the simulation + 1): '
                f'{numbers.size} pixels, {numbers.min()}..{numbers.max()}')
            continue
        sim = simulated[first:first + n]
        medians = {}
        for name, index in _orders(n, pixels).items():
            medians[name] = float(np.median(np.linalg.norm(positions[index] - sim, axis=1)))
        delta = positions - sim
        distance = np.linalg.norm(delta, axis=1)
        best = min(medians, key=medians.get)
        results[bank] = dict(n=n, median=float(np.median(distance)), max=float(distance.max()),
                             median_vector=np.median(delta, axis=0), best_order=best, orders=medians)
        others = ', '.join(f'{k}: {v * 1e3:.1f}' for k, v in medians.items() if k != 'as is')
        out(f'  {bank:>4} {n:>8} {first + 1:>9} {np.median(distance) * 1e3:>11.2f} {distance.max() * 1e3:>9.2f}   '
            + ', '.join(f'{c * 1e3:7.2f}' for c in np.median(delta, axis=0))
            + f'   {best} ({others})')
    return results


def geometry_from_detection_file(path):
    """The simulated geometry recorded in the header of a detection file (Hdf5Output geometry dict)."""
    import LOKI.McplMetadata as McplMetadata
    meta = McplMetadata.read(path)
    g = meta.geant4
    missing = [k for k in ('detector_carriage_mm', 'analysis_straw_pixel_number', 'bank_calibration') if k not in g]
    if missing:
        raise ValueError(f'{path}: no {", ".join(missing)} in the header (not a detection file of the LOKI analysis?)')
    return dict(detector_carriage_mm=float(g['detector_carriage_mm']),
                straw_pixel_number=int(g['analysis_straw_pixel_number']),
                bank_calibration=g['bank_calibration'], bank_calibration_text=g.get('bank_calibration_text', ''))


def given_geometry(detector_carriage_mm, bank_calibration, pixels_per_straw):
    import G4GeoLoki.LokiAimHelper as LokiAim
    return dict(detector_carriage_mm=float(detector_carriage_mm), straw_pixel_number=int(pixels_per_straw),
                bank_calibration=bank_calibration,
                bank_calibration_text=LokiAim.bankCalibrationText(bank_calibration, ''))


def main(argv=None):
    import argparse
    import h5py
    parser = argparse.ArgumentParser(prog='sb_lokioutput_nexusgeometry', description=__doc__.split('\n')[0],
                                     formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    parser.add_argument('nexusfile', help='a LoKI NeXus file (e.g. a measured file or a stripped template)')
    parser.add_argument('detectionfile', nargs='?', help='a detection file of the analysis (its recorded geometry)')
    parser.add_argument('--detector-carriage', type=float, metavar='MM', help='the simulated geometry: '
                        'detector_carriage_mm (instead of a detection file)')
    parser.add_argument('--bank-calibration', default=None, metavar='NAME', help='the simulated geometry: bank_calibration')
    parser.add_argument('--pixels-per-straw', type=int, default=512, help='the simulated geometry (default 512)')
    parser.add_argument('--file-carriage', type=float, default=None, metavar='MM',
                        help='the detector carriage of the NeXus file (all its NXlogs) for its positions (default: the '
                             'file value)')
    parser.add_argument('--log-entry', type=int, default=None, metavar='I',
                        help='the entry of time-dependent NXlogs in the transformation chains (default: the entry at the run start)')
    args = parser.parse_args(argv)
    if args.detectionfile:
        geometry = geometry_from_detection_file(args.detectionfile)
    elif args.detector_carriage is not None and args.bank_calibration:
        geometry = given_geometry(args.detector_carriage, args.bank_calibration, args.pixels_per_straw)
    else:
        parser.error('give a detection file or --detector-carriage and --bank-calibration')
    with h5py.File(args.nexusfile, 'r') as f:
        compare(f, geometry, log_entry=args.log_entry, carriage_mm=args.file_carriage)


if __name__ == '__main__':
    main()
