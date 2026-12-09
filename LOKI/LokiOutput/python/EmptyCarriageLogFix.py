"""WORKAROUND for the empty detector carriage log of measured LoKI NeXus files (to be removed, see below).

In the measured files of the 2026 detector tests before run 370 (the file writer configuration of September and October
2026), the NXlog detector_carriage/transformations/motion of the transformation chain of the rear bank is EMPTY; the
carriage readback is logged in detector_carriage/value instead. A reader gets no position for the rear bank from such a
chain (scippnexus: an empty time series; esssans: "Transform is time-dependent ... but no filter is provided").

Here an empty NXlog of a transformation takes the value of the `value` NXlog of its positioner (the group the
NXtransformations group belongs to):
- fill_empty_transformation_logs: sb_lokioutput_writenexus writes that value into such logs of the output file (a file
  made from such a template then has a complete chain);
- positioner_log: NexusGeometry.log_value (sb_lokioutput_nexusgeometry) reads it from there.

REMOVE this module (and its two calls in NexusOutput.py and NexusGeometry.py) when no template or checked file has empty
NXlogs in its transformation chains any more: the files written since November 2026 (run 370 on) link the rear bank to
detector_carriage/value themselves. (For measured files, loki-geometry's loki_geometry.nexus_empty_carriage_fix re-links
the chain instead.)
"""


def _nx_class(obj):
    value = obj.attrs.get('NX_class', '')
    return value.decode() if isinstance(value, bytes) else str(value)


def positioner_log(group):
    """For an empty NXlog of a transformation: the `value` NXlog of its positioner, or None."""
    parent = group.parent.parent if _nx_class(group.parent) == 'NXtransformations' else group.parent
    source = parent.get('value')
    if source is not None and hasattr(source, 'keys') and source.name != group.name and 'value' in source:
        return source
    return None


def fill_empty_transformation_logs(f, out=print):
    """Empty NXlogs of transformations of the file f: the value of the `value` NXlog of their positioner (else they stay
    empty: an error if the reduction needs them)."""
    import h5py
    import LokiOutput.NexusOutput as NexusOutput
    empty = []
    def visit(name, obj):
        if isinstance(obj, h5py.Group) and _nx_class(obj) == 'NXlog' and 'transformation_type' in obj.attrs:
            if 'value' in obj and obj['value'].shape[0] == 0:
                empty.append(obj.name)
    f.visititems(visit)
    for path in empty:
        group = f[path]
        source = positioner_log(group)
        if source is not None and source['value'].shape[0] == 1:
            value = float(source['value'][0])
            unit = source['value'].attrs.get('units', '')
            unit = unit.decode() if isinstance(unit, bytes) else str(unit)
            NexusOutput.set_log_value(group, value, unit, NexusOutput._start_ns(f))
            out(f'  {path}: empty NXlog of a transformation: set to {value:g} {unit} (from {source.name})')
        else:
            out(f'  NOTE: {path}: empty NXlog of a transformation, no value for it (fine unless the reduction uses it)')
