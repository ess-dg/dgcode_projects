"""The checks of a McStas MCPL file (LOKI_main.instr of the DMSC instrument models) against the Geant4 simulation that
reads it (used by the LOKI Launcher). They only WARN: a mismatch gives a simulation that is valid in itself, but not the
one of the McStas settings.

mcstas_handover_warnings(parameter, output, geometry) -> list of warning texts:
  parameter(name): the McStas instrument parameter of the file (None if it is not recorded), McplMetadata.parameter
  output: 'rear' or 'frontmid' (the MCPL_output of the file), None if unknown
  geometry: a dict with the Geant4 geometry settings 'detector_carriage_mm', 'beamstop_id',
            'default_bank_calibration' (bool) and 'bank0_shifted' (bool)

1. Rear bank file of the earlier McStas model (reardet / beamstop parameters): it always had a beamstop on the beam axis,
   not on the detector carriage of the surveyed geometry.
2. Rear bank file made with a beamstop (beamstop_id > 0): the McStas beamstop is placed for the surveyed rear bank at its
   detector_carriage_mm (the default bank calibration, no bank shifts): the Geant4 geometry must be the same, else
   neutrons are missing next to the Geant4 beamstop. Without a McStas beamstop the rear bank file does not depend on the
   carriage.
3. Polymer coil sample (sampletype 20) without aiming (not both sample_aim_aw and sample_aim_ah > 0: the SasView components
   aim at the angular box only if both are set), both files: it scatters towards a target at the rear bank, so the files
   depend on detector_carriage_mm. (With aiming the box is centred on the rear bank too, but it is much larger than the
   scattering: a carriage change moves it by about 1 mrad, without effect.)
"""


def mcstas_handover_warnings(parameter, output, geometry):
    warnings = []
    carriage = geometry['detector_carriage_mm']
    if output == 'rear' and parameter('beamstop_id') is None and parameter('reardet') is not None:
        warnings.append(f"the MCPL file comes from an earlier McStas model (reardet={parameter('reardet')}, "
                        f"beamstop={parameter('beamstop')}): its beamstop removed the neutrons hitting it on the beam axis, "
                        "which is not where this geometry has its rear bank and beamstop")
    mcstas_beamstop = parameter('beamstop_id')
    if output == 'rear' and mcstas_beamstop:
        differences = []
        for name, value in (('detector_carriage_mm', carriage), ('beamstop_id', geometry['beamstop_id'])):
            mcstas_value = parameter(name)
            if mcstas_value is None or float(mcstas_value) != float(value):
                differences.append(f"{name}={value} (McStas: {mcstas_value})")
        if not geometry['default_bank_calibration']:
            differences.append("bank_calibration (McStas: the beamstop of the default bank calibration)")
        if geometry['bank0_shifted']:
            differences.append("bank_shifts_mm of bank 0 (the rear bank and its beamstop are moved; McStas: not moved)")
        if differences:
            warnings.append("the McStas simulation of the MCPL file removed the neutrons hitting its beamstop "
                            f"(beamstop_id={mcstas_beamstop}), placed for another rear bank than this geometry: "
                            + ", ".join(differences))
    aimed = (parameter('sample_aim_aw') or 0) > 0 and (parameter('sample_aim_ah') or 0) > 0
    if parameter('sampletype') == 20 and not aimed:
        mcstas_carriage = parameter('detector_carriage_mm')
        if mcstas_carriage is None or float(mcstas_carriage) != float(carriage):
            warnings.append(f"the polymer coil sample (sampletype=20, no aiming) of the MCPL file scattered towards the rear "
                            f"bank at detector_carriage_mm={mcstas_carriage}, this geometry has detector_carriage_mm="
                            f"{carriage}: the scattering in the file is not the one of this carriage position")
    return warnings
