import G4GeoLoki.LokiAimHelper as LokiAim

def launch(geo):
    import G4Launcher
    launcher = G4Launcher()

    launcher.addParameterInt("analysis_straw_pixel_number", 256)
    launcher.addParameterDouble("gen_x_offset_meters", 0.0)
    launcher.addParameterDouble("gen_y_offset_meters", 0.0)
    launcher.addParameterBoolean('masking_only',False)
    launcher.addParameterInt('aiming_bank_id',-1) #aim only at a certain bank
    # gravity for neutrons (default; particle_type=neutron, with the empty physics list: no interactions): G4GravityHelper,
    # and the generator aims along the parabola (gravity_aiming); gravity=no for geantinos
    launcher.addParameterBoolean('gravity',True)
    # masking rule of the analysis: "aimed" (a pixel is seen only if the particle aimed at it reaches its straw
    # unabsorbed; conservative: with the corner aim points, partially lit pixels are masked) or "any" (old: a pixel is
    # seen if any particle enters it unabsorbed)
    launcher.addParameterString('masking_rule', 'aimed')

    #physics: none by default (the neutrons only fly, under gravity, through the geometry; -l overrides)
    launcher.setPhysicsList('PL_Empty')

    #geometry:
    launcher.setGeo(geo)

    #generator:
    from LokiMasking.MaskingSourceGen import MaskingSourceGen as Gen
    gen = Gen()
    gen.exposeParameter("detector_carriage_mm",geo,"geo_detector_carriage_mm")
    gen.gen_x_offset_meters = launcher.getParameterDouble('gen_x_offset_meters')
    gen.gen_y_offset_meters = launcher.getParameterDouble('gen_y_offset_meters')
    gen.aiming_bank_id = launcher.getParameterInt('aiming_bank_id')
    if geo.hasParameterString("bank_calibration"):
        gen.exposeParameter("bank_calibration",geo,"geo_bank_calibration") #aim at the pixels of the calibrated banks
    launcher.setGen(gen)

    if launcher.getParameterBoolean('gravity'):
        gen.gravity_aiming = True # the generator checks that particle_type=neutron (gravity_aiming=no: straight aiming, for tests)
        import LOKI.GravityCheck
        LOKI.GravityCheck.require_neutron_gravity()
        import G4GravityHelper.NeutronGravity as ng
        ng.enableNeutronGravity(launcher) # as in the LOKI Launcher: 9.80665 m/s2 along -y, neutron step limit 10 mm

    def addUserData():
      launcher.setUserData("analysis_straw_pixel_number", str(launcher.getParameterInt('analysis_straw_pixel_number')))
      launcher.setUserData("detector_carriage_mm", repr(launcher.getGeo().getParameterDouble("detector_carriage_mm")))
      launcher.setUserData("aiming_bank_id", str(launcher.getParameterInt('aiming_bank_id')))
      launcher.setUserData("masking_rule", launcher.getParameterString('masking_rule'))
      launcher.setUserData("aiming_straw_pixel_number", str(gen.aiming_straw_pixel_number))
      for key, value in LokiAim.bankPlacementUserData(launcher.getGeo()).items():
        launcher.setUserData(key, value)

    launcher.addPrePreInitHook(addUserData) #add userdata when all parameters are available

    #filter:
    if not launcher.getParameterBoolean('masking_only'):#TODO reduced material list should be the default
        launcher.setOutput('loki_masking','REDUCED')
    else:
        # the converters and every absorbing volume (masks, beamstop, pack panels, rear calibration paint; the names
        # from G4GeoLoki: BcsBanks::getAbsorberVolumeNames)
        griff_output_volumes = ["Converter", *LokiAim.absorberVolumeNames()]
        import G4CollectFilters.StepFilterVolume
        f = G4CollectFilters.StepFilterVolume.create()
        f.volumeList = griff_output_volumes
        launcher.setFilter(f)
        launcher.setOutput('loki_masking','REDUCED')

    #launch:
    launcher.go()
