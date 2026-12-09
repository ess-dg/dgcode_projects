import G4GeoLoki.LokiAimHelper as LokiAim
from Units import units
import numpy as np

def launch(geo, extra_generators=None, user_data=None):
    """The LOKI simulation with the geometry geo. extra_generators: event generators of other packages, {event_gen
    value: generator class}; user_data: {key: value} added to the user data (GRIFF metadata) of the output."""
    import G4Launcher
    launcher = G4Launcher()

    launcher.addParameterString('event_gen','')
    launcher.addParameterInt("analysis_straw_pixel_number", 256)
    launcher.addParameterBoolean('det_only',False)
    launcher.addParameterString('aiming_bank_id','') #aim only at a certain bank of group of banks(rear detector('rear'), mid-detector('mid), front detector('front))
    launcher.addParameterDouble("nominal_source_sample_distance_meters", 23.6) #origo of the Geant4 geometry
    launcher.addParameterDouble("gen_x_offset_meters", 0.0)

    ## McStas+Geant4 options ##
    launcher.addParameterString('input_file', '')

    ## Visualisation only options ##
    launcher.addParameterBoolean('primary_only',False)
    launcher.addParameterString('cone_view', 'no') # 'min' or 'max' Only for visual confirmation of the cone_opening_min_deg/cone_opening_deg angle for floodSource simulation
    launcher.addParameterBoolean('geantino', False) # use geantinos instead of neutrons (for visualisation)
    launcher.addParameterBoolean('gravity',False) # gravity for the neutrons (-y, 9.80665 m/s2; G4GravityHelper)
    ## Unused options ##
    # launcher.addParameterBoolean('addgeantinoes',False)

    #geometry:
    launcher.setGeo(geo)

    #generator:
    if launcher.getParameterString('event_gen')=='mcpl': #McStas+Geant4 simulation
        import G4MCPLPlugins.MCPLGen as Gen
        from LOKI import McplMetadata
        gen = Gen.create()
        if(launcher.getParameterString('input_file')):
          gen.input_file = launcher.getParameterString('input_file')
          for key, value in McplMetadata.user_data(gen.getParameterString('input_file')).items():
            launcher.setUserData(key, value)
          gen.allow_zero_weight = True  # McStas writes particles of weight 0 too

          mcplMeta = McplMetadata.read(gen.getParameterString('input_file'))
          #MCPLGen of simple-build-dgcode >= 2.1.0 divides the weights by the initial_ray_count of the file (McStas
          #weight_mode=1), so the Geant4 weights and the detection events are in n/s: recorded for McplMetadata.intensity
          def recordWeightNormalisation():
            divided = (gen.hasParameterBoolean('normalise_by_initial_ray_count')
                       and gen.getParameterBoolean('normalise_by_initial_ray_count')
                       and bool(mcplMeta.initial_ray_count))
            launcher.setUserData(McplMetadata.WEIGHTS_DIVIDED_BLOB, '1' if divided else '0')
          launcher.addPrePreInitHook(recordWeightNormalisation)
          #sample to MCPL plane distance: from the instrument file in the header (0.2 m if it is not there, older files)
          gen.dz_meter = mcplMeta.plane_distance_m if mcplMeta.plane_distance_m is not None else 0.2
          #the McStas settings of the file against this geometry (warnings only, see LOKI/McStasHandover.py)
          def checkMcStasSettings():
            from LOKI.McStasHandover import mcstas_handover_warnings
            geometry = launcher.getGeo()
            shifts = geometry.getParameterString('bank_shifts_mm')  # "bank:dx,dy,dz;..." (checked by the geometry)
            try:
              shiftedBanks = {int(item.split(':')[0]) for item in shifts.split(';') if item.strip()}
            except ValueError:
              shiftedBanks = set()  # a wrong value: the geometry reports it
            calibration = geometry.getParameterString('bank_calibration')
            settings = dict(
              detector_carriage_mm=geometry.getParameterDouble('detector_carriage_mm'),
              beamstop_id=geometry.getParameterInt('beamstop_id'),
              #(by its text: also the default calibration given by the path of its file)
              default_bank_calibration=(LokiAim.bankCalibrationText(calibration, '')
                                        == LokiAim.bankCalibrationText(LokiAim.DEFAULT_BANK_CALIBRATION, '')),
              bank0_shifted=0 in shiftedBanks)
            for warning in mcstas_handover_warnings(mcplMeta.parameter, mcplMeta.output, settings):
              print("LOKI Launcher WARNING: " + warning)
          launcher.addPrePreInitHook(checkMcStasSettings)

        gen.dx_meter = launcher.getParameterDouble('gen_x_offset_meters')
    elif launcher.getParameterString('event_gen')=='flood': #Flood source simulation
        from  LOKI.FloodSourceGen import FloodSourceGen as Gen
        ssd = launcher.getParameterDouble("nominal_source_sample_distance_meters")
        gen = Gen(ssd)
        gen.gen_x_offset_meters = launcher.getParameterDouble('gen_x_offset_meters')
        bankFilter = launcher.getParameterString('aiming_bank_id')
        if bankFilter != '':
          assert bankFilter in (*[str(i) for i in range(9)], '1234', '5678'), f"aiming_bank_id must be either [0,8], 1234 or 5678"
          if bankFilter == '1234': #mid banks
            angleRange = (3.5, 15.8)
          elif bankFilter == '5678': #front banks
            angleRange = (10.5, 49.6)
          else: #single banks [0,8]
            bankId = int(bankFilter)
            def aimAtBank(): #when the geometry parameters are final: the bank placement of the geometry in use
              geometry = launcher.getGeo()
              aimHelper = LokiAim.AimHelper(geometry.getParameterDouble('detector_carriage_mm')*units.mm,
                                            LokiAim.DEFAULT_NUMBER_OF_PIXELS_IN_STRAW, 9,
                                            geometry.getParameterString('bank_calibration'))
              bankCentre = aimHelper.getBankTransform(bankId)[1] #the centre of the bank volume
              launcher.getGen().ref_dir_x, launcher.getGen().ref_dir_y, launcher.getGen().ref_dir_z = np.array(bankCentre)/np.linalg.norm(bankCentre)
            launcher.addPrePreInitHook(aimAtBank)
            bankConeAngle = [5.07, 9.9, 4.9, 9.9, 4.9, 31.9, 20.9, 29.5, 22.1] #HARDCODED for now (nominal geometry)
            angleRange = (0, bankConeAngle[bankId])
          if launcher.getParameterString('cone_view')=='min': #only for visualisation!
            angleRange = (angleRange[0], 1.0001*angleRange[0])
          elif launcher.getParameterString('cone_view')=='max': #only for visualisation!
            angleRange = (0.9999*angleRange[1], angleRange[1])
          gen.cone_opening_min_deg, gen.cone_opening_deg = angleRange
        if launcher.getParameterBoolean('geantino') is True: #only for visualisation!
           gen.particle = 'geantino'
    elif launcher.getParameterString('event_gen')=='spheremodel':
        from  LOKI.SansSphereGen import SansSphereGen as Gen
        gen = Gen()
    elif launcher.getParameterString('event_gen')=='isotheta':
        from  LOKI.IsoThetaGen import IsoThetaGen as Gen
        gen = Gen()
    elif extra_generators and launcher.getParameterString('event_gen') in extra_generators:
        gen = extra_generators[launcher.getParameterString('event_gen')]()
    else:
        import G4StdGenerators.FlexGen as Gen
        gen = Gen.create()
        gen.particleName = 'geantino' if launcher.getParameterBoolean('geantino') else 'neutron'
        gen.neutron_wavelength_aangstrom = 3.0
        gen.momdir_spherical = True
        gen.randomize_polarangle = True
        gen.random_min_polarangle_deg = 0 #49.99
        gen.random_max_polarangle_deg =0.001  #50 #16.0
        gen.randomize_azimuthalangle = True
        gen.random_min_azimuthalangle_deg = 0 #20.0
        gen.random_max_azimuthalangle_deg = 360.0 #60

    launcher.setGen(gen)

    def addUserData():
      launcher.setUserData("analysis_straw_pixel_number", str(launcher.getParameterInt('analysis_straw_pixel_number')))
      launcher.setUserData("detector_carriage_mm", repr(launcher.getGeo().getParameterDouble("detector_carriage_mm")))
      launcher.setUserData("beamstop_id", str(launcher.getGeo().getParameterInt("beamstop_id")))
      # the bank placements (also written to the detection files of the analysis, checked by the LokiMantid scripts)
      bankPlacement = LokiAim.bankPlacementUserData(launcher.getGeo())
      for key, value in bankPlacement.items():
        launcher.setUserData(key, value)
      bankCalibration = bankPlacement["bank_calibration"]
      if bankCalibration != LokiAim.NOMINAL_BANK_CALIBRATION:
        print(f"NOTE: bank_calibration={bankCalibration}: the LokiMantid scripts (Mantid instrument definition) assume "
              f"the nominal geometry; use bank_calibration={LokiAim.NOMINAL_BANK_CALIBRATION} for simulations to be "
              f"processed with Mantid.")
      launcher.setUserData("aiming_bank_id", str(launcher.getParameterString('aiming_bank_id')))
      launcher.setUserData("nominal_source_sample_distance_meters", str(launcher.getParameterDouble('nominal_source_sample_distance_meters')))
      for key, value in (user_data or {}).items():
        launcher.setUserData(key, str(value))
      if(launcher.getGen().getName()=="LOKI.FloodSourceGen/FloodSourceGen"): #event_gen=flood
        launcher.setUserData("source_monitor_distance_meters", str(launcher.getGen().source_monitor_distance_meters))
        launcher.setUserData("sampling_cone_opening_deg", str(launcher.getGen().cone_opening_deg))
        launcher.setUserData("sampling_cone_opening_min_deg", str(launcher.getGen().cone_opening_min_deg))
        launcher.setUserData("neutron_wavelength_min_aangstrom", str(launcher.getGen().neutron_wavelength_min_aangstrom))
        launcher.setUserData("neutron_wavelength_max_aangstrom", str(launcher.getGen().neutron_wavelength_max_aangstrom))

    launcher.addPrePreInitHook(addUserData) #add userdata when all parameters are available

    #filter:
    if launcher.getParameterBoolean('primary_only'):
        import G4CollectFilters.StepFilterPrimary as F
        launcher.setFilter(F.create())

    #gravity
    if launcher.getParameterBoolean('gravity'):
        import G4GravityHelper.NeutronGravity as ng
        #No step limiter (steplim=0): the helper adds a G4StepLimiter after the initialisation, which segfaults when
        #G4NCrystal has replaced the hadronic elastic process of neutrons (NCrystal materials, as in this geometry)
        ng.enableNeutronGravity(launcher, steplim=0)

    # if launcher.getParameterBoolean('addgeantinoes'):
    #     import G4GeantinoInserter
    #     G4GeantinoInserter.install()

    if not launcher.getParameterBoolean('det_only'):
        launcher.setOutput('lokisim','REDUCED')
    else:
        griff_output_volumes = ["CountingGas","Converter"]
        import G4CollectFilters.StepFilterVolume
        f = G4CollectFilters.StepFilterVolume.create()
        f.volumeList = griff_output_volumes
        launcher.setFilter(f)
        launcher.setOutput('lokibcs_CountingGas_Converter','REDUCED')

    #launch:
    launcher.go()
