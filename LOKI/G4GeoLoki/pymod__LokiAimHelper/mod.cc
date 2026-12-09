#include "sbldpy/sbldpy.hh"
#include "G4GeoLoki/AimHelper.hh"
#include "G4GeoLoki/BcsBanks.hh"
#include "G4GeoLoki/BcsTube.hh"

//Private module used by the LokiAimHelper Python module (which provides the
//default values of the constructor arguments).

namespace {
  using T3 = std::array<double,3>;
}

SBLDPY_MODULE( _LokiAimHelper )
{
  // the bank calibration names (see G4GeoLoki/BankCalibration.hh)
  m.def( "nominal_bank_calibration", []() { return BankCalibration::nominalName; } );
  m.def( "default_bank_calibration", []() { return BankCalibration::defaultName; } );
  m.def( "default_number_of_pixels_in_straw", []() { return std::int64_t( PixelatedBanks::defaultNumberOfPixelsInStraw ); } );
  // the text of a bank calibration file ("" for the nominal geometry), with the banks shifted by bank_shifts_mm
  // ("bank:dx,dy,dz;..." [mm], see BankCalibration::shifted); throws for an unknown name or a wrong shift (the default
  // shifts="" is given in LokiAimHelper.py)
  m.def( "bankCalibrationText", []( const std::string& name, const std::string& shifts )
         { return BankCalibration::load( name ).shifted( shifts ).text(); }, { "name", "shifts" } );
  // the volume names of the geometry that analyses look for (see BcsBanks::getAbsorberVolumeNames); sbldpy can not
  // return a std::vector<std::string>, so the names are given by index (the list is built in LokiAimHelper.py)
  m.def( "number_of_absorber_volume_names", []() { return std::int64_t( BcsBanks::getAbsorberVolumeNames().size() ); } );
  m.def( "absorber_volume_name", []( std::int64_t i ) { return BcsBanks::getAbsorberVolumeNames().at( i ); }, { "i" } );
  m.def( "tube_wall_name", []() { return BcsTube::tubeWallName; } );

  m.add_class<AimHelper>( "AimHelper" )
    .def_init<double, std::int64_t, std::int64_t, std::string>( { "detectorCarriage", "strawPixelNumber",
                                                                  "numberOfBanks", "bankCalibration" } )
    .def( "getPixelCentreCoordinates", []( const AimHelper& a, std::int64_t pixelId )
    {
      auto xyz = a.getPixelCentreCoordinates( pixelId );
      return T3{ std::get<0>( xyz ), std::get<1>( xyz ), std::get<2>( xyz ) };
    }, { "pixelId" } )
    .def( "getTotalNumberOfPixels", []( const AimHelper& a ) { return a.getTotalNumberOfPixels(); } )
    .def( "getNumberOfPixels", []( const AimHelper& a, std::int64_t bankId ) { return a.getNumberOfPixels( bankId ); },
          { "bankId" } )
    .def( "getBankPixelOffset", []( const AimHelper& a, std::int64_t bankId ) { return a.getBankPixelOffset( bankId ); },
          { "bankId" } )
    .def( "getNumberOfPixelsInStraw", []( const AimHelper& a, std::int64_t bankId )
          { return a.getNumberOfPixelsInStraw( bankId ); }, { "bankId" } )
    // ((rotation rows), (translation)): p_world = rotation * p_bank + translation [mm]
    .def( "getBankTransform", []( const AimHelper& a, std::int64_t bankId )
    {
      const auto t = a.getBankTransform( bankId );
      return std::make_pair( t.rotation, t.translation );
    }, { "bankId" } )
    // the detector carriage position [mm], the front face centre of the rear bank and the beamstop centre (world, [mm])
    .def( "getDetectorCarriage", []( const AimHelper& a ) { return a.getDetectorCarriage(); } )
    .def( "getRearBankFrontFaceCentre", []( const AimHelper& a ) { return a.getRearBankFrontFaceCentre(); } )
    .def( "getBeamstopPosition", []( const AimHelper& a ) { return a.getBeamstopPosition(); } )
    .def( "getCarriageDirection", []( const AimHelper& a ) { return a.getBankCalibration().carriageDirection(); } )
    .def( "getBankCalibrationName", []( const AimHelper& a ) { return a.getBankCalibration().name(); } )
    .def( "isBankCalibrated", []( const AimHelper& a, std::int64_t bankId ) { return a.isBankCalibrated( bankId ); },
          { "bankId" } )
    .def( "dumpInfo", []( const AimHelper& a ) { a.dumpInfo(); } )
    .def( "getBankId", []( const AimHelper& a, std::int64_t pixelId ) { return a.getBankId( pixelId ); }, { "pixelId" } )
    .def_static( "getPackId", []( std::int64_t bankId, std::int64_t tubeId ) { return AimHelper::getPackId( bankId, tubeId ); },
                 { "bankId", "tubeId" } )
    .def( "getTubeId", []( const AimHelper& a, std::int64_t pixelId, std::int64_t bankId )
          { return a.getTubeId( pixelId, bankId ); }, { "pixelId", "bankId" } )
    .def( "getStrawId", []( const AimHelper& a, std::int64_t pixelId, std::int64_t bankId, std::int64_t tubeId )
          { return a.getStrawId( pixelId, bankId, tubeId ); }, { "pixelId", "bankId", "tubeId" } );
}
