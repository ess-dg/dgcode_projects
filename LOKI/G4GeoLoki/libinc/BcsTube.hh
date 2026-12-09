#ifndef G4GeoLoki_BcsTube_hh
#define G4GeoLoki_BcsTube_hh

#include "G4Materials/NamedMaterialProvider.hh"
#include <string>

class BcsTube {
public:
  /// The tube (CAD part SI-7615-061; variants _02: 1.2 m, _04: 0.5 m, the 1.0 m variant not in the CAD files at hand)
  static const std::string tubeWallName; // "TubeWall-SI-7615-061"

    /// materials ///
  static G4Material* tubeWallMaterial;
  static G4Material* tubeInnerGas;
  static G4Material* strawWallMaterial;
  static G4Material* converterMaterial;
  static G4Material* countingGas;

    /// straw ///
  static double getStrawOuterRadius();
  static double getStrawInnerRadius();
  static double getStrawWallThickness();

  static double getFrontTubeConverterThickness();
  static double getBackTubeConverterThickness();

    /// tube ///
  static double getTubeOuterRadius();
  static double getTubeInnerRadius();

  static double getStrawPositionX(const int strawId);
  static double getStrawPositionY(const int strawId);
  // Straw position by LoKI straw id (the straw number of the readout and the pixel ids): the LoKI readout numbers
  // the straws of a tube in the opposite order to strawPositionsInTube, straw id s sits where the table puts straw
  // 6 - s (a 180 deg turn of the hexagon about the tube axis; the same in all tubes, found in the AmBe source tests
  // of October 2026). Used by the LOKI geometry and AimHelper; the Larmor models keep the table order.
  static double getLokiStrawPositionX(const int strawId);
  static double getLokiStrawPositionY(const int strawId);

private:
  const static double strawOuterRadius;
  const static double strawWallThickness;

  const static double frontTubeConverterThickness;
  const static double backTubeConverterThickness;

  const static double tubeOuterRadius;
  const static double tubeWallThickness;

  const static double strawPositionsInTube[7][2];
  const static double strawStrawDistance;
};

#endif
