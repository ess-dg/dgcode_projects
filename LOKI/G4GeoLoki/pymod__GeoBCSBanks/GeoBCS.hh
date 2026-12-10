#ifndef G4GeoLoki_GeoBCSBanks_GeoBCS_hh
#define G4GeoLoki_GeoBCSBanks_GeoBCS_hh

// The geometry module GeoBCSBanks of the LOKI detector (the class GeoBCS), in three source files:
//   geometry_module.cc             the parameters, the detector banks (packs, tubes, the design B4C masks, the beamstop,
//                                  the rear calibration mask), the world and the optional vacuum tank
//   SourceTestAbsorbers.cc         TEMPORARY absorber sheets (absorber_strips, absorber_plates): the sheets taped on the
//                                  banks for the AmBe source tests, not parts of the instrument
//   CalibrationMasksFromPhotos.cc  the calibration masks of the banks 1-8 (calibration_masks): placeholders from photos,
//                                  NOT based on CAD models or technical drawings

#include "G4Interfaces/GeoConstructBase.hh"
#include "G4GeoLoki/BcsBanks.hh"
#include "G4RotationMatrix.hh"
#include "G4ThreeVector.hh"
#include <array>
#include <map>
#include <string>
#include <vector>

// an item of absorber_strips or absorber_plates: bank,x1,y1,z1,x2,y2,z2,width,thickness[,distance[,on_pack]]
struct AbsorberItem {
  int bankId;
  std::array<double,3> p1, p2;  // [mm] world frame, for the calibrated position of the bank (bank 0: at carriage 0)
  double width, thickness;
  double distance;              // the 10th value (0 if not given); > 0: inside the bank volume
  bool onPack;                  // the 11th value (plates)
  bool insideBank() const { return distance > 0; }
};

// an item of calibration_masks: bank:number_of_slits[:across_mm[:gap_mm]] (across or gap -1 when not given: the default)
struct CalibrationMaskItem { int slits; double acrossMm; double gapMm; };

// the parameters of the absorbers and of the calibration masks of banks 1-8 (std::runtime_error for an invalid value,
// naming the parameter and the item)
std::vector<AbsorberItem> parseAbsorberStrips(const std::string& text);
std::vector<AbsorberItem> parseAbsorberPlates(const std::string& text);
std::map<int, CalibrationMaskItem> parseCalibrationMasks(const std::string& text);

// the non-empty items of a list separated by sep
std::vector<std::string> splitList(const std::string& text, char sep);

// object rotation of a bank (the columns are the bank-local axes in the world)
inline G4RotationMatrix toG4Rotation(const BankTransform& transform) {
  const auto& R = transform.rotation;
  return G4RotationMatrix(G4ThreeVector(R[0][0], R[1][0], R[2][0]),
                          G4ThreeVector(R[0][1], R[1][1], R[2][1]),
                          G4ThreeVector(R[0][2], R[1][2], R[2][2]));
}

class GeoBCS : public G4Interfaces::GeoConstructBase
{
public:
  GeoBCS();
  virtual ~GeoBCS(){}
  virtual G4VPhysicalVolume* Construct();

protected:
  virtual bool validateParameters();
private:
  BcsBanks* banks;
  std::map<int, std::array<double,3>> bankShifts;  // bank_shifts_mm
  //Functions
  G4LogicalVolume * createTubeLV(double converter_thickness, double straw_length);
  G4LogicalVolume * createPackBoxLV(int bankId, int packNumber);
  G4LogicalVolume * createBankLV(int bankId);
  G4LogicalVolume * createTriangularMaskLV(int maskId);
  bool hasBoronMasks(int bankId);
  // an id listed for the bank in a parameter of the format "bank:id,id;bank:..." (checked by validateParameters)
  bool isListed(const std::string& parameter, int bankId, int id);
  void placeRearCalibrationMask(G4LogicalVolume* lvBank);
  void placeSourceCylinder(G4LogicalVolume* lvWorld, G4Material* material);
  void placeVacuumTank(G4LogicalVolume* lvWorld);
  void highlightComponents();

  // CalibrationMasksFromPhotos.cc
  void placeCalibrationMask(G4LogicalVolume* lvBank, int bankId, int nSlits, double across, double gapOverride);

  // SourceTestAbsorbers.cc
  // the end points of an absorber in the frame of its bank (a shifted bank carries its absorbers along; the points of
  // the rear bank are given at carriage 0 and move with it along the carriage direction)
  std::array<std::array<double,3>,2> pointsInBankFrame(const AbsorberItem& item) const;
  void placeAbsorberPlatesInBank(G4LogicalVolume* lvBank, int bankId);
  void placeAbsorberPlateOnPack(G4LogicalVolume* lvBank, const AbsorberItem& plate, const std::array<double,3>& p1,
                                const std::array<double,3>& p2, double side);
  void placeAbsorberStripsInBank(G4LogicalVolume* lvBank, int bankId);
  void placeAbsorberStripsOnBanks(G4LogicalVolume* lvWorld);
  void placeAbsorberPlatesOnBanks(G4LogicalVolume* lvWorld);
};

#endif
