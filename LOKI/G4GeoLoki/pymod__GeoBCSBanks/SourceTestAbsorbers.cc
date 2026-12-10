// TEMPORARY ABSORBERS of the GeoBCSBanks geometry (see GeoBCS.hh): sheets of absorbing material taped on the detector
// banks during the AmBe source tests of the LOKI detector (October and November 2026), e.g. B4C or Mirrobor sheets
// casting shadows that show the readout mapping and the bank positions in the measured data. They are NOT parts of the
// instrument: they are only in the geometry when the parameters absorber_strips or absorber_plates give them (the
// catalogues of the tests: LokiCommissioning/AmBeSourceTests/data/<test>.toml). They are made of
// absorber_strip_material (default B4C), and the masking analysis counts them as absorbers (BcsBanks::isAbsorberVolume:
// the volume names BcsBanks::absorberStripName and absorberPlateName).
//
// An item: "bank,x1,y1,z1,x2,y2,z2,width,thickness[,distance[,on_pack]]" [mm]: the bank (an integer 0-8), two points in
// world coordinates for the calibrated position of the bank (a bank moved by bank_shifts_mm carries its absorbers
// along; for the rear bank (0) the points are given with the detector carriage at 0, and they move with the carriage
// along the carriage direction), the width and the thickness.
// - absorber_strips: on the front of a bank, the strip from point 1 to point 2; a 10th value > 0: inside the bank volume,
//   from point 1 to point 2 as given (not projected), else just in front of the bank volume.
// - absorber_plates: on the side face of a bank across the tubes nearest to the points; a 10th value (distance) > 0:
//   inside the bank volume (with an 11th value 1: on the outermost pack, parallel to the packs), else just outside it.

#include "GeoBCS.hh"
#include "G4Box.hh"
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <sstream>

namespace {
  const double absorberClearance = 0.5 * Units::mm;  // between an absorber in the world and the bank volume

  std::string trimmed(const std::string& text) {
    const auto first = text.find_first_not_of(" \t");
    if (first == std::string::npos)
      return "";
    return text.substr(first, text.find_last_not_of(" \t") - first + 1);
  }

  // a list of absorber items: ";"-separated items of 9 to maxValues comma-separated numbers (see AbsorberItem); an
  // invalid item is an error naming the parameter and the item
  std::vector<AbsorberItem> parseAbsorbers(const std::string& parameter, const std::string& text, size_t maxValues,
                                           const std::string& format) {
    std::vector<AbsorberItem> absorbers;
    for (const auto& rawItem : splitList(text, ';')) {
      const std::string item = trimmed(rawItem);
      if (item.empty())
        continue;
      auto fail = [&](const std::string& why) {
        throw std::runtime_error(parameter + ": item '" + item + "': " + why + " (expected " + format + ")");
      };
      std::vector<std::string> fields;
      std::stringstream numbers(item);
      for (std::string field; std::getline(numbers, field, ',');)
        fields.push_back(trimmed(field));
      if (fields.size() < 9 || fields.size() > maxValues)
        fail(std::to_string(fields.size()) + " values instead of 9 to " + std::to_string(maxValues));
      std::vector<double> values;
      for (const auto& field : fields) {
        std::size_t used = 0;
        double value = 0;
        try {
          value = std::stod(field, &used);
        }
        catch (const std::exception&) {
          used = 0;
        }
        if (field.empty() || used != field.size() || !std::isfinite(value))
          fail("'" + field + "' is not a number");
        values.push_back(value);
      }
      if (values[0] != std::floor(values[0]) || values[0] < 0 || values[0] > 8)
        fail("the bank '" + fields[0] + "' is not one of the banks 0-8");
      if (!(values[7] > 0) || !(values[8] > 0))
        fail("the width and the thickness must be positive");
      absorbers.push_back({static_cast<int>(values[0]), {values[1], values[2], values[3]}, {values[4], values[5], values[6]},
                           values[7], values[8], values.size() > 9 ? values[9] : 0.0, values.size() == 11 && values[10] > 0});
    }
    return absorbers;
  }

  // the bank face across the tubes nearest to the two points of an absorber (bank frame): +1 or -1
  double sideOfBank(const std::array<double,3>& p1, const std::array<double,3>& p2) {
    return (p1[1] + p2[1] > 0) ? 1.0 : -1.0;
  }

  // the pack of a bank nearest to its face across the tubes on this side
  int outermostPack(int bankId, double side) {
    int outermost = 0;
    for (int packNumber = 1; packNumber < BcsBanks::getNumberOfPacksByBankId(bankId); ++packNumber)
      if (side * BcsBanks::getPackPositionInBankFrame(bankId, packNumber)[1] >
          side * BcsBanks::getPackPositionInBankFrame(bankId, outermost)[1])
        outermost = packNumber;
    return outermost;
  }
}

std::vector<AbsorberItem> parseAbsorberStrips(const std::string& text) {
  return parseAbsorbers("absorber_strips", text, 10, "bank,x1,y1,z1,x2,y2,z2,width,thickness[,inside]");
}

std::vector<AbsorberItem> parseAbsorberPlates(const std::string& text) {
  return parseAbsorbers("absorber_plates", text, 11, "bank,x1,y1,z1,x2,y2,z2,width,thickness[,distance[,on_pack]]");
}

std::array<std::array<double,3>,2> GeoBCS::pointsInBankFrame(const AbsorberItem& item) const {
  std::array<double,3> p1 = item.p1, p2 = item.p2;
  std::array<double,3> move = {0.0, 0.0, 0.0};
  const auto shift = bankShifts.find(item.bankId);
  if (shift != bankShifts.end())
    move = shift->second;
  if (item.bankId == 0) {  // the points of the rear bank are given at carriage 0: they move with the carriage
    const auto& direction = banks->getBankCalibration().carriageDirection();
    for (int i = 0; i < 3; i++)
      move[i] += banks->getDetectorCarriage() * direction[i];
  }
  for (int i = 0; i < 3; i++) {
    p1[i] += move[i];
    p2[i] += move[i];
  }
  const BankTransform transform = banks->getBankTransform(item.bankId);
  return {{transform.toLocal(p1), transform.toLocal(p2)}};
}

// Absorber plates inside the bank volume, see absorber_plates (bank frame: x = depth, y = across the tubes)
void GeoBCS::placeAbsorberPlatesInBank(G4LogicalVolume* lvBank, int bankId) {
  for (const auto& plate : parseAbsorberPlates(getParameterString("absorber_plates"))) {
    if (plate.bankId != bankId || !plate.insideBank())
      continue;
    const auto [p1, p2] = pointsInBankFrame(plate);
    const double side = sideOfBank(p1, p2);
    if (plate.onPack) {
      placeAbsorberPlateOnPack(lvBank, plate, p1, p2, side);
      continue;
    }
    const double outer = side > 0 ? std::max(p1[1], p2[1]) : std::min(p1[1], p2[1]);  // the outermost of the points
    const double dx = p2[0] - p1[0], dz = p2[2] - p1[2];
    const double length = std::sqrt(dx * dx + dz * dz);
    auto rotation = new G4RotationMatrix();
    rotation->rotateY(-std::atan2(dx, dz));  // frame rotation: the inverse of the turn in the plane
    place(new G4Box(BcsBanks::absorberPlateName, 0.5 * plate.width, 0.5 * plate.thickness, 0.5 * length), getParameterMaterial("absorber_strip_material"),
          0.5 * (p1[0] + p2[0]), outer + side * plate.distance, 0.5 * (p1[2] + p2[2]), lvBank, BLACK, -7, 0, rotation);
    printf("GeoBCSBanks: absorber plate in bank %d, %g mm from the given points: %g x %g x %g mm, turned by %.1f deg from the tube direction\n",
           bankId, plate.distance, length, plate.width, plate.thickness, std::atan2(dx, dz) * 180 / M_PI);
  }
}

// A plate lying on the outer face of the outermost pack on this side, parallel to the (tilted) packs, this far from the
// face (the points are taken in the frame of that pack: x = depth, z = along the tubes)
void GeoBCS::placeAbsorberPlateOnPack(G4LogicalVolume* lvBank, const AbsorberItem& plate, const std::array<double,3>& p1,
                                      const std::array<double,3>& p2, double side) {
  const int bankId = plate.bankId;
  const int outermost = outermostPack(bankId, side);
  const auto pp = banks->getPackPositionInBankFrame(bankId, outermost);
  const G4ThreeVector packCentre(pp[0], pp[1], pp[2]);
  // packs are placed with this frame rotation (as in createBankLV): packFrame * (bank point - pack centre) = pack point
  const G4RotationMatrix packFrame(0, 0, banks->getPackRotation());
  const G4RotationMatrix packObject = packFrame.inverse();
  // the plate lies at a fixed height over the pack face: only x (depth) and z (along the tubes) of the points are used
  const G4ThreeVector q1 = packFrame * (G4ThreeVector(p1[0], p1[1], p1[2]) - packCentre);
  const G4ThreeVector q2 = packFrame * (G4ThreeVector(p2[0], p2[1], p2[2]) - packCentre);
  const double qx = q2.x() - q1.x(), qz = q2.z() - q1.z();
  const double length = std::sqrt(qx * qx + qz * qz);
  G4RotationMatrix inPlane;
  inPlane.rotateY(std::atan2(qx, qz));
  const G4ThreeVector centre = packCentre + packObject * G4ThreeVector(0.5 * (q1.x() + q2.x()),
      side * (0.5 * BcsPack::getPackBoxHeight() + plate.distance + 0.5 * plate.thickness), 0.5 * (q1.z() + q2.z()));
  place(new G4Box(BcsBanks::absorberPlateName, 0.5 * plate.width, 0.5 * plate.thickness, 0.5 * length), getParameterMaterial("absorber_strip_material"),
        centre.x(), centre.y(), centre.z(), lvBank, BLACK, -7, 0, new G4RotationMatrix((packObject * inPlane).inverse()));
  printf("GeoBCSBanks: absorber plate in bank %d on pack %d (parallel to the packs, %g mm from its face): %g x %g x %g mm, turned by %.1f deg from the tube direction\n",
         bankId, outermost, plate.distance, length, plate.width, plate.thickness, std::atan2(qx, qz) * 180 / M_PI);
}

// Absorber strips inside the bank volume (bank frame: x = depth): a box from the point 1 to the point 2 as given,
// its width across the centre line and parallel to the bank front, its thickness about along the depth
void GeoBCS::placeAbsorberStripsInBank(G4LogicalVolume* lvBank, int bankId) {
  for (const auto& strip : parseAbsorberStrips(getParameterString("absorber_strips"))) {
    if (strip.bankId != bankId || !strip.insideBank())
      continue;
    const auto [p1, p2] = pointsInBankFrame(strip);
    const G4ThreeVector a(p1[0], p1[1], p1[2]), b(p2[0], p2[1], p2[2]);
    const G4ThreeVector along = (b - a).unit();
    const G4ThreeVector across = G4ThreeVector(1, 0, 0).cross(along).unit();
    const G4ThreeVector normal = across.cross(along);
    const G4RotationMatrix objectRotation(normal, across, along);  // columns: the box axes in the bank frame (right-handed)
    const G4ThreeVector centre = 0.5 * (a + b);
    place(new G4Box(BcsBanks::absorberStripName, 0.5 * strip.thickness, 0.5 * strip.width, 0.5 * (b - a).mag()), getParameterMaterial("absorber_strip_material"),
          centre.x(), centre.y(), centre.z(), lvBank, BLACK, -6, 0, new G4RotationMatrix(objectRotation.inverse()));
    printf("GeoBCSBanks: absorber strip in bank %d: %g x %g x %g mm, depth %.1f to %.1f mm in the bank frame (tilted by %.1f deg from the bank front)\n",
           bankId, (b - a).mag(), strip.width, strip.thickness, a.x(), b.x(), std::asin(std::fabs(along.x())) * 180 / M_PI);
  }
}

// Absorber strips in front of the front face of a bank volume (in the world: taped over the structural masks and
// everything else inside the bank volume); bank frame: x = depth, y = across the tubes, z = along the tubes
void GeoBCS::placeAbsorberStripsOnBanks(G4LogicalVolume* lvWorld) {
  for (const auto& strip : parseAbsorberStrips(getParameterString("absorber_strips"))) {
    if (strip.insideBank())
      continue;  // placed by placeAbsorberStripsInBank
    const int bankId = strip.bankId;
    const BankTransform transform = banks->getBankTransform(bankId);
    const auto half = banks->getBankHalfSizeInBankFrame(bankId);
    const auto [p1, p2] = pointsInBankFrame(strip);
    const double dy = p2[1] - p1[1], dz = p2[2] - p1[2];
    const double length = std::sqrt(dy * dy + dz * dz);
    const double depth = -half[0] - absorberClearance - 0.5 * strip.thickness;  // just in front of the bank volume
    const auto position = transform.toGlobal({depth, 0.5 * (p1[1] + p2[1]), 0.5 * (p1[2] + p2[2])});
    // object rotation: the bank rotation, then the box z axis turned in the y-z plane to the strip direction
    G4RotationMatrix inPlane;
    inPlane.rotateX(std::atan2(-dy, dz));
    auto rotation = new G4RotationMatrix((toG4Rotation(transform) * inPlane).inverse());
    place(new G4Box(BcsBanks::absorberStripName, 0.5 * strip.thickness, 0.5 * strip.width, 0.5 * length), getParameterMaterial("absorber_strip_material"),
          position[0], position[1], position[2], lvWorld, BLACK, -6, 0, rotation);
    printf("GeoBCSBanks: absorber strip on bank %d: %g x %g x %g mm, %.1f mm in front of the tubes (in front of the bank volume)\n",
           bankId, length, strip.width, strip.thickness, BcsBanks::getTubeFrontPositionInBankFrame(bankId) - depth);
  }
}

// Absorber plates on a side face of a bank, outside the bank volume (in the world): a rectangle in the plane of the
// face (bank frame: x = depth, y = across the tubes, z = along the tubes), its centre line from point 1 to point 2
// (projected on the plane: along the tubes and in depth), turned in the plane accordingly
void GeoBCS::placeAbsorberPlatesOnBanks(G4LogicalVolume* lvWorld) {
  for (const auto& plate : parseAbsorberPlates(getParameterString("absorber_plates"))) {
    if (plate.insideBank())
      continue;  // placed by placeAbsorberPlatesInBank
    const int bankId = plate.bankId;
    const BankTransform transform = banks->getBankTransform(bankId);
    const auto half = banks->getBankHalfSizeInBankFrame(bankId);
    const auto [p1, p2] = pointsInBankFrame(plate);
    const double side = sideOfBank(p1, p2);
    const double dx = p2[0] - p1[0], dz = p2[2] - p1[2];
    const double length = std::sqrt(dx * dx + dz * dz);
    const std::array<double, 3> centre = {0.5 * (p1[0] + p2[0]), side * (half[1] + absorberClearance + 0.5 * plate.thickness), 0.5 * (p1[2] + p2[2])};
    const auto position = transform.toGlobal(centre);
    // object rotation: the bank rotation, then the box z axis turned in the face plane to the centre line
    G4RotationMatrix inPlane;
    inPlane.rotateY(std::atan2(dx, dz));
    auto rotation = new G4RotationMatrix((toG4Rotation(transform) * inPlane).inverse());
    place(new G4Box(BcsBanks::absorberPlateName, 0.5 * plate.width, 0.5 * plate.thickness, 0.5 * length),
          getParameterMaterial("absorber_strip_material"), position[0], position[1], position[2], lvWorld, BLACK, -7, 0, rotation);
    printf("GeoBCSBanks: absorber plate on bank %d (face %s of the bank volume, %.1f mm from the given points): %g x %g x %g mm, "
           "turned by %.1f deg from the tube direction, centre (%.1f, %.1f, %.1f) mm\n",
           bankId, side > 0 ? "+y" : "-y", side * half[1] - 0.5 * (p1[1] + p2[1]), length, plate.width, plate.thickness,
           std::atan2(dx, dz) * 180 / M_PI, position[0], position[1], position[2]);
  }
}
