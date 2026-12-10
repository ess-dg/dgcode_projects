// CALIBRATION MASKS OF THE BANKS 1-8 of the GeoBCSBanks geometry (see GeoBCS.hh), parameter calibration_masks.
//
// NOT based on CAD models or technical drawings: these masks were mounted on the banks 1, 3, 4, 6, 7, 8 (and 2) for the
// detector test of November 2026, before their drawings were available. They are placeholders made from the photos:
// the design of the rear-bank plate (CalibMasks::RearPlate, drawing SI-7615-993) sized to each bank, with the number of
// slits seen on the photos, equally spaced. Replace them by the real masks when the drawings are available (the rear
// plate shows how: CalibMasks::RearPlate and GeoBCS::placeRearCalibrationMask).
//
// The paint strips (volume name CalibPaint-<bank>-photo) count as absorbers in the masking analysis
// (BcsBanks::isAbsorberVolume), as the paint of the rear plate.

#include "GeoBCS.hh"
#include "G4Box.hh"
#include "G4GeoLoki/CalibMasks.hh"
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <sstream>

// calibration_masks: "bank:number_of_slits[:across_mm[:gap_mm]];..." -> {bank: (slits, across [mm], gap [mm])}
// (across or gap -1 internally when not given: the default). Banks 1-8 (bank 0 has its own plate,
// with_rear_calibration_mask), each once; a whole number of at least one slit; a positive across and gap
// (std::runtime_error otherwise)
std::map<int, CalibrationMaskItem> parseCalibrationMasks(const std::string& text) {
  auto fail = [&](const std::string& item, const std::string& why) {
    throw std::runtime_error("calibration_masks: '" + item + "': " + why + " (expected bank:number_of_slits[:across_mm[:gap_mm]])");
  };
  auto number = [&](const std::string& item, const std::string& field, bool integer) {
    std::size_t used = 0;
    double value = 0;
    try {
      value = integer ? double(std::stoi(field, &used)) : std::stod(field, &used);
    }
    catch (const std::exception&) {
      fail(item, "'" + field + "' is not a number");
    }
    if (used != field.size() || !std::isfinite(value))
      fail(item, "'" + field + "' is not a number");
    return value;
  };
  std::map<int, CalibrationMaskItem> masks;
  for (const auto& item : splitList(text, ';')) {
    std::vector<std::string> f;
    std::stringstream fs(item);
    for (std::string x; std::getline(fs, x, ':');)
      f.push_back(x);
    if (f.size() < 2 || f.size() > 4)
      fail(item, "2 to 4 fields");
    const int bank = int(number(item, f[0], true));
    if (bank == 0)
      fail(item, "bank 0 has its own plate (with_rear_calibration_mask)");
    if (bank < 1 || bank > 8)
      fail(item, "bank " + f[0] + " is not one of the banks 1-8");
    if (masks.count(bank))
      fail(item, "bank " + f[0] + " is given twice");
    CalibrationMaskItem mask{int(number(item, f[1], true)), -1.0, -1.0};
    if (mask.slits < 1)
      fail(item, "the number of slits must be at least 1");
    if (f.size() > 2 && !f[2].empty()) {
      mask.acrossMm = number(item, f[2], false);
      if (!(mask.acrossMm > 0))
        fail(item, "the size across the tubes must be positive");
    }
    if (f.size() > 3 && !f[3].empty()) {
      mask.gapMm = number(item, f[3], false);
      if (!(mask.gapMm > 0))
        fail(item, "the gap must be positive");
    }
    masks[bank] = mask;
  }
  return masks;
}


// A CALIBRATION MASK of another bank (November 2026; no drawing): the rear plate design (CalibMasks::RearPlate: 2 mm
// sheet, Gd2O3 paint, the same gap to the tubes, lips 2 mm at each tube end of the face) sized to the bank: the face
// 4 mm shorter than the straws along the tubes, the paint 8 mm shorter; across the tubes the bank height - 64 mm (as
// 1806 -> 1742 mm for the rear bank); centred on the packs. nSlits slits of calibration_slit_width_mm divide the painted
// length into nSlits + 1 equal intervals (the photos of banks 1, 3, 4). Bank frame: x = depth, y = across, z = along.
void GeoBCS::placeCalibrationMask(G4LogicalVolume* lvBank, int bankId, int nSlits, double across, double gapOverride) {
  if (bankId == 0)
    throw std::runtime_error("calibration_masks: bank 0 has its own plate (with_rear_calibration_mask)");
  const double tubeFront = BcsBanks::getTubeFrontPositionInBankFrame(bankId);
  const double gap = gapOverride > 0 ? gapOverride : getParameterDouble("calibration_plate_gap_mm") * Units::mm;
  const double plateThickness = CalibMasks::RearPlate::thickness * Units::mm;
  const double straw = BcsBanks::getStrawLengthByBankId(bankId);
  const double faceAlong = straw - 4.0 * Units::mm, painted = straw - 8.0 * Units::mm;
  const double faceAcross = across > 0 ? across : 2.0 * banks->getBankHalfSizeInBankFrame(bankId)[1] - 64.0 * Units::mm;
  // centre of the packs (across and along the tubes)
  double yc = 0, zc = 0;
  const int np = BcsBanks::getNumberOfPacksByBankId(bankId);
  for (int k = 0; k < np; ++k) {
    const auto pp = banks->getPackPositionInBankFrame(bankId, k);
    yc += pp[1] / np;
    zc += pp[2] / np;
  }
  const double slit = getParameterDouble("calibration_slit_width_mm") * Units::mm;
  const double paintThickness = getParameterDouble("calibration_paint_thickness_mm") * Units::mm;
  const double plateX = tubeFront - gap - 0.5 * plateThickness;
  place(new G4Box(CalibMasks::FromPhotos::getPlateName(bankId), 0.5 * plateThickness, 0.5 * faceAcross, 0.5 * faceAlong),
        getParameterMaterial("calibration_plate_material"), plateX, yc, zc, lvBank, G4Colour(0.75, 0.75, 0.75), -5, 0,
        new G4RotationMatrix());
  if (paintThickness > 0) {
    const double paintX = plateX - 0.5 * plateThickness - 0.5 * paintThickness;
    auto paintMaterial = getParameterMaterial("calibration_paint_material");
    const double pitch = painted / (nSlits + 1);
    double start = -0.5 * painted;
    for (int k = 0; k <= nSlits; ++k) {  // paint strip k between slit k-1 and slit k (slit centres at -painted/2 + k*pitch)
      const double end = (k < nSlits) ? -0.5 * painted + (k + 1) * pitch - 0.5 * slit : 0.5 * painted;
      place(new G4Box(CalibMasks::FromPhotos::getPaintName(bankId), 0.5 * paintThickness, 0.5 * faceAcross, 0.5 * (end - start)),
            paintMaterial, paintX, yc, zc + 0.5 * (start + end), lvBank, DARKPURPLE, -5, 0, new G4RotationMatrix());
      start = end + slit;
    }
  }
  printf("GeoBCSBanks: calibration mask of bank %d (rear-plate design, from photos): face %g x %g mm, %d slits of %g mm every %g mm, "
         "%g mm in front of the tubes\n", bankId, faceAcross / Units::mm, faceAlong / Units::mm, nSlits, slit / Units::mm,
         painted / (nSlits + 1) / Units::mm, gap / Units::mm);
}
