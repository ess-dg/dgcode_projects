/////////////////////////////////////////
// Declaration of our geometry module: //
/////////////////////////////////////////

// The geometry module GeoBCSBanks (the class GeoBCS: GeoBCS.hh): the parameters, the detector banks and the world. The
// temporary absorbers of the source tests are in SourceTestAbsorbers.cc, the calibration masks of the banks 1-8 (not
// from drawings) in CalibrationMasksFromPhotos.cc.

#include "G4Interfaces/GeoConstructToPy.hh"
#include "G4Para.hh"
#include "G4Tubs.hh"
#include "G4Box.hh"
#include "G4Transform3D.hh"
#include "G4Vector3D.hh"
#include "G4SubtractionSolid.hh"
#include "G4AffineTransform.hh"
#include "G4LogicalVolumeStore.hh"
#include "G4VisAttributes.hh"
#include <fnmatch.h>
#include <algorithm>
#include <stdexcept>
#include <cmath>
#include <string>
#include <cassert>
#include <set>
#include <map>
#include <vector>
#include <sstream>

#include "GeoBCS.hh"
#include "G4GeoLoki/CalibMasks.hh"
#include <functional>

// this line is necessary to be able to declare the geometry in the python simulation script
SBLDPY_MODULE( _GeoBCSBanks ) { G4Interfaces::geoToPy<GeoBCS>( m ); }

std::vector<std::string> splitList(const std::string& text, char sep) {
  std::vector<std::string> out;
  std::stringstream items(text);
  std::string item;
  while (std::getline(items, item, sep))
    if (!item.empty())
      out.push_back(item);
  return out;
}

namespace {
  // a whole number (the whole text, no spaces), else std::invalid_argument
  int strictInt(const std::string& text) {
    std::size_t used = 0;
    const int value = std::stoi(text, &used);  // (throws std::invalid_argument or std::out_of_range)
    if (used != text.size() || text.find_first_of(" \t+") != std::string::npos)
      throw std::invalid_argument(text);
    return value;
  }

  // a parameter of the format "bank:id,id;bank:..." (absent_packs, boron_mask_exclude) -> {bank: ids}: the banks 0-8,
  // each once, the ids whole numbers 0 to numberOfIds(bank) - 1 (std::runtime_error naming the parameter and the item)
  std::map<int, std::set<int>> parseIdLists(const std::string& parameter, const std::string& text,
                                            const std::function<int(int)>& numberOfIds, const std::string& what) {
    std::map<int, std::set<int>> out;
    for (const auto& item : splitList(text, ';')) {
      auto fail = [&](const std::string& why) {
        throw std::runtime_error(parameter + ": item '" + item + "': " + why + " (expected bank:" + what + "," + what
                                 + ",...;bank:...)");
      };
      const auto colon = item.find(':');
      if (colon == std::string::npos)
        fail("no ':' after the bank");
      int bankId = -1;
      try {
        bankId = strictInt(item.substr(0, colon));
      }
      catch (const std::logic_error&) {
        fail("the bank '" + item.substr(0, colon) + "' is not a whole number");
      }
      if (bankId < 0 || bankId > 8)
        fail("the bank " + std::to_string(bankId) + " is not one of the banks 0-8");
      if (out.count(bankId))
        fail("the bank " + std::to_string(bankId) + " is given twice");
      auto& ids = out[bankId];
      const auto list = splitList(item.substr(colon + 1), ',');
      if (list.empty())
        fail("no " + what);
      for (const auto& idText : list) {
        int id = -1;
        try {
          id = strictInt(idText);
        }
        catch (const std::logic_error&) {
          fail("the " + what + " '" + idText + "' is not a whole number");
        }
        if (id < 0 || id >= numberOfIds(bankId))
          fail("bank " + std::to_string(bankId) + " has no " + what + " " + std::to_string(id) + " (0-"
               + std::to_string(numberOfIds(bankId) - 1) + ")");
        ids.insert(id);
      }
    }
    return out;
  }

  std::map<int, std::set<int>> parseAbsentPacks(const std::string& text) {
    return parseIdLists("absent_packs", text, [](int bankId) { return BcsBanks::getNumberOfPacksByBankId(bankId); }, "pack");
  }

  std::map<int, std::set<int>> parseBoronMaskExclude(const std::string& text) {
    return parseIdLists("boron_mask_exclude", text, [](int bankId) { return BoronMasks::getNumberOfMaskIds(bankId); }, "mask");
  }

  // the banks of a bank list parameter: "all", "none" (or empty), or comma separated ids and ranges, e.g. "0,5-8"
  std::set<int> parseBankList(const std::string& text) {
    const int numberOfBanks = 9;
    std::set<int> banks;
    if (text == "all") {
      for (int b = 0; b < numberOfBanks; b++)
        banks.insert(b);
      return banks;
    }
    if (text.empty() || text == "none")
      return banks;
    const auto toInt = [](const std::string& number) {
      size_t used = 0;
      const int value = std::stoi(number, &used);
      if (used != number.size())
        throw std::invalid_argument(number);
      return value;
    };
    std::stringstream items(text);
    std::string item;
    while (std::getline(items, item, ',')) {
      const auto dash = item.find('-');
      try {
        const int first = toInt(item.substr(0, dash));
        const int last = dash == std::string::npos ? first : toInt(item.substr(dash + 1));
        if (first < 0 || last >= numberOfBanks || first > last)
          throw std::out_of_range(item);
        for (int b = first; b <= last; b++)
          banks.insert(b);
      }
      catch (const std::logic_error&) {
        throw std::runtime_error("invalid bank list \"" + text + "\" (expected all, none, or ids and ranges such as 0,5-8)");
      }
    }
    return banks;
  }

}

////////////////////////////////////////////
// Implementation of our geometry module: //
////////////////////////////////////////////

GeoBCS::GeoBCS()
  : GeoConstructBase("G4GeoLoki/GeoBCSBanks"){
  // declare all parameters that can be used from the command line,
  // the position of the detector carriage of the rear bank (0) [mm], 0-5000: 0 at its zero position (the 5 m position),
  // as the detector_carriage motor of the instrument; the rear bank is at its calibrated zero position + this value along
  // the carriage direction of the bank calibration (nominal: along the beam, front face at 5 m + this value)
  addParameterDouble("detector_carriage_mm", 0.0, 0.0, 5000.0); // default, min, max
  addParameterInt("beamstop_id", 0, 0, 5); // id [1-5] from ESS-1178830 Table 4.6 'Selected beamstop sizes' (0 = no beamstop)
  // the calibration mask of the rear bank (the manufactured plate, drawing SI-7615-993, see CalibMasks::RearPlate)
  addParameterBoolean("with_rear_calibration_mask", false);
  addParameterDouble("calibration_plate_gap_mm", 8.0, 0.0, 50.0);         // back of the 2 mm sheet - front of the tubes
  addParameterDouble("calibration_paint_thickness_mm", 0.15, 0.0, 5.0);   // the Gd2O3 paint layer (not specified in the drawing)
  // 50% polyurethane varnish (approximated as C25H42N2O6, 1.2 g/cm3) + 50% Gd2O3 (7.41 g/cm3) by weight
  addParameterString("calibration_paint_material", "solid::Gd10C100H167N8O39/2.07gcm3");
  addParameterString("calibration_plate_material", "G4_Al");
  // calibration masks of the other banks (November 2026 detector test; NOT based on CAD models or drawings, see
  // CalibrationMasksFromPhotos.cc): plates like the rear one (same sheet, paint, gap, lips), sized to the bank: "bank:number_of_slits;..." e.g. "1:8;3:8;4:7"; the slits (width
  // calibration_slit_width_mm) divide the painted length into number_of_slits + 1 equal intervals (from the photos);
  // optional "bank:number_of_slits:across_mm:gap_mm": the plate size across the tubes (default: bank height - 64 mm) and
  // the gap to the tubes (default calibration_plate_gap_mm, as the rear plate)
  addParameterString("calibration_masks", "");
  addParameterDouble("calibration_slit_width_mm", 7.0, 0.1, 50.0);
  // the B4C masks of the banks (the rectangular masks of each bank and the triangular masks of banks 5 and 7; not the
  // beamstop): "all" (the design), "none", or a bank list as above
  addParameterString("boron_mask_banks", "all");
  // individual design masks not present: "bank:mask,mask;bank:..." (the mask ids of BoronMasks::getNumberOfMaskIds: the
  // rectangular masks, the indices of the mask tables of BoronMasks.cc, then the triangular masks of banks 5 and 7, ids 8
  // and 9; the volume names are BoronMask-<bank>-<CAD drawing>[.<k>] and BoronMask-triangular-<bank>-<CAD drawing>)
  addParameterString("boron_mask_exclude", "");
  // detector packs not on the detector: "bank:pack,pack;bank:..." (pack numbers in the bank, 0 = the pack of tubes 0-1 of
  // each layer); their pixels get no hits
  addParameterString("absent_packs", "");
  // volumes drawn in red in the viewers (display only): volume names separated by commas, * matches any text, e.g.
  // "BoronMask-5-*,TubeWall-*" (a volume used at several places is highlighted at all of them)
  addParameterString("highlight_components", "");
  // a cylinder (vertical axis) of the world material marking the source moderator, for the visualisation only (no effect
  // on the physics, but it must not overlap other volumes in a simulation; radius 0: none)
  addParameterDouble("show_source_cylinder_radius_cm", 0.0, 0.0, 100.0);
  addParameterDouble("show_source_cylinder_height_cm", 27.0, 0.1, 200.0);
  addParameterDouble("show_source_cylinder_x_meters", 0.0, -5.0, 5.0);
  addParameterDouble("show_source_cylinder_y_meters", 0.0, -5.0, 5.0);
  addParameterDouble("show_source_cylinder_z_meters", 0.0, -5.0, 15.0);
  // TEMPORARY absorbers (not parts of the instrument; see SourceTestAbsorbers.cc): the sheets taped on the banks in the
  // source tests. Absorber strips on the front of a bank:
  // "bank,x1,y1,z1,x2,y2,z2,width,thickness[,inside];..." [mm], the strip from point 1 to point 2 (world coordinates; for
  // the rear bank with the detector carriage at 0, moved with the carriage):
  // - no inside value (or <= 0): just in front of the bank volume, the points projected on the plane of the strip
  // - inside > 0: inside the bank volume, from point 1 to point 2 as given (not projected: e.g. a strip running from the
  //   front of a mask down to a deeper mask), its width parallel to the bank front
  addParameterString("absorber_strips", "");
  addParameterString("absorber_strip_material", "MAT_B4C");
  // absorber plates on the side of a bank (the same kind of item as absorber_strips, in the strip material):
  // "bank,x1,y1,z1,x2,y2,z2,width,thickness[,distance[,on_pack]];..." [mm], the centre line from point 1 to point 2
  // (world coordinates), the width in the plane of the plate, on the side across the tubes nearest to the points (e.g.
  // the inner face of a front bank towards a source between the banks):
  // - no distance (or <= 0): just outside the bank volume, the points projected on that plane (on_pack is then ignored)
  // - distance > 0: inside the bank volume, the centre this far beyond the outermost point across the tubes (e.g. a
  //   sheet lying directly on the tubes of the outer row)
  // - distance > 0 and on_pack 1: on the outer face of the outermost pack on that side, parallel to the (tilted) packs,
  //   the points taken in the frame of that pack, the plate this far from the face
  addParameterString("absorber_plates", "");

  // Optional vacuum tank around the detector system (background studies): a cylindrical shell around the beam axis
  // (z) with a closed rear end and a front end plate with the beam window, lined with B4C on the inside (0: no tank)
  addParameterDouble("vacuum_tank_wall_mm", 0.0, 0.0, 200.0);
  addParameterDouble("vacuum_tank_inner_radius_m", 1.625, 0.9, 5.0);
  addParameterDouble("vacuum_tank_front_m", 0.1, 0.0, 1.0); // the inner face of the front end plate (z)
  addParameterDouble("vacuum_tank_rear_m", 10.6, 5.0, 11.5); // the inner face of the rear end plate (z)
  addParameterDouble("vacuum_tank_window_radius_m", 0.15, 0.0, 1.0); // the opening of the front end plate
  addParameterDouble("vacuum_tank_front_B4C_mm", 5.0, 0.0, 50.0); // the B4C lining of the front end plate
  addParameterString("vacuum_tank_material", "G4_Al");
  addParameterString("vacuum_tank_lining_material", "MAT_B4C");

  // bank placements: "nominal-geant4-geometry" or the name of a calibration in G4GeoLoki/data/bank_calibration_<name>.txt
  // (or the path of such a file), see G4GeoLoki/BankCalibration.hh
  addParameterString("bank_calibration", BankCalibration::defaultName);
  // banks moved from their calibrated positions (e.g. on their rails for a measurement): "bank:dx,dy,dz;..." [mm, world
  // frame], e.g. "2:0,0,700;4:0,0,700"; the absorber strips and plates of a shifted bank (given for its calibrated
  // position) move with it; the analysis gets the shifted placements with the recorded calibration text. The rear bank
  // (0) moves with detector_carriage_mm (along the carriage direction): a dz of bank 0 is an error
  addParameterString("bank_shifts_mm", "");

  addParameterString("world_material","G4_Vacuum");
  // the gas around the tubes inside the bank and pack volumes (the measurements at atmospheric pressure: G4_AIR)
  addParameterString("pack_fill_material","G4_Vacuum");
  addParameterString("B4C_panel_material","MAT_B4C:b10_enrichment=0.95"); // the B4C panels behind the tubes
}

G4LogicalVolume * GeoBCS::createTubeLV(double converterThickness, double strawLength){
  const double effectiveStrawLength = strawLength - BcsTube::getStrawWallThickness(); //This is only epsilon difference...

  auto lv_tube = new G4LogicalVolume(new G4Tubs(BcsTube::tubeWallName, 0, BcsTube::getTubeOuterRadius(), 0.5*strawLength, 0., 2*M_PI),
                                     BcsTube::tubeWallMaterial, BcsTube::tubeWallName);

  auto lv_empty_tube = place(new G4Tubs("EmptyTube", 0., BcsTube::getTubeInnerRadius(), 0.5*strawLength, 0., 2*M_PI),
                             BcsTube::tubeInnerGas, 0,0,0, lv_tube, G4Colour(0,1,1),-2,0,0).logvol;

  for (int cpNo = 0; cpNo <= 6; cpNo++){
    auto lv_straw_wall = place(new G4Tubs("StrawWall", 0, BcsTube::getStrawOuterRadius(), 0.5*strawLength, 0., 2 * M_PI),
                               BcsTube::strawWallMaterial, BcsTube::getLokiStrawPositionX(cpNo), BcsTube::getLokiStrawPositionY(cpNo), 0, lv_empty_tube, ORANGE, cpNo, 0, 0).logvol;

    auto lv_converter = place(new G4Tubs("Converter", 0., BcsTube::getStrawInnerRadius(), 0.5*effectiveStrawLength, 0., 2 * M_PI),
                              BcsTube::converterMaterial, 0, 0, 0, lv_straw_wall, G4Colour(0, 1, 1), cpNo + 100, 0, 0).logvol;

    place(new G4Tubs("CountingGas", 0., BcsTube::getStrawInnerRadius() - converterThickness, 0.5*effectiveStrawLength, 0., 2 * M_PI),
          BcsTube::countingGas, 0, 0, 0, lv_converter, G4Colour(0, 0, 1), 0, 0, 0);
  }
  return lv_tube;
}

///////////  CREATE PACK BOX LOGICAL VOLUME  //////////////////////////
G4LogicalVolume *GeoBCS::createPackBoxLV(int bankId, int packNumber){
  const double strawLength = banks->getStrawLengthByBankId(bankId);
  const double packRotation = banks->getPackRotation();
  // The volume of a pack: a parallelepiped (not a box) following the rotation of the pack, so that its corners do not
  // stick out of the bank. BcsPack::getPackBoxWidth is the depth of the whole pack with the electronics on its sides; the
  // factor 0.799 makes the volume just deep enough for the tubes and the panels behind them, so that the pack volumes stay
  // clear of the calibration mask plates in front of the tubes (the rear plate SI-7615-993 and the masks of
  // calibration_masks: with the full depth, the pack volumes would overlap them).
  auto lv_pack_box = new G4LogicalVolume(
    new G4Para("EmptyPackBox", 0.799*0.5*BcsPack::getPackBoxWidth(), 0.5*BcsPack::getPackBoxHeight(), 0.5 * strawLength + BcsPack::getPackBoxIdleLengthOnOneEnd(), packRotation, 0, 0),
    getParameterMaterial("pack_fill_material"), "EmptyPackBox");

  /// Add 8 BCS detector tubes ///
  auto lv_front_tube = createTubeLV(BcsTube::getFrontTubeConverterThickness(), strawLength);
  auto lv_back_tube = createTubeLV(BcsTube::getBackTubeConverterThickness(), strawLength);
  G4RotationMatrix* tubeRotationMatrix = new G4RotationMatrix(0, 0, BcsPack::getTubeRotation());

  for (int inPackTubeId = 0; inPackTubeId < 8; inPackTubeId++) {
    place((inPackTubeId % 4 < 2) ? lv_front_tube : lv_back_tube,
          BcsPack::getHorizontalTubeOffset(inPackTubeId), BcsPack::getVerticalTubeOffset(inPackTubeId), 0,
          lv_pack_box, SILVER, banks->getTubeIdInBank(bankId, packNumber, inPackTubeId), 0, tubeRotationMatrix);
  }
  /// Add B4C panel behind detectors in 3 parts ///
  const double B4CLengthHalf = 0.5*strawLength + BcsPack::getB4CLengthOverStrawOnOneEnd();

  auto B4CPanelMaterial = getParameterMaterial("B4C_panel_material");
  for (int partId = 0; partId < BcsPack::getNumberOfB4CParts(); partId++){
    place(new G4Box(BcsPack::getB4CPartName(partId), 0.5*BcsPack::getB4CPartThickness(partId), 0.5*BcsPack::getB4CPartHeight(partId), B4CLengthHalf),
          B4CPanelMaterial,
          BcsPack::getB4CPartHorizontalOffset(partId), BcsPack::getB4CPartVerticalOffset(partId), 0,
          lv_pack_box, G4Colour(0, 1, 0), -2, 0, new G4RotationMatrix());
    }
  /// Add Al behing the B4C panel in 2 parts ///
  for (int partId = 0; partId < BcsPack::getNumberOfAlParts(); partId++){
    place(new G4Box(BcsPack::getAlPartName(partId), 0.5*BcsPack::getAlPartThickness(partId), 0.5*BcsPack::getAlPartHeight(partId), B4CLengthHalf),
          BcsPack::AlPanelMaterial,
          BcsPack::getAlPartHorizontalOffset(partId),  BcsPack::getAlPartVerticalOffset(partId), 0,
          lv_pack_box, SILVER, -2, 0, new G4RotationMatrix());
    }
  return lv_pack_box;
}

///////////  CREATE DETECTOR BANK LOGICAL VOLUME  //////////////////////////
G4LogicalVolume *GeoBCS::createBankLV(int bankId){
  const int numberOfPacks = banks->getNumberOfPacksByBankId(bankId);

  const double packRotation = banks->getPackRotation();

  // all positions and sizes in the bank volume are in the bank frame (x = depth, y = across the tubes, z = along
  // the tubes), see BcsBanks.hh
  const auto bankHalfSize = banks->getBankHalfSizeInBankFrame(bankId);

  auto lv_bank = new G4LogicalVolume(new G4Box("EmptyPanelBox", bankHalfSize[0], bankHalfSize[1], bankHalfSize[2]),
                                     getParameterMaterial("pack_fill_material"), "Bank");

  // override lv_bank to subtract some empty part of front left and right banks where front top and bottom banks would overlap with them
  // (the notch is computed from the bank placements in use, see BcsBanks::getBankNotch)
  if (banks->hasBankNotch(bankId)) {
    const auto notch = banks->getBankNotch(bankId);
    if (!notch.isNominal)
      printf("GeoBCSBanks: bank %d: notch enlarged for bank_calibration=%s to the half sizes (%g, %g, %g) mm at (%g, %g, %g) mm (nominal: (15, 70, 60) mm at (-145, -42, -425) mm)\n",
             bankId, banks->getBankCalibration().name().c_str(), notch.halfSize[0], notch.halfSize[1], notch.halfSize[2], notch.centre[0], notch.centre[1], notch.centre[2]);
    auto fullBankBox = new G4Box("EmptyPanelBox", bankHalfSize[0], bankHalfSize[1], bankHalfSize[2]);
    auto bankBoxCut = new G4Box("EmptyPanelBox", notch.halfSize[0], notch.halfSize[1], notch.halfSize[2]);
    auto bankBox = new G4SubtractionSolid("EmptyPanelBox", fullBankBox, bankBoxCut, 0, G4ThreeVector(notch.centre[0], notch.centre[1], notch.centre[2]));

    lv_bank = new G4LogicalVolume(bankBox, getParameterMaterial("pack_fill_material"), "Bank");
  }

  for (int packNumber = 0; packNumber < numberOfPacks; ++packNumber){
    if (isListed("absent_packs", bankId, packNumber))
      continue;  // a pack not on the detector (e.g. removed for repair): no tubes, no material
    auto lv_pack_box = createPackBoxLV(bankId, packNumber);
    const auto packPosition = banks->getPackPositionInBankFrame(bankId, packNumber);
    place(lv_pack_box, packPosition[0], packPosition[1], packPosition[2],
          lv_bank, G4Colour(0, 1, 1), -2, 0, new G4RotationMatrix(0, 0, packRotation));
  }

  const int numberOfBoronMasks = hasBoronMasks(bankId) ? BoronMasks::getNumberOfBoronMasks(bankId) : 0;
  for (int maskId = 0; maskId < numberOfBoronMasks; ++maskId){
    if (isListed("boron_mask_exclude", bankId, maskId))
      continue;
    const std::string maskName = BoronMasks::getName(bankId, maskId);
    const auto maskSize = BoronMasks::getSizeInBankFrame(bankId, maskId);
    const auto maskPosition = banks->getBoronMaskPositionInBankFrame(bankId, maskId);
    place(new G4Box(maskName, 0.5*maskSize[0], 0.5*maskSize[1], 0.5*maskSize[2]),
            BoronMasks::maskMaterial,
            maskPosition[0], maskPosition[1], maskPosition[2],
            lv_bank, BLACK, -2, 0, new G4RotationMatrix(0, 0, BoronMasks::getRotation(bankId, maskId)));
  }

  // Add Beamstop to the Rear Bank volume
  const int beamstopId = getParameterInt("beamstop_id");
  if (bankId == 0 && beamstopId) { // beamstopId==0 means no beamstop
    const std::string maskName = BoronMasks::beamstopName;

    const double width = banks->getBeamstopSize(beamstopId, 0);
    const double height = banks->getBeamstopSize(beamstopId, 1);
    const double thickness = banks->getBeamstopSize(beamstopId, 2);

    // 5 cm in front of the detector front, at its NOMINAL place in the bank (BcsBanks::getBeamstopPositionInBankFrame):
    // the beamstop is on the detector carriage, so it moves with the rear bank (its survey offsets, its move along the
    // carriage direction, its rotation), at the same place in the bank frame as in the nominal geometry
    const auto local = banks->getBeamstopPositionInBankFrame();
    const G4ThreeVector position(local[0], local[1], local[2]);
    place(new G4Box(maskName, 0.5* thickness, 0.5* height, 0.5* width),
          BoronMasks::maskMaterial,
          position.x(), position.y(), position.z(),
          lv_bank, BLACK, -5, 0, new G4RotationMatrix());
  }

  if (bankId == 0 && getParameterBoolean("with_rear_calibration_mask"))
    placeRearCalibrationMask(lv_bank);
  {
    const auto masks = parseCalibrationMasks(getParameterString("calibration_masks"));
    const auto mask = masks.find(bankId);
    if (mask != masks.end())
      placeCalibrationMask(lv_bank, bankId, mask->second.slits,
                           mask->second.acrossMm > 0 ? mask->second.acrossMm * Units::mm : -1.0,
                           mask->second.gapMm > 0 ? mask->second.gapMm * Units::mm : -1.0);
  }
  placeAbsorberPlatesInBank(lv_bank, bankId);
  placeAbsorberStripsInBank(lv_bank, bankId);

  // An enlarged notch must not cut into the content of the bank (packs, masks): it is only meant to remove empty
  // space of the bank volume. (Conservative check with the bounding boxes of the daughters in the bank frame.)
  if (banks->hasBankNotch(bankId) && !banks->getBankNotch(bankId).isNominal) {
    const auto notch = banks->getBankNotch(bankId);
    for (size_t i = 0; i < lv_bank->GetNoDaughters(); i++) {
      const auto daughter = lv_bank->GetDaughter(i);
      G4ThreeVector localMin, localMax;
      daughter->GetLogicalVolume()->GetSolid()->BoundingLimits(localMin, localMax);
      const G4RotationMatrix* frameRotation = daughter->GetRotation();
      const G4AffineTransform toBank = frameRotation ? G4AffineTransform(frameRotation, daughter->GetTranslation()) : G4AffineTransform(daughter->GetTranslation());
      G4ThreeVector low(1e99, 1e99, 1e99), high(-1e99, -1e99, -1e99);
      for (int corner = 0; corner < 8; corner++) {
        const G4ThreeVector p = toBank.TransformPoint(G4ThreeVector(corner & 1 ? localMax.x() : localMin.x(),
                                                                    corner & 2 ? localMax.y() : localMin.y(),
                                                                    corner & 4 ? localMax.z() : localMin.z()));
        for (int k = 0; k < 3; k++) {
          low[k] = std::min(low[k], p[k]);
          high[k] = std::max(high[k], p[k]);
        }
      }
      bool apart = false;
      for (int k = 0; k < 3; k++)
        if (high[k] <= notch.centre[k] - notch.halfSize[k] || low[k] >= notch.centre[k] + notch.halfSize[k])
          apart = true;
      if (!apart)
        throw std::runtime_error("GeoBCSBanks: bank_calibration=" + banks->getBankCalibration().name() + ": the notch of bank "
                                 + std::to_string(bankId) + ", enlarged because bank " + std::to_string(banks->getBankNotchNeighbour(bankId))
                                 + " overlaps it, would cut into " + std::string(daughter->GetName())
                                 + ": the two banks collide (check the calibration)");
    }
  }

  return lv_bank;
 }

// The REAR CALIBRATION MASK PLATE (drawing SI-7615-993), bank frame: x = depth (front at -0.5*depth), y = across the
// tubes, z = along the tubes; centred on the bank
void GeoBCS::placeRearCalibrationMask(G4LogicalVolume* lvBank) {
  const double tubeFront = BcsBanks::getTubeFrontPositionInBankFrame(0);
  const double gap = getParameterDouble("calibration_plate_gap_mm") * Units::mm;
  using Plate = CalibMasks::RearPlate;
  const double plateThickness = Plate::thickness * Units::mm;
  const double faceHeight = Plate::faceHeight * Units::mm;
  const double faceWidth = Plate::faceWidth * Units::mm;
  const double paintThickness = getParameterDouble("calibration_paint_thickness_mm") * Units::mm;
  const double plateX = tubeFront - gap - 0.5 * plateThickness;
  place(new G4Box(Plate::getPlateName(), 0.5 * plateThickness, 0.5 * faceHeight, 0.5 * faceWidth),
        getParameterMaterial("calibration_plate_material"), plateX, 0., 0., lvBank, G4Colour(0.75, 0.75, 0.75), -5, 0,
        new G4RotationMatrix());
  if (paintThickness > 0) {
    // the paint between the side walls: paint strips and slits (Plate::getPaintPattern)
    const std::vector<double> pattern = Plate::getPaintPattern();
    const double paintX = plateX - 0.5 * plateThickness - 0.5 * paintThickness;
    auto paintMaterial = getParameterMaterial("calibration_paint_material");
    double offset = -0.5 * Plate::paintedWidth * Units::mm;
    for (size_t i = 0; i < pattern.size(); ++i) {
      const double w = pattern[i] * Units::mm;
      if (i % 2 == 0)
        place(new G4Box(Plate::getPaintName(static_cast<int>(i / 2)), 0.5 * paintThickness, 0.5 * faceHeight, 0.5 * w),
              paintMaterial, paintX, 0., offset + 0.5 * w, lvBank, DARKPURPLE, -5, 0, new G4RotationMatrix());
      offset += w;
    }
  }
  printf("GeoBCSBanks: rear calibration mask SI-7615-993: %g mm %s sheet %g mm in front of the tubes, %g mm %s paint, "
         "slits %g mm at +-%g..+-%g mm\n", Plate::thickness, getParameterString("calibration_plate_material").c_str(),
         gap / Units::mm, paintThickness / Units::mm, getParameterString("calibration_paint_material").c_str(),
         Plate::slitWidth, 0.5 * Plate::slitPitch, 0.5 * (Plate::numberOfSlits - 1) * Plate::slitPitch);
}

G4LogicalVolume *GeoBCS::createTriangularMaskLV(int maskId){
    //creating special triangular volume by subtraction of 2 boxes
    const double xHalf = BoronMasks::getHalfSizeOfTriangularMask(maskId, 0);
    const double yHalf = BoronMasks::getHalfSizeOfTriangularMask(maskId, 1);
    const double zHalf = BoronMasks::getHalfSizeOfTriangularMask(maskId, 2);
    const double xSideToCut = 2 * xHalf - BoronMasks::getCutPointOfTriangularMask(maskId, 0);
    const double ySideToCut = 2 * yHalf - BoronMasks::getCutPointOfTriangularMask(maskId, 1);
    const double xCutDir = BoronMasks::getCutDirOfTriangularMask(maskId, 0);
    const double yCutDir = BoronMasks::getCutDirOfTriangularMask(maskId, 1);

    auto triangularMaskBox = new G4Box("TriangularMaskBox", xHalf, yHalf, zHalf);
    const double xCutHalf = sqrt(pow(ySideToCut, 2) + pow(xSideToCut, 2)) / 2;
    const double yCutHalf = ySideToCut * xSideToCut / (2 * xCutHalf) / 2;
    const double alpha = atan(ySideToCut / xSideToCut); //rad

    auto triangularMaskCut = new G4Box("TriangularMaskSustractBox", xCutHalf, yCutHalf, zHalf * 1.1);
    G4RotationMatrix *cutRotationMatrix = new G4RotationMatrix(0, 0, -alpha * xCutDir * yCutDir);
    auto cutCentre = G4ThreeVector(xCutDir * (xHalf - xCutHalf * cos(alpha) + yCutHalf * sin(alpha)), yCutDir * (-(ySideToCut - yHalf) + xCutHalf * sin(alpha) + yCutHalf * cos(alpha)), 0);
    auto triangularMask = new G4SubtractionSolid("TriangularMask", triangularMaskBox, triangularMaskCut, cutRotationMatrix, cutCentre);

    const std::string maskName = BoronMasks::getNameOfTriangularMask(maskId);
    auto lv_triangularMask = new G4LogicalVolume(triangularMask, BoronMasks::maskMaterial, maskName);

    return lv_triangularMask;
}


/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

G4VPhysicalVolume* GeoBCS::Construct(){
  // this is where we put the entire geometry together, the private functions creating the logical volumes are meant to facilitate the code below
  bankShifts = BankCalibration::parseShifts(getParameterString("bank_shifts_mm"));
  banks = new BcsBanks(getParameterDouble("detector_carriage_mm")*Units::mm, 9,
                       BankCalibration::load(getParameterString("bank_calibration")).shifted(getParameterString("bank_shifts_mm")));
  for (const auto& [bankId, shift] : bankShifts)
    printf("GeoBCSBanks: bank %d shifted from its bank_calibration position by (%g, %g, %g) mm\n", bankId,
           shift[0] / Units::mm, shift[1] / Units::mm, shift[2] / Units::mm);

  // calculate a value that is big enough to fit your world volume, the "super mother"
  double big_dimension = 1.1*( 1 *Units::m + banks->getRearBankFrontFaceCentre()[2]);

  //World volume:
  auto world_material = getParameterMaterial("world_material");
  auto worldvols = place(new G4Box("World", big_dimension, big_dimension, big_dimension), world_material, 0, 0, 0, 0, INVISIBLE);
  auto lvWorld = worldvols.logvol;
  auto pvWorld = worldvols.physvol;

  // Create and place detector banks
  for (int bankId = 0; bankId < banks->getNumberOfBanks(); bankId++){
    auto lv_bank = createBankLV(bankId);

    // bank placement (the same transform as used by AimHelper and PixelatedBanks)
    const BankTransform transform = banks->getBankTransform(bankId);
    // G4PVPlacement takes the frame rotation, i.e. the inverse of the bank rotation
    auto rotation = new G4RotationMatrix(toG4Rotation(transform).inverse());

    place(lv_bank, transform.translation[0], transform.translation[1], transform.translation[2], lvWorld, ORANGE, bankId, 0, rotation);
  }

  // Add 4 triangular boron masks (added to the World instead of the banks)
  for (int maskId = 0; maskId <= 3; maskId++) {
    const int maskBank = static_cast<int>(BoronMasks::getBankIdOfTriangularMask(maskId));
    if (!hasBoronMasks(maskBank) || isListed("boron_mask_exclude", maskBank, BoronMasks::getMaskIdOfTriangularMask(maskId)))
      continue;
    auto lv_triangularMask = createTriangularMaskLV(maskId);

    // mounted on the front of bank 5 or 7: its placement in the bank frame, moved with the bank transform
    const int bankId = BoronMasks::getBankIdOfTriangularMask(maskId);
    const auto inBank = banks->getTriangularBoronMaskPlacementInBankFrame(maskId);
    const BankTransform bank = banks->getBankTransform(bankId);
    const auto position = bank.toGlobal(inBank.position);
    // G4PVPlacement takes the frame rotation: the inverse of the object rotation (bank rotation * rotation in bank)
    const G4RotationMatrix rotationInBank(G4ThreeVector(inBank.rotation[0][0], inBank.rotation[1][0], inBank.rotation[2][0]),
                                          G4ThreeVector(inBank.rotation[0][1], inBank.rotation[1][1], inBank.rotation[2][1]),
                                          G4ThreeVector(inBank.rotation[0][2], inBank.rotation[1][2], inBank.rotation[2][2]));
    auto rotation = new G4RotationMatrix((toG4Rotation(bank) * rotationInBank).inverse());

    place(lv_triangularMask, position[0], position[1], position[2], lvWorld, BLACK, -5, 0, rotation);
  }

  placeAbsorberStripsOnBanks(lvWorld);
  placeAbsorberPlatesOnBanks(lvWorld);
  placeSourceCylinder(lvWorld, world_material);
  placeVacuumTank(lvWorld);
  highlightComponents();

  delete banks;
  return pvWorld;
}

// The source cylinder for the visualisation (world material)
void GeoBCS::placeSourceCylinder(G4LogicalVolume* lvWorld, G4Material* material) {
  const double sourceRadius = getParameterDouble("show_source_cylinder_radius_cm") * Units::cm;
  if (sourceRadius > 0) {
    auto rotation = new G4RotationMatrix();
    rotation->rotateX(90 * Units::deg);  // the G4Tubs axis (z) -> vertical (y)
    place(new G4Tubs("SourceCylinder", 0, sourceRadius, 0.5 * getParameterDouble("show_source_cylinder_height_cm") * Units::cm, 0., 2 * M_PI),
          material, getParameterDouble("show_source_cylinder_x_meters") * Units::m, getParameterDouble("show_source_cylinder_y_meters") * Units::m,
          getParameterDouble("show_source_cylinder_z_meters") * Units::m, lvWorld, G4Colour(1, 1, 1), -9, 0, rotation);
  }
}

// Optional vacuum tank (its rear end plate is checked in validateParameters, the radius only by the overlap check)
void GeoBCS::placeVacuumTank(G4LogicalVolume* lvWorld) {
  const double tankWall = getParameterDouble("vacuum_tank_wall_mm")*Units::mm;
  if (tankWall > 0) {
    const double rIn = getParameterDouble("vacuum_tank_inner_radius_m")*Units::m;
    const double zFront = getParameterDouble("vacuum_tank_front_m")*Units::m;
    const double zRear = getParameterDouble("vacuum_tank_rear_m")*Units::m;
    const double rWindow = getParameterDouble("vacuum_tank_window_radius_m")*Units::m;
    const double lining = getParameterDouble("vacuum_tank_front_B4C_mm")*Units::mm;
    auto tankMaterial = getParameterMaterial("vacuum_tank_material");
    // the shell (from the outer face of the front plate to the outer face of the rear plate)
    const double zShellMin = zFront - lining - tankWall;
    const double zShellMax = zRear + tankWall;
    place(new G4Tubs("VacuumTankShell", rIn, rIn + tankWall, 0.5*(zShellMax - zShellMin), 0., 2*M_PI),
          tankMaterial, 0, 0, 0.5*(zShellMin + zShellMax), lvWorld, SILVER, -10, 0, 0);
    place(new G4Tubs("VacuumTankRear", 0, rIn, 0.5*tankWall, 0., 2*M_PI),
          tankMaterial, 0, 0, zRear + 0.5*tankWall, lvWorld, SILVER, -10, 0, 0);
    place(new G4Tubs("VacuumTankFront", rWindow, rIn, 0.5*tankWall, 0., 2*M_PI),
          tankMaterial, 0, 0, zFront - lining - 0.5*tankWall, lvWorld, SILVER, -10, 0, 0);
    if (lining > 0)
      place(new G4Tubs("VacuumTankFrontLining", rWindow, rIn, 0.5*lining, 0., 2*M_PI),
            getParameterMaterial("vacuum_tank_lining_material"), 0, 0, zFront - 0.5*lining, lvWorld, BLACK, -10, 0, 0);
    printf("GeoBCSBanks: vacuum tank: %s, wall %g mm, inner radius %g m, z %g - %g m (inner faces), window radius %g m, "
           "front lining %g mm\n", getParameterString("vacuum_tank_material").c_str(), tankWall/Units::mm, rIn/Units::m,
           zFront/Units::m, zRear/Units::m, rWindow/Units::m, lining/Units::mm);
  }
}

// The volumes of highlight_components in red, in all the viewers
void GeoBCS::highlightComponents() {
  auto red = new G4VisAttributes(G4Colour(1, 0, 0));
  std::stringstream patterns(getParameterString("highlight_components"));
  std::string pattern;
  while (std::getline(patterns, pattern, ',')) {
    int matches = 0;
    for (auto lv : *G4LogicalVolumeStore::GetInstance())
      if (fnmatch(pattern.c_str(), lv->GetName().c_str(), 0) == 0) {
        lv->SetVisAttributes(red);
        ++matches;
      }
    if (matches)
      printf("GeoBCSBanks: highlight_components %s: %d volumes\n", pattern.c_str(), matches);
    else
      printf("WARNING: highlight_components %s: no such volume\n", pattern.c_str());
  }
}

bool GeoBCS::isListed(const std::string& parameter, int bankId, int id) {
  const auto lists = parameter == "absent_packs" ? parseAbsentPacks(getParameterString(parameter))
                                                 : parseBoronMaskExclude(getParameterString(parameter));
  const auto ids = lists.find(bankId);
  return ids != lists.end() && ids->second.count(id) > 0;
}

bool GeoBCS::hasBoronMasks(int bankId) {
  return parseBankList(getParameterString("boron_mask_banks")).count(bankId) > 0;
}

bool GeoBCS::validateParameters() {
  // you can apply conditions to control the sanity of the geometry parameters and warn the user of possible mistakes
  // a nice example: Projects/SingleCell/G4GeoSingleCell/libsrc/GeoB10SingleCell.cc
  const std::string bankCalibration = getParameterString("bank_calibration");
  try {
    BankCalibration::load(bankCalibration);
  }
  catch (const std::exception& error) {
    printf("ERROR: Wrong bank_calibration value: %s\n", error.what());
    return false;
  }
  try {
    BankCalibration::load(bankCalibration).shifted(getParameterString("bank_shifts_mm"));
  }
  catch (const std::exception& error) {
    printf("ERROR: Wrong bank_shifts_mm value: %s\n", error.what());
    return false;
  }
  try {
    parseBankList(getParameterString("boron_mask_banks"));
    parseAbsentPacks(getParameterString("absent_packs"));
    parseBoronMaskExclude(getParameterString("boron_mask_exclude"));
    parseAbsorberStrips(getParameterString("absorber_strips"));
    parseAbsorberPlates(getParameterString("absorber_plates"));
    parseCalibrationMasks(getParameterString("calibration_masks"));
  }
  catch (const std::exception& error) {
    printf("ERROR: %s\n", error.what());
    return false;
  }
  if (getParameterDouble("vacuum_tank_wall_mm") > 0) {
    // the rear end plate behind the rear bank (its back is less than 0.3 m behind the front face of the rear bank)
    const double rearBankFront = BcsBanks(getParameterDouble("detector_carriage_mm")*Units::mm, 9,
                                          BankCalibration::load(bankCalibration)).getRearBankFrontFaceCentre()[2];
    if (getParameterDouble("vacuum_tank_rear_m")*Units::m < rearBankFront + 0.3*Units::m) {
      printf("ERROR: vacuum_tank_rear_m must be at least 0.3 m behind the front face of the rear bank (%g m)\n", rearBankFront / Units::m);
      return false;
    }
    if (getParameterDouble("vacuum_tank_rear_m")*Units::m + getParameterDouble("vacuum_tank_wall_mm")*Units::mm > 1.1*(1.0*Units::m + rearBankFront)) {
      printf("ERROR: the vacuum tank does not fit in the world volume\n");
      return false;
    }
  }
  return true;
}
