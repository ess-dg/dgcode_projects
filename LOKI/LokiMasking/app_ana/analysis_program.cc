#include "GriffAnaUtils/All.hh"

#include "Core/FPE.hh"
#include "Utils/ArrayMath.hh"
#include "Utils/NeutronMath.hh"
#include "SimpleHists/HistCollection.hh"
#include <string>
#include <cmath>
#include <iostream>
#include <fstream>
#include "LokiMasking/MaskFileCreator.hh"
#include "G4GeoLoki/PixelatedBanks.hh"
#include "G4GeoLoki/BcsBanks.hh"
//Griff analysis. See https://confluence.esss.lu.se/display/DGCODE/Griff for more info.

#ifndef M_PI
#define M_PI 3.14159265358979323846 //  pi
#endif


int main(int argc, char **argv) {
  Core::catch_fpe();
  GriffDataReader dr(argc, argv);

  auto setup = dr.setup();
  auto &geo = setup->geo();

  if (geo.getName() != "G4GeoLoki/GeoBCSBanks") {
    printf("Error: Wrong setup for this analysis\n");
    return 1;
  }

  setup->dump();

  GriffAnaUtils::TrackIterator primary_geantinos(&dr);
  primary_geantinos.addFilter(new GriffAnaUtils::TrackFilter_Primary());
  // the primaries are geantinos or (for gravity) neutrons tracked with the empty physics list: both pass every volume
  primary_geantinos.addFilter(new GriffAnaUtils::TrackFilter_PDGCode(999, 2112));

  SimpleHists::HistCollection hc;

  auto userData = setup->userData();
  // bank placements used by the simulation (files from before the bank_calibration parameter: nominal)
  const std::string bankCalibrationName = geo.hasParameterString("bank_calibration") ? geo.getParameterString("bank_calibration") : BankCalibration::nominalName;
  // the text of the calibration recorded by the simulation (the same placements even if the file changed or is not
  // there); files without it: the calibration of that name
  const BankCalibration bankCalibration = setup->userData().count("bank_calibration_text")
    ? BankCalibration::fromText(bankCalibrationName, setup->userData().at("bank_calibration_text"))
    : BankCalibration::load(bankCalibrationName);
  PixelatedBanks* banks;
  const double rearDetectorDistance = setup->geo().getParameterDouble("rear_detector_distance_m") *Units::m;
  int strawPixelNumber = 0;
  if(userData.count("analysis_straw_pixel_number")){
    strawPixelNumber = std::stoi(userData["analysis_straw_pixel_number"].c_str());
    banks = new PixelatedBanks(rearDetectorDistance, strawPixelNumber, 9, bankCalibration);
  }
  else{ // use default rear bank pixel number
    banks = new PixelatedBanks(rearDetectorDistance, PixelatedBanks::defaultNumberOfPixelsInStraw, 9, bankCalibration);
    strawPixelNumber = banks->getNumberOfPixelsInStraw(0);//NOTE: assuming same number of pixels for each bank
  }

  const int numberOfPixels = banks->getTotalNumberOfPixels();

  auto h_geantino_pixel_enter = hc.book2D("Shows pixels the geantinos entered", strawPixelNumber, 0, strawPixelNumber, numberOfPixels / strawPixelNumber, 0, numberOfPixels / strawPixelNumber, "h_geantino_pixel_enter");
  h_geantino_pixel_enter->setXLabel("Pixel ID along straw");
  h_geantino_pixel_enter->setYLabel("Straw ID");

  auto h_geantino_pixel_enter_masked = hc.book2D("Shows pixels the geantinos entered without transmission through masks", strawPixelNumber, 0, strawPixelNumber, numberOfPixels / strawPixelNumber, 0, numberOfPixels / strawPixelNumber, "h_geantino_pixel_enter_masked");
  h_geantino_pixel_enter_masked->setXLabel("Pixel ID along straw");
  h_geantino_pixel_enter_masked->setYLabel("Straw ID");

  auto h_counters = hc.bookCounts("General geantino counters", "geantino_counters");
  auto countTestGeantino = h_counters->addCounter("all_geantino");
  auto countTestGeantinoAbsInMask = h_counters->addCounter("geantino_in_Mask");


  const int aiming_bank_id = std::stoi(userData["aiming_bank_id"]);
  const int numberOfBanks = 9; //TODO?

  std::vector<int> bankPixelLimits(numberOfBanks+1);
  for(int i=0; i<=numberOfBanks; i++) {
    bankPixelLimits[i] = banks->getBankPixelOffset(i);
  }

  const int indexOffset = 1; //detector IDs in the IDF (and ICD) file starts from 1 (as opposed to the zero-based numbering in the Geant4 geometry)
  MaskFileCreator masking("maskFile.xml", indexOffset, bankPixelLimits, aiming_bank_id);

  // masking rule (user data masking_rule; GRIFF files from before it: "any"):
  //  "aimed" (default): a pixel is seen only if the particle AIMED at it (the generator stores the aimed pixel id in the
  //    start time, in ns) reaches the aimed straw without crossing an absorber first; with the four corners of the
  //    pixel as aim points (and the union over the sample corners), the pixel is masked unless its whole outline is seen
  //  "any" (old): a pixel is seen if any particle enters it without crossing an absorber first (partially lit pixels
  //    can then be unmasked by particles aimed elsewhere)
  // pixel ids of the hits from the point where the particle ENTERS the converter layer
  const std::string maskingRule = userData.count("masking_rule") ? userData["masking_rule"] : "any";
  if (maskingRule != "aimed" && maskingRule != "any") {
    printf("Error: unknown masking_rule %s\n", maskingRule.c_str());
    return 1;
  }
  const int aimingStrawPixelNumber = userData.count("aiming_straw_pixel_number") ? std::stoi(userData["aiming_straw_pixel_number"]) : strawPixelNumber;
  if (maskingRule == "aimed" && aimingStrawPixelNumber != strawPixelNumber) {
    printf("Error: masking_rule=aimed needs aiming_straw_pixel_number == analysis_straw_pixel_number\n");
    return 1;
  }
  printf("Masking rule: %s\n", maskingRule.c_str());
  auto countAimedReached = h_counters->addCounter("aimed_straw_reached_unabsorbed");
  auto countAimedNotReached = h_counters->addCounter("aimed_straw_absorbed_or_missed");
  auto countEntryOtherPixel = h_counters->addCounter("aimed_straw_entered_in_other_pixel");

  while (dr.loopEvents()) {
    while (auto trk_geantino = primary_geantinos.next()) {
      countTestGeantino += 1;
      const long aimedPixelId = std::lround(trk_geantino->startTime() / Units::ns);
      bool aimedReached = false;

      bool geantinoAbsorbed = false;
      bool converterReached = false;
      for (auto seg = trk_geantino->segmentBegin(); seg != trk_geantino->segmentEnd(); ++seg) {

        // absorbers: the boron masks, the B4C/Al panels of the packs and the Gd paint of the rear calibration mask plate
        if (!geantinoAbsorbed && BcsBanks::isAbsorberVolume(seg->volumeName())) {
          // counted as "in mask" only if the absorber is crossed before any straw is reached
          // (the B4C panel behind the tubes of a bank is crossed by every geantino after its straws)
          if (!converterReached) {
            countTestGeantinoAbsInMask += 1;
          }
          geantinoAbsorbed = true;
          //break;
        }
        else if (seg->volumeName() == "Converter") {
          converterReached = true;
          const int strawId_conv = seg->volumeCopyNumber(1);
          const int tubeId_conv = seg->volumeCopyNumber(3);
          const int bankId_conv = seg->volumeCopyNumber(5);

          auto step = seg->firstStep(); // the entry point into the converter layer
          const int pixelId = banks->getPixelId(bankId_conv, tubeId_conv, strawId_conv, step->preGlobalX(), step->preGlobalY(), step->preGlobalZ());

          if (maskingRule == "any") {
            if (!geantinoAbsorbed && !masking.isPixelEntered(pixelId)) {
              h_geantino_pixel_enter_masked->fill(pixelId % strawPixelNumber, std::floor(pixelId / strawPixelNumber), 1);
              masking.setPixelEntered(pixelId);
            }
          }
          else if (!aimedReached && !geantinoAbsorbed && pixelId / strawPixelNumber == aimedPixelId / strawPixelNumber) {
            // the aimed straw, reached unabsorbed: the aimed pixel (the aim point) is seen
            aimedReached = true;
            if (pixelId != aimedPixelId)
              countEntryOtherPixel += 1;
            if (!masking.isPixelEntered(aimedPixelId)) {
              h_geantino_pixel_enter_masked->fill(aimedPixelId % strawPixelNumber, std::floor(aimedPixelId / strawPixelNumber), 1);
              masking.setPixelEntered(aimedPixelId);
            }
          }
          if (!masking.isPixelEnteredAimingCheck(pixelId)) { // check if all pixels are aimed at
            h_geantino_pixel_enter->fill(pixelId % strawPixelNumber, std::floor(pixelId / strawPixelNumber), 1);
            masking.setPixelEnteredAimingCheck(pixelId);
          }
        }
      }
      if (maskingRule == "aimed") {
        if (aimedReached) countAimedReached += 1;
        else countAimedNotReached += 1;
      }
    }
  }   //end of event loop

  masking.createMaskFile();
  hc.saveToFile("bcsloki_masking", true);

  return 0;
}
