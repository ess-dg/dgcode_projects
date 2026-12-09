#include "GriffAnaUtils/All.hh"

#include "Core/FPE.hh"
#include "Utils/ArrayMath.hh"
#include "Utils/NeutronMath.hh"
#include "SimpleHists/HistCollection.hh"
#include "GriffB10Common/DetHitApproximation.hh"
#include <string>
#include <cmath>
#include <iostream>
#include <fstream>
#include "LOKI/DetectionFileCreator.hh"

#include "G4GeoLoki/PixelatedBanks.hh"
#include "G4GeoLoki/BcsTube.hh"
//Griff analysis. See https://confluence.esss.lu.se/display/DGCODE/Griff for more info.

#ifndef M_PI
#define M_PI  3.14159265358979323846  //  pi
#endif

namespace {
  // segments in the volumes whose (logical) name starts with a prefix, e.g. the parts B4CPanel-<drawing>.<k> of a panel
  bool startsWith(const std::string& name, const char* prefix) { return name.rfind(prefix, 0) == 0; }
  class SegmentFilter_VolumePrefix : public GriffAnaUtils::ISegmentFilter {
  public:
    explicit SegmentFilter_VolumePrefix(const std::string& prefix) : m_prefix(prefix) {}
    bool filter(const GriffDataRead::Segment* segment) const override { return startsWith(segment->volumeName(), m_prefix.c_str()); }
  private:
    std::string m_prefix;
  };
}

int main(int argc, char**argv) {

  bool createDetectionMcplFile = true;
  std::string tmp;
  for (int i=1;i<argc;++i) {
    tmp=argv[i];
    if (tmp=="--nodetfile" ) {
      createDetectionMcplFile = false;
    }
  }

  Core::catch_fpe();
  GriffDataReader dr(argc,argv);

  auto setup = dr.setup();
  auto &geo = setup->geo();
  auto &gen = setup->gen();
  auto userData = setup->userData();
  //printf("QQQ=============  %s \n", geo.getName().c_str());
  if (geo.getName()!="G4GeoLoki/GeoBCSBanks") {
    printf("Error: Wrong setup for this analysis\n");
    return 1;
  }

  setup->dump();


  DetHitApproximation hit(&dr,1.2*Units::cm,120*Units::keV,"CountingGas" ); // defined for He3 gas

  GriffAnaUtils::SegmentIterator segments_gas(&dr);
  segments_gas.addFilter(new GriffAnaUtils::SegmentFilter_Volume("CountingGas"));

  GriffAnaUtils::TrackIterator primary_neutrons(&dr);
  primary_neutrons.addFilter(new GriffAnaUtils::TrackFilter_Primary());
  primary_neutrons.addFilter(new GriffAnaUtils::TrackFilter_PDGCode(2112));

  GriffAnaUtils::SegmentIterator segments_TubeWall(&dr);
  segments_TubeWall.addFilter(new GriffAnaUtils::SegmentFilter_Volume(BcsTube::tubeWallName.c_str()));
  segments_TubeWall.addFilter(new GriffAnaUtils::TrackFilter_Primary());
  segments_TubeWall.addFilter(new GriffAnaUtils::TrackFilter_PDGCode(2112));

  GriffAnaUtils::SegmentIterator segments_B4CPanel(&dr);
  segments_B4CPanel.addFilter(new SegmentFilter_VolumePrefix("B4CPanel-"));
  segments_B4CPanel.addFilter(new GriffAnaUtils::TrackFilter_Primary());
  segments_B4CPanel.addFilter(new GriffAnaUtils::TrackFilter_PDGCode(2112));

  SimpleHists::HistCollection hc;

  double preGeant4Distance = 0*Units::m; // the distance the particle's initial TOF corresponds to
  double nominalSamplePosDistance = 23.6*Units::m; // hard-coded default for backward compatibility
  if (gen.getName()=="LOKI.FloodSourceGen/FloodSourceGen" || gen.getName()=="G4MCPLPlugins/MCPLGen") {
    if(userData.count("nominal_source_sample_distance_meters")) {
      nominalSamplePosDistance = std::stod(userData["nominal_source_sample_distance_meters"].c_str())*Units::m;
    }
    else if (gen.hasParameterDouble("source_sample_distance_meters")) { //old variable name, kept for backward compatibility
      nominalSamplePosDistance = gen.getParameterDouble("source_sample_distance_meters") *Units::m;
    }
    double nominalSamplePosToGeneratorDistance = 0.0; //distance between the nominal sample position and the particle generator
    if(gen.getName()=="G4MCPLPlugins/MCPLGen") {
      nominalSamplePosToGeneratorDistance = 0.2; //default kept for old MCPL files
      if(userData.count("sample_mcpl_distance_m")) {
        nominalSamplePosToGeneratorDistance = std::stod(userData["sample_mcpl_distance_m"].c_str()) *Units::m;
      }
    }
    else if(gen.hasParameterDouble("gen_z_offset_meters")) {
      nominalSamplePosToGeneratorDistance = gen.getParameterDouble("gen_z_offset_meters") *Units::m;
    }
    preGeant4Distance = nominalSamplePosDistance + nominalSamplePosToGeneratorDistance; //approximation, mainly ignoring x and y
  }

  // bank placements used by the simulation (files from before the bank_calibration parameter: nominal)
  const std::string bankCalibrationName = geo.hasParameterString("bank_calibration") ? geo.getParameterString("bank_calibration") : BankCalibration::nominalName;
  // the text of the calibration recorded by the simulation (the same placements even if the file changed or is not
  // there); files without it: the calibration of that name
  const BankCalibration bankCalibration = setup->userData().count("bank_calibration_text")
    ? BankCalibration::fromText(bankCalibrationName, setup->userData().at("bank_calibration_text"))
    : BankCalibration::load(bankCalibrationName);
  PixelatedBanks* banks;
  const double detectorCarriage = setup->geo().getParameterDouble("detector_carriage_mm") *Units::mm;
  int strawPixelNumber = 0;
  if(userData.count("analysis_straw_pixel_number")){
    strawPixelNumber = std::stoi(userData["analysis_straw_pixel_number"].c_str());
    banks = new PixelatedBanks(detectorCarriage, strawPixelNumber, 9, bankCalibration);
  }
  else{ // use default rear bank pixel number
    banks = new PixelatedBanks(detectorCarriage, PixelatedBanks::defaultNumberOfPixelsInStraw, 9, bankCalibration);
    strawPixelNumber = banks->getNumberOfPixelsInStraw(0);//NOTE: assuming same number of pixels for each bank
  }

  bool (*bankFilter) (int);
  bankFilter = [](int bankId) {(void)bankId; return true;}; //allow all banks by default
  if(userData.count("aiming_bank_id") && userData["aiming_bank_id"]!=""){
    int bankFilterNumber = std::stoi(userData["aiming_bank_id"]);
    switch(bankFilterNumber) {
      case 0:
        bankFilter = [](int bankId) { return bankId == 0; }; break;
      case 1:
        bankFilter = [](int bankId) { return bankId == 1; }; break;
      case 2:
        bankFilter = [](int bankId) { return bankId == 2; }; break;
      case 3:
        bankFilter = [](int bankId) { return bankId == 3; }; break;
      case 4:
        bankFilter = [](int bankId) { return bankId == 4; }; break;
      case 5:
        bankFilter = [](int bankId) { return bankId == 5; }; break;
      case 6:
        bankFilter = [](int bankId) { return bankId == 6; }; break;
      case 7:
        bankFilter = [](int bankId) { return bankId == 7; }; break;
      case 8:
        bankFilter = [](int bankId) { return bankId == 8; }; break;
      case 1234:
        bankFilter = [](int bankId) { return bankId == 1 || bankId == 2 || bankId == 3 || bankId == 4; }; break;
      case 5678:
        bankFilter = [](int bankId) { return bankId == 5 || bankId == 6 || bankId == 7 || bankId == 8; }; break;
    }
  }

  const double tubeRadius = BcsTube::getTubeOuterRadius(); //12.7;
  const double ymin = -53; //20+1 tube in negative direction
  const int binsy = 1060/2;
  const int binsz = 160;
  int thetabins = 550/2;
  const double trueThetaMax = 55;
  const double rearBankFront = banks->getRearBankFrontFaceCentre()[2]; // the front face of the rear bank (z)
  const double zmin = (rearBankFront - tubeRadius) - 20; //[mm]  //4967 for the front face at 5 m
  const double zmax = (rearBankFront - tubeRadius) + 140; //[mm //]5127 for the front face at 5 m

  auto h_neutron_xy_conv = hc.book2D("Neutron xy (conv)", 2500, -1250, 1250, 2500, -1250, 1250, "neutron_xy_conv");
       h_neutron_xy_conv->setXLabel("-x [mm]");
       h_neutron_xy_conv->setYLabel("y [mm]");

  auto h_neutron_xy_hit = hc.book2D("Neutron xy (hit)", 2500, -1250, 1250, 2500, -1250, 1250, "neutron_xy_hit");
       h_neutron_xy_hit->setXLabel("-x [mm]");
       h_neutron_xy_hit->setYLabel("y [mm]");

  auto h_neutron_zy_conv = hc.book2D("Neutron zy (conv)", binsz, zmin, zmax, binsy/2, ymin, -ymin, "neutron_yz_conv");
       h_neutron_zy_conv->setXLabel("z [mm]");
       h_neutron_zy_conv->setYLabel("y [cm]");

  auto h_neutron_zy_hit = hc.book2D("Neutron zy (hit)", binsz, zmin, zmax, binsy/2, ymin, -ymin, "neutron_yz_hit");
       h_neutron_zy_hit->setXLabel("z [mm]");
       h_neutron_zy_hit->setYLabel("y [cm]");


  auto h_neutron_zy_big_conv = hc.book2D("Neutron zy big scale (conv)", 5200, 0, 5200, 2200, -1000, 1200, "neutron_zy_big_conv");
       h_neutron_zy_big_conv->setXLabel("z [mm]");
       h_neutron_zy_big_conv->setYLabel("y [mm]");

  auto h_neutron_zx_big_conv = hc.book2D("Neutron zx big scale (conv)", 5200, 0, 5200, 2500, -1250, 1250, "neutron_zx_big_conv");
       h_neutron_zx_big_conv->setXLabel("z [mm]");
       h_neutron_zx_big_conv->setYLabel("x [mm]");

  auto h_neutron_theta = hc.book1D("Neutron true theta (all events)", thetabins, 0, trueThetaMax, "neutron_true_theta");
       h_neutron_theta->setXLabel("Angle [degree]");

  auto h_neutron_theta_conv = hc.book1D("Neutron theta (conv)", thetabins, 0, trueThetaMax, "neutron_theta_conv");
       h_neutron_theta_conv->setXLabel("Angle [degree]");

  auto h_neutron_theta_hit = hc.book1D("Neutron theta (hit)", thetabins, 0, trueThetaMax, "neutron_theta_hit");
       h_neutron_theta_hit->setXLabel("Angle [degree]");

  auto h_neutron_bank_theta_hit = hc.book2D("Neutron Theta for banks [degree](hit)", thetabins, 0, trueThetaMax, 9, 0, 9, "neutron_bank_theta_hit");
       h_neutron_bank_theta_hit->setXLabel("Theta [degree]");
       h_neutron_bank_theta_hit->setYLabel("Bank id");

  const int numberOfPixels = banks->getTotalNumberOfPixels();
  const int numberOfStraws = numberOfPixels/strawPixelNumber;
  printf("Total number of pixels: %d\n", numberOfPixels);
  printf("Number of pixels per straw: %d\n", strawPixelNumber);
  printf("Number of straws: %d\n", numberOfStraws);

  DetectionFileCreator* detectionFile = nullptr;
  if (createDetectionMcplFile == true) {
    userData["bank_calibration"] = bankCalibrationName; // (checked by the LokiMantid scripts)
    if (!bankCalibration.isNominal())
      printf("WARNING: detectionEvents.mcpl: the simulation used bank_calibration=%s, but the LokiMantid scripts (Mantid "
             "instrument definition) assume the nominal geometry (%s): its pixel positions in Mantid would be wrong "
             "(see LokiMantid/python/workspaceCreator.py).\n", bankCalibrationName.c_str(), BankCalibration::nominalName.c_str());
    // MCPL input without a universal weight (e.g. the McStas weights): the detection events keep the weights
    const bool weighted = gen.getName()=="G4MCPLPlugins/MCPLGen"
      && (!userData.count("mcpl_universal_weight") || std::stod(userData["mcpl_universal_weight"]) == 0.0);
    detectionFile = new DetectionFileCreator("detectionEvents.mcpl", userData, weighted);
  }
  // auto h_neutron_pixel_hit_count = hc.book1D("Number of hits in pixels (all banks)", numberOfPixels, 0, numberOfPixels, "neutron_pixel_hit_count");
  //      h_neutron_pixel_hit_count->setXLabel("Pixel ID");
  // auto h_neutron_pixel_hit_weight = hc.book1D("Sum weight of hits in pixels (all banks)", numberOfPixels, 0, numberOfPixels, "neutron_pixel_hit_weight");
  //      h_neutron_pixel_hit_weight->setXLabel("Pixel ID");
  auto h_neutron_pixel_hit = hc.book2D("Sum weight of hits in pixels (hit)", strawPixelNumber, 0, strawPixelNumber, numberOfStraws, 0, numberOfStraws, "h_neutron_pixel_hit");
       h_neutron_pixel_hit->setXLabel("Pixel ID along straw");
       h_neutron_pixel_hit->setYLabel("Straw ID");
  // the sum of the squared weights (the variances of h_neutron_pixel_hit), for the HDF5 output (sb_lokioutput_writehdf5); its
  // comment records the geometry of the pixel ids (also keeps runs of different geometries from being merged)
  auto h_neutron_pixel_hit_w2 = hc.book2D("Sum of squared weights of hits in pixels (hit)", strawPixelNumber, 0, strawPixelNumber, numberOfStraws, 0, numberOfStraws, "h_neutron_pixel_hit_w2");
       h_neutron_pixel_hit_w2->setXLabel("Pixel ID along straw");
       h_neutron_pixel_hit_w2->setYLabel("Straw ID");
  {
    char carriageText[64];
    snprintf(carriageText, sizeof(carriageText), "%.17g", detectorCarriage/Units::mm);
    h_neutron_pixel_hit_w2->setComment("detector_carriage_mm=" + std::string(carriageText) + "\n"
                                       + "straw_pixel_number=" + std::to_string(strawPixelNumber) + "\n"
                                       + "bank_calibration=" + bankCalibrationName + "\n"
                                       + "bank_calibration_text:\n" + bankCalibration.text());
  }

  const int numberOfStrawsInRearBank = banks->getNumberOfPixels(0) / strawPixelNumber;
  auto h_neutron_pixel_rear_hit = hc.book2D("Sum weight of hits in pixels of rear bank (hit)", strawPixelNumber, 0, strawPixelNumber, numberOfStrawsInRearBank, 0, numberOfStrawsInRearBank, "h_neutron_pixel_rear_hit");
       h_neutron_pixel_rear_hit->setXLabel("Pixel ID along straw");
       h_neutron_pixel_rear_hit->setYLabel("Straw ID");

  auto h_neutron_bankIncidentCounter = hc.book1D("Incident neutron counter for the 9 banks", 9, 0, 9, "neutron_bankIncidentCounter");
       h_neutron_bankIncidentCounter->setXLabel("Bank id");

  auto h_neutron_nonFirstBankIncident = hc.book1D("Incident neutrons for banks (only neutrons which had entered different banks previousl)", 9, 0, 9, "neutron_nonFirstBankIncident");
       h_neutron_nonFirstBankIncident->setXLabel("Bank id");

  auto h_neutron_bankToBankIncident = hc.book2D("Incident neutrons for banks (only neutrons which had entered different banks previousl)", 9, 0, 9, 9, 0, 9,"neutron_bankToBankIncident");
       h_neutron_bankToBankIncident->setXLabel("Bank id (hit)");
       h_neutron_bankToBankIncident->setYLabel("Bank id (previous)");

  auto h_neutron_bankLayerConvCounter = hc.book2D("Neutron conversion counter for 4 layers of 9 banks", 9, 0, 9, 4, 0, 4, "neutron_bankLayerConvCounter");
       h_neutron_bankLayerConvCounter->setXLabel("Bank id");
       h_neutron_bankLayerConvCounter->setYLabel("Layer number");

  auto h_neutron_bankLayerHitCounter = hc.book2D("Neutron hit counter for 4 layers of 9 banks", 9, 0, 9, 4, 0, 4, "neutron_bankLayerHitCounter");
       h_neutron_bankLayerHitCounter->setXLabel("Bank id");
       h_neutron_bankLayerHitCounter->setYLabel("Layer number");

  auto h_neutron_LayerConvCounter = hc.book1D("Neutron conversion counter for 4 layers", 4, 0, 4, "neutron_LayerConvCounter");
       h_neutron_LayerConvCounter->setXLabel("Layer number");

  auto h_neutron_LayerHitCounter = hc.book1D("Neutron hit counter for 4 layers", 4, 0, 4, "neutron_layerHitCounter");
       h_neutron_LayerHitCounter->setXLabel("Layer number");

  auto h_layer_neutronNr_all = hc.book1D("Number of neutrons entering each layer", 4, 0, 4, "layer_neutronNr_all");

  auto h_layer_lambda = hc.book2D("Incident neutron wavelength for layers", 325, 0, 14, 4, 0, 4, "layer_lambda");
       h_layer_lambda->setXLabel("Wavelength [angstrom]");
       h_layer_lambda->setYLabel("Layer number");

  auto h_layer_lambda_hit = hc.book2D("Detection neutron wavelength for layers", 325, 0, 14, 4, 0, 4, "layer_lambda_hit");
       h_layer_lambda_hit->setXLabel("Wavelength [angstrom]");
       h_layer_lambda_hit->setYLabel("Layer number");

  auto h_bank_lambda = hc.book2D("Incident neutron wavelength for banks", 325, 0, 14, 9, 0, 9, "bank_lambda");
       h_bank_lambda->setXLabel("Wavelength [angstrom]");
       h_bank_lambda->setYLabel("Bank id");

  auto h_bank_lambda_hit = hc.book2D("Neutron wavelength for banks (hit)", 325, 0, 14, 9, 0, 9, "bank_lambda_hit");
       h_bank_lambda_hit->setXLabel("Wavelength [angstrom]");
       h_bank_lambda_hit->setYLabel("Bank id");

  auto h_neutron_Q_hit = hc.book1D("Neutron Q [1/angstrom] (hit)", 1000, 0, 2, "neutron_Q_hit");
       h_neutron_Q_hit->setXLabel("Q [1/angstrom]");

  auto h_neutron_Q_rear_bank_hit = hc.book1D("Neutron Q rear [1/angstrom] (hit)", 1000, 0, 2, "neutron_Q_rear_bank_hit");
       h_neutron_Q_rear_bank_hit->setXLabel("Q [1/angstrom]");

  auto h_neutron_bank_Q_hit = hc.book2D("Neutron Q for banks [1/angstrom] (hit)", 250, 0, 2, 9, 0, 9, "neutron_bank_Q_hit");
       h_neutron_bank_Q_hit->setXLabel("Q [1/angstrom]");
       h_neutron_bank_Q_hit->setYLabel("Bank id");



  auto h_neutron_counters = hc.bookCounts("General neutron counters","neutron_counters"); /////////////
  //auto count_entering_aluminium = h_neutron_counter->addCounter("count_entering_aluminium");
  auto count_initial_neutrons = h_neutron_counters->addCounter("count_initial_neutrons");
  auto count_neutrons_entering_aluminium = h_neutron_counters->addCounter("count_neutrons_entering_aluminium");
  auto count_neutrons_converted = h_neutron_counters->addCounter("count_neutrons_converted");
  auto count_neutrons_hit = h_neutron_counters->addCounter("count_neutrons_hit");
  auto count_neutrons_entering_B4CPanel = h_neutron_counters->addCounter("count_neutrons_entering_B4CPanel");
  //auto count_neutrons_enter_B4CPanel_before_TubeWall = h_neutron_counters->addCounter("count_neutrons_enter_B4CPanel_before_TubeWall");
  //auto count_neutrons_enter_B4CPanel_after_TubeWall = h_neutron_counters->addCounter("count_neutrons_enter_B4CPanel_after_TubeWall");

  auto neutron_ending_counters = hc.bookCounts("General neutron counters","neutron_ending_counters"); /////////////
  auto count_neutrons_abs_TubeWall = neutron_ending_counters->addCounter("count_neutrons_abs_TubeWall");
  auto count_neutrons_abs_StrawWall = neutron_ending_counters->addCounter("count_neutrons_abs_StrawWall");
  auto count_neutrons_abs_Converter = neutron_ending_counters->addCounter("count_neutrons_abs_Converter");
  auto count_neutrons_abs_B4CPanel = neutron_ending_counters->addCounter("count_neutrons_abs_B4CPanel");
  auto count_neutrons_abs_AlPanel = neutron_ending_counters->addCounter("count_neutrons_abs_AlPanel");
  auto count_neutrons_abs_BoronMask = neutron_ending_counters->addCounter("count_neutrons_abs_BoronMask");
  auto count_neutrons_abs_Gas = neutron_ending_counters->addCounter("count_neutrons_abs_Gas");
  auto count_neutrons_end_World = neutron_ending_counters->addCounter("count_neutrons_end_World");

  while (dr.loopEvents()) {
    while (auto neutron = primary_neutrons.next()) {
      count_initial_neutrons += 1;

      auto segBegin = neutron->segmentBegin();
      auto stepFirst = segBegin->firstStep();
      const double initialPosition[] = {stepFirst->preGlobalX(), stepFirst->preGlobalY(), stepFirst->preGlobalZ()};

      auto dir_true = stepFirst->preMomentumArray();
      const double theta_true = Utils::theta(dir_true)/Units::deg;
      h_neutron_theta->fill(theta_true, neutron->weight());

      double neutron_weight = 0.0;

      bool firstBankEnter = true;

      int previousLayerNumber = -42; //anything except [0-6] would do it
      int layerNumber = 0;
      int previousBankNumber = -42; //anything except [0-6] would do it
      int bankNumber = 0;
      while (auto tubeWallSegment = segments_TubeWall.next()) { // loop over all segments of the TubeWall

        bankNumber = (int)tubeWallSegment->volumeCopyNumber(2);
        const int tubeId = (int)tubeWallSegment->volumeCopyNumber();
        layerNumber = banks->getTubeLayerId(bankNumber, tubeId);
        neutron_weight = tubeWallSegment->getTrack()->weight();


        if (layerNumber != previousLayerNumber && tubeWallSegment->startEKin()) {
          previousLayerNumber = layerNumber;

          h_layer_neutronNr_all->fill(layerNumber, neutron_weight);

          const double actualEkin = tubeWallSegment->startEKin();
          const double actualLambda = Utils::neutronEKinToWavelength(actualEkin) / Units::angstrom;
          h_layer_lambda->fill(actualLambda, layerNumber, neutron_weight);
        }
        if (bankNumber!= previousBankNumber) { //his includes first enter
          if (!firstBankEnter) {
            h_neutron_nonFirstBankIncident->fill(bankNumber, neutron_weight);
            h_neutron_bankToBankIncident->fill(bankNumber, previousBankNumber, neutron_weight);
          }
          firstBankEnter = false;

          previousBankNumber = bankNumber;
          h_neutron_bankIncidentCounter->fill(bankNumber, neutron_weight);

          const double actualEkin = tubeWallSegment->startEKin();
          const double actualLambda = Utils::neutronEKinToWavelength(actualEkin) / Units::angstrom;
          h_bank_lambda->fill(actualLambda, bankNumber, neutron_weight);
        }
      }
      segments_TubeWall.reset(); //it is needed

      if (segments_TubeWall.next()) {
        count_neutrons_entering_aluminium += 1;
      }
      segments_TubeWall.reset(); //it is done for each event automatically

      if (segments_B4CPanel.next()) {
        count_neutrons_entering_B4CPanel += 1;
      }

      auto segL = neutron->lastSegment();
      if (segL->volumeName()=="Converter") {
        count_neutrons_converted += 1;
        count_neutrons_abs_Converter += 1;

        auto stepL = segL->lastStep();
        const double position_conv[3] = {stepL->postGlobalX(), stepL->postGlobalY(), stepL->postGlobalZ()};

        double dir_conv[3];
        Utils::subtract(stepL->postGlobalArray(), stepFirst->preGlobalArray(), dir_conv);
        const double theta_conv = Utils::theta(dir_conv)/Units::deg;
        h_neutron_theta_conv->fill(theta_conv, neutron->weight());

        /// volumeCopyNumber() = CountingGas; volumeCopyNumber(1) = Converter; volumeCopyNumber(2) = straw wall; volumeCopyNumber(3) = EmptyTube;
        /// volumeCopyNumber(4) = TubeWall; volumeCopyNumber(5) = EmptyPackBox; volumeCopyNumber(6) = Bank; volumeCopyNumber(7) = World
        const int strawId_conv = segL->volumeCopyNumber(1);
        const int tubeId_conv = segL->volumeCopyNumber(3);
        const int bankId_conv = segL->volumeCopyNumber(5);

        h_neutron_zy_conv->fill(position_conv[2]/Units::mm, position_conv[1]/Units::cm, neutron->weight());
        h_neutron_zy_big_conv->fill(position_conv[2]/Units::mm, position_conv[1]/Units::mm, neutron->weight());

        h_neutron_zx_big_conv->fill(position_conv[2]/Units::mm, position_conv[0]/Units::mm, neutron->weight());

        h_neutron_xy_conv->fill(-position_conv[0]/Units::mm, position_conv[1]/Units::mm, neutron->weight());

        const int layerNumber_conv = banks->getTubeLayerId(bankId_conv, tubeId_conv);
        h_neutron_bankLayerConvCounter->fill(bankId_conv, layerNumber_conv, neutron->weight());
        h_neutron_LayerConvCounter->fill(layerNumber_conv, neutron->weight());

        if (hit.eventHasHit()) {
          count_neutrons_hit += 1;
          const double position_hit[3] = {hit.eventHitPositionX(), hit.eventHitPositionY(), hit.eventHitPositionZ()};

          h_neutron_zy_hit->fill(position_hit[2]/Units::mm, position_hit[1]/Units::cm, hit.eventHitWeight());
          h_neutron_xy_hit->fill(-position_hit[0]/Units::mm, position_hit[1]/Units::mm, hit.eventHitWeight());

          const double theta_hit = Utils::theta(hit.eventHitPosition())/Units::deg;
          h_neutron_theta_hit->fill(theta_hit, hit.eventHitWeight());

          const int pixelId = banks->getPixelId(bankId_conv, tubeId_conv, strawId_conv, position_hit[0], position_hit[1], position_hit[2]);
          //h_neutron_pixel_hit_count->fill(pixelId, 1);
          //h_neutron_pixel_hit_weight->fill(pixelId, hit.eventHitWeight());
          h_neutron_pixel_hit->fill(pixelId%strawPixelNumber, std::floor(pixelId/strawPixelNumber), hit.eventHitWeight());
          h_neutron_pixel_hit_w2->fill(pixelId%strawPixelNumber, std::floor(pixelId/strawPixelNumber), hit.eventHitWeight()*hit.eventHitWeight());


          h_neutron_bankLayerHitCounter->fill(bankId_conv, layerNumber_conv, hit.eventHitWeight());
          h_neutron_LayerHitCounter->fill(layerNumber_conv, hit.eventHitWeight());

          if (bankId_conv == 0) {
            h_neutron_pixel_rear_hit->fill(pixelId%strawPixelNumber, std::floor(pixelId/strawPixelNumber), hit.eventHitWeight());
          }

          //TODO should implement method (in PixelatedBanks class) to get positionOnWire_hit coordinate. Ask Judit, how it is done in real data reduction.
          const double generatorToExactHitPositionDistance = std::sqrt(std::pow((position_hit[0] - initialPosition[0]), 2) +
                                                                       std::pow((position_hit[1] - initialPosition[1]), 2) +
                                                                       std::pow((position_hit[2] - initialPosition[2]), 2));

          const double tof_hit = hit.eventHitTime()/Units::ms;
          double velocity_calculated = -1;
          if (tof_hit > 0.0) {
            velocity_calculated = ((generatorToExactHitPositionDistance + preGeant4Distance) / Units::m) / (hit.eventHitTime() / Units::second);
          }
          else {
            printf("Error in hit tof value, tof zero or negative \n");
            return 1;
          }
          const double lambda_hit_calculated = Utils::neutron_meters_per_second_to_angstrom(velocity_calculated);
          const double Q_hit_calculated = 4 * M_PI * sin(0.5 * theta_hit*Units::deg) / lambda_hit_calculated;
          h_neutron_Q_hit->fill(Q_hit_calculated, hit.eventHitWeight());
          h_neutron_bank_Q_hit->fill(Q_hit_calculated, bankId_conv, hit.eventHitWeight());
          h_neutron_bank_theta_hit->fill(theta_hit, bankId_conv, hit.eventHitWeight());

          if(bankId_conv == 0) {//rear bank only
            h_neutron_Q_rear_bank_hit->fill(Q_hit_calculated, hit.eventHitWeight());
          }

          h_bank_lambda_hit -> fill(lambda_hit_calculated, bankId_conv, hit.eventHitWeight());
          h_layer_lambda_hit->fill(lambda_hit_calculated, layerNumber_conv, hit.eventHitWeight()); // the layer of the conversion

          if (createDetectionMcplFile == true && bankFilter(bankId_conv)) {
            detectionFile->addDetectionEvent(pixelId, hit.eventHitTime()/Units::ms, hit.eventHitWeight());
          }
        } // end hit in event
      } // end if conversion condition
      else if (segL->volumeName().find("BoronMask-") != std::string::npos) {
        count_neutrons_abs_BoronMask += 1;
        //Count them for 9 banks?
        //Theta conv? to overlay with detection?
      }
      else if (segL->volumeName() == BcsTube::tubeWallName) {
        count_neutrons_abs_TubeWall += 1;
      }
      else if (segL->volumeName() == "StrawWall") {
        count_neutrons_abs_StrawWall += 1;
      }
      else if (segL->volumeName() == "EmptyTube" || segL->volumeName() == "CountingGas") {
        count_neutrons_abs_Gas += 1;
      }
      else if (startsWith(segL->volumeName(), "B4CPanel-")) { ///
        count_neutrons_abs_B4CPanel += 1;
      }
      else if (startsWith(segL->volumeName(), "AlPanel-")) {
        count_neutrons_abs_AlPanel += 1;
      }
      else if (segL->volumeName() == "World") {
        count_neutrons_end_World += 1;
      }
    }//end of loop over primary neutrons
  } //end of event loop

  delete detectionFile;

  hc.saveToFile("bcsloki_sans", true);

  return 0;
}
