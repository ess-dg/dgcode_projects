#include "G4GeoLoki/BankCalibration.hh"
#include "Core/FindData.hh"
#include "Units/Units.hh"
#include <cctype>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <stdexcept>

const std::string BankCalibration::nominalName = "nominal-geant4-geometry";
// the default calibration (a file in G4GeoLoki/data; see BankCalibration.hh for adding a new one)
const std::string BankCalibration::defaultName = "2026-September-SAM-606";

BankCalibration::BankCalibration()
  : m_name(nominalName), m_fileName("")
{
  m_hasBank.fill(false);
}

bool BankCalibration::isNominal() const {
  for (bool has : m_hasBank)
    if (has)
      return false;
  return true;
}

bool BankCalibration::hasBank(const int bankId) const {
  return 0 <= bankId && bankId <= 8 && m_hasBank[bankId];
}

const BankCalibration::Bank& BankCalibration::getBank(const int bankId) const {
  if (!hasBank(bankId))
    throw std::runtime_error("BankCalibration: bank " + std::to_string(bankId) + " is not calibrated in '" + m_name + "'");
  return m_banks[bankId];
}

BankCalibration BankCalibration::load(const std::string& name) {
  if (name == nominalName)
    return BankCalibration();
  if (name.empty())
    throw std::runtime_error("BankCalibration: empty calibration name (use '" + nominalName + "' for the nominal geometry)");
  BankCalibration calibration;
  if (name.find('/') != std::string::npos) {
    calibration = loadFile(name, "");
  }
  else {
    const std::string dataFileName = "bank_calibration_" + name + ".txt";
    const std::string path = Core::findData("G4GeoLoki", dataFileName);
    if (path.empty())
      throw std::runtime_error("BankCalibration: unknown bank calibration '" + name + "' (no data file G4GeoLoki/" + dataFileName
                               + "; use '" + nominalName + "' or the name of a file in G4GeoLoki/data)");
    calibration = loadFile(path, name);
  }
  calibration.m_name = name;
  return calibration;
}

namespace {
  double dot(const std::array<double,3>& a, const std::array<double,3>& b) {
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
  }
  std::array<double,3> cross(const std::array<double,3>& a, const std::array<double,3>& b) {
    return {a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0]};
  }
}

BankCalibration BankCalibration::loadFile(const std::string& fileName, const std::string& expectedName) {
  std::ifstream file(fileName);
  if (!file)
    throw std::runtime_error("BankCalibration: can not open the bank calibration file " + fileName);
  std::stringstream text;
  text << file.rdbuf();
  BankCalibration calibration = parse(text.str(), fileName, expectedName);
  calibration.m_fileName = fileName;
  return calibration;
}

BankCalibration BankCalibration::fromText(const std::string& name, const std::string& text) {
  if (text.empty()) {
    if (name != nominalName)
      throw std::runtime_error("BankCalibration: no text for the bank calibration '" + name + "'");
    return BankCalibration();
  }
  BankCalibration calibration = parse(text, "the recorded bank calibration '" + name + "'",
                                      name.find('/') == std::string::npos ? name : "");
  calibration.m_name = name;
  return calibration;
}

BankCalibration BankCalibration::parse(const std::string& text, const std::string& source, const std::string& expectedName) {
  std::istringstream file(text);
  auto fail = [&source](int lineNumber, const std::string& message) {
    throw std::runtime_error("BankCalibration: " + source + ":" + std::to_string(lineNumber) + ": " + message);
  };

  BankCalibration calibration;
  calibration.m_text = text;
  bool formatSeen = false;
  bool nameSeen = false;
  int version = 0;
  bool directionSeen = false;
  std::string line;
  int lineNumber = 0;
  while (std::getline(file, line)) {
    lineNumber++;
    std::istringstream words(line);
    std::string key;
    if (!(words >> key) || key[0] == '#')
      continue; // empty or comment line
    if (!formatSeen) {
      std::string extra;
      if (key != "loki_bank_calibration" || !(words >> version) || (words >> extra))
        fail(lineNumber, "the first line must be 'loki_bank_calibration <version>'");
      if (version != 2)
        fail(lineNumber, "unsupported format version " + std::to_string(version) + " (supported: 2)");
      formatSeen = true;
    }
    else if (key == "carriage_direction") {
      if (!nameSeen || directionSeen || !calibration.isNominal())
        fail(lineNumber, "one 'carriage_direction' line, after 'name' and before the bank lines");
      std::array<double,3> direction;
      for (double& value : direction)
        if (!(words >> value) || !std::isfinite(value))
          fail(lineNumber, "carriage_direction needs 3 finite numbers");
      std::string extra;
      if (words >> extra)
        fail(lineNumber, "unexpected value '" + extra + "' after the 3 numbers of carriage_direction");
      if (std::abs(std::sqrt(dot(direction, direction)) - 1) > 1e-12)
        fail(lineNumber, "carriage_direction must be a unit vector");
      if (direction[2] <= 0)
        fail(lineNumber, "carriage_direction: z must be positive (along the beam)");
      calibration.m_carriageDirection = direction;
      directionSeen = true;
    }
    else if (key == "name") {
      std::string fileCalibrationName, extra;
      if (nameSeen || !(words >> fileCalibrationName) || (words >> extra))
        fail(lineNumber, "invalid or repeated 'name' line ('name <name>')");
      for (const char character : fileCalibrationName)
        if (!std::isalnum(static_cast<unsigned char>(character)) && character != '.' && character != '_' && character != '-')
          fail(lineNumber, "invalid calibration name '" + fileCalibrationName + "' (letters, digits, '.', '_', '-')");
      if (fileCalibrationName == nominalName)
        fail(lineNumber, "the name '" + nominalName + "' is reserved for the built-in nominal geometry");
      if (!expectedName.empty() && fileCalibrationName != expectedName)
        fail(lineNumber, "the calibration name '" + fileCalibrationName + "' does not match the requested '" + expectedName + "'");
      nameSeen = true;
    }
    else if (key == "bank") {
      if (!nameSeen)
        fail(lineNumber, "the 'name' line must come before the bank lines");
      if (!directionSeen)
        fail(lineNumber, "the 'carriage_direction' line must come before the bank lines");
      int bankId = -1;
      std::array<double,12> values;
      if (!(words >> bankId))
        fail(lineNumber, "invalid bank id");
      for (double& value : values)
        if (!(words >> value) || !std::isfinite(value))
          fail(lineNumber, "a bank line needs the bank id and 12 finite numbers (F, u, w, n)");
      std::string extra;
      if (words >> extra)
        fail(lineNumber, "unexpected value '" + extra + "' after the 12 numbers of the bank line");
      if (bankId < 0 || bankId > 8)
        fail(lineNumber, "invalid bank id " + std::to_string(bankId) + " (0-8)");
      if (calibration.m_hasBank[bankId])
        fail(lineNumber, "bank " + std::to_string(bankId) + " appears twice");

      Bank bank;
      for (int i = 0; i < 3; i++) {
        bank.frontFaceCentre[i] = values[i] * Units::mm;
        bank.alongTubes[i] = values[3 + i];
        bank.acrossTubes[i] = values[6 + i];
        bank.layerNormal[i] = values[9 + i];
      }
      // (u, w, n) must be a right-handed orthonormal basis, n pointing away from the sample
      const double tolerance = 1e-9;
      const auto& u = bank.alongTubes;
      const auto& w = bank.acrossTubes;
      const auto& n = bank.layerNormal;
      if (std::abs(dot(u, u) - 1) > tolerance || std::abs(dot(w, w) - 1) > tolerance || std::abs(dot(n, n) - 1) > tolerance)
        fail(lineNumber, "u, w and n must be unit vectors");
      if (std::abs(dot(u, w)) > tolerance || std::abs(dot(u, n)) > tolerance || std::abs(dot(w, n)) > tolerance)
        fail(lineNumber, "u, w and n must be perpendicular to each other");
      if (dot(cross(u, w), n) < 0)
        fail(lineNumber, "n must be u x w (right-handed basis), got -(u x w)");
      if (dot(n, bank.frontFaceCentre) <= 0)
        fail(lineNumber, "the layer normal n must point away from the sample");
      const double distance = std::sqrt(dot(bank.frontFaceCentre, bank.frontFaceCentre));
      if (distance < 0.5 * Units::m || distance > 20 * Units::m)
        fail(lineNumber, "implausible front face centre: " + std::to_string(distance / Units::mm)
                         + " mm from the sample (0.5-20 m; the values must be in mm)");

      calibration.m_banks[bankId] = bank;
      calibration.m_hasBank[bankId] = true;
    }
    else {
      fail(lineNumber, "unknown line '" + key + "'");
    }
  }
  if (!formatSeen || !nameSeen || !directionSeen)
    fail(lineNumber, "incomplete file (the 'loki_bank_calibration', 'name' and 'carriage_direction' lines are required)");
  if (calibration.isNominal())
    fail(lineNumber, "no bank line (use '" + nominalName + "' for the nominal geometry)");
  return calibration;
}

std::map<int, std::array<double,3>> BankCalibration::parseShifts(const std::string& shifts) {
  std::map<int, std::array<double,3>> out;
  std::stringstream items(shifts);
  std::string item;
  while (std::getline(items, item, ';')) {
    if (item.find_first_not_of(" \t") == std::string::npos)
      continue;
    const auto colon = item.find(':');
    std::array<double,3> shift;
    int bankId = -1;
    try {
      size_t used = 0;
      bankId = std::stoi(item.substr(0, colon), &used);
      if (colon == std::string::npos || item.substr(0, colon).find_first_not_of(" \t", used) != std::string::npos)
        throw std::invalid_argument(item);
      std::stringstream values(item.substr(colon + 1));
      std::string value;
      int n = 0;
      while (std::getline(values, value, ',')) {
        if (n == 3)
          throw std::invalid_argument(item);
        shift[n++] = std::stod(value) * Units::mm;
      }
      if (n != 3)
        throw std::invalid_argument(item);
    }
    catch (const std::logic_error&) {
      throw std::runtime_error("BankCalibration: invalid bank shift '" + item + "' (bank:dx,dy,dz in mm)");
    }
    if (bankId < 0 || bankId > 8)
      throw std::runtime_error("BankCalibration: invalid bank id in the bank shift '" + item + "' (0-8)");
    if (out.count(bankId))
      throw std::runtime_error("BankCalibration: bank " + std::to_string(bankId) + " is shifted twice");
    for (const double value : shift)
      if (!std::isfinite(value))
        throw std::runtime_error("BankCalibration: invalid bank shift '" + item + "'");
    if (bankId == 0 && shift[2] != 0.0)
      throw std::runtime_error("BankCalibration: the rear bank (0) moves with detector_carriage_mm (along the carriage direction), not with a shift along z: '" + item + "'");
    out[bankId] = shift;
  }
  return out;
}

namespace {
  // a bank line of a calibration file, in full precision
  std::string bankLine(const int bankId, const BankCalibration::Bank& bank) {
    char buffer[512];
    std::snprintf(buffer, sizeof(buffer), "bank %d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g", bankId,
                  bank.frontFaceCentre[0] / Units::mm, bank.frontFaceCentre[1] / Units::mm, bank.frontFaceCentre[2] / Units::mm,
                  bank.alongTubes[0], bank.alongTubes[1], bank.alongTubes[2], bank.acrossTubes[0], bank.acrossTubes[1],
                  bank.acrossTubes[2], bank.layerNormal[0], bank.layerNormal[1], bank.layerNormal[2]);
    return buffer;
  }
}

BankCalibration BankCalibration::shifted(const std::string& shifts) const {
  const auto parsed = parseShifts(shifts);
  if (parsed.empty())
    return *this;
  BankCalibration out = *this;
  for (const auto& [bankId, shift] : parsed) {
    if (!hasBank(bankId))
      throw std::runtime_error("BankCalibration: bank " + std::to_string(bankId) + " can not be shifted: it is not in the calibration '"
                               + m_name + "'");
    for (int i = 0; i < 3; i++)
      out.m_banks[bankId].frontFaceCentre[i] += shift[i];
  }
  // the text: the shifted bank lines replaced (full precision), the shifts noted in a comment
  std::istringstream lines(m_text);
  std::ostringstream text;
  std::string line;
  while (std::getline(lines, line)) {
    std::istringstream words(line);
    std::string key;
    int bankId = -1;
    if (words >> key && key == "bank" && words >> bankId && parsed.count(bankId))
      line = bankLine(bankId, out.m_banks[bankId]);
    else if (key == "name")
      line += "\n# banks shifted from this calibration (bank_shifts_mm): " + shifts;
    text << line << "\n";
  }
  out.m_text = text.str();
  return out;
}
