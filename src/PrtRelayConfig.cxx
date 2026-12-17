// Imran Hossain: physical relay options, layout validation and reproducible metadata.
#include "PrtRelayConfig.h"
#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>

bool PrtRelayConfig::SetOption(const std::string& option, const std::string& value) {
  if (option == "-relay-model") {
    model = value;
    return true;
  }
  if (option == "-window-material") {
    windowMaterial = value;
    return true;
  }
  double* target = nullptr;
  if (option == "-lens-z") target = &mainZ;
  else if (option == "-source-z") target = &sourceZ;
  else if (option == "-relay-x") target = &x;
  else if (option == "-relay-y") target = &y;
  else if (option == "-relay-z") target = &z;
  else if (option == "-relay-theta") target = &theta;
  else if (option == "-relay-phi") target = &phi;
  else if (option == "-tank-entry") target = &tankEntry;
  else if (option == "-tank-exit") target = &tankExit;
  else if (option == "-window-thickness") target = &windowThickness;
  else if (option == "-camera-z") target = &cameraZ;
  else if (option == "-camera-halfx") target = &cameraHalfX;
  else if (option == "-camera-halfy") target = &cameraHalfY;
  else if (option != "-relay") return false;
  size_t used = 0;
  const double number = std::stod(value, &used);
  if (used != value.size() || !std::isfinite(number))
    throw std::invalid_argument("Invalid finite number for " + option);
  if (option == "-relay") {
    if (number != 0 && number != 1) throw std::invalid_argument("-relay must be 0 or 1");
    enabled = number == 1;
  } else *target = number;
  return true;
}

void PrtRelayConfig::Validate(double internalZ, int lens, int geometry, int runType) const {
  if (!enabled) return;
  if (model != "lens9")
    throw std::invalid_argument("-l 12 requires -relay-model lens9 (physical achromat)");
  if (lens != 12 || (geometry != 1 && geometry != 2) || (runType != 0 && runType != 6))
    throw std::invalid_argument("Relay mode requires -l 12, -g 1 or 2, and -r 0 or 6");
  // Conservative bounding sphere for the rotated 50.8 mm diameter, 23 mm thick relay.
  const double relayBound = std::hypot(25.4, 11.5);
  if (!std::isfinite(internalZ) || !(tankEntry < sourceZ && sourceZ < internalZ &&
        internalZ < tankExit && windowThickness >= 0 &&
        tankExit + windowThickness < z - relayBound &&
        cameraZ > z + relayBound && cameraHalfX > 0 && cameraHalfY > 0))
    throw std::invalid_argument("Invalid relay layout: require tank-entry < source-z < internal z < tank-exit, "
      "nonnegative window thickness, relay fully outside "
      "the tank/window, camera beyond relay, and positive camera half-widths (mm)");
  // Conservative 34 mm radius encloses the main lens about its rotation pivot at any angle.
  // Keep the virtual observation plane in oil, rather than inside a moving glass volume.
  if (!(mainZ - 34 > sourceZ && mainZ + 34 < tankExit &&
                     std::abs(internalZ - mainZ) > 34))
    throw std::invalid_argument("Main lens must fit downstream of source and inside tank; "
      "the internal plane must remain outside its conservative 34 mm bounding radius");
  if (windowMaterial != "quartz" && windowMaterial != "air")
    throw std::invalid_argument("-window-material must be quartz or air");
}

std::string PrtRelayConfig::Json(double internalZ) const {
  std::ostringstream s;
  s << std::setprecision(17) << "{\"schema\":1,\"enabled\":" << (enabled ? "true" : "false")
    << ",\"length_unit\":\"mm\",\"angle_unit\":\"deg\",\"internal_z\":" << internalZ
    << ",\"main_lens_z\":" << mainZ << ",\"source_z\":" << sourceZ
    << ",\"main_lens_to_ip\":" << internalZ-mainZ
    << ",\"main_lens_to_camera\":" << cameraZ-mainZ
    << ",\"relay_x\":" << x << ",\"relay_y\":" << y << ",\"relay_z\":" << z
    << ",\"relay_theta\":" << theta << ",\"relay_phi\":" << phi
    << ",\"tank_entry\":" << tankEntry << ",\"tank_exit\":" << tankExit
    << ",\"window_thickness\":" << windowThickness
    << ",\"window_material\":\"" << windowMaterial << "\",\"camera_z\":" << cameraZ
    << ",\"camera_halfx\":" << cameraHalfX << ",\"camera_halfy\":" << cameraHalfY
    << ",\"ip_to_tank_exit_mm\":" << tankExit-internalZ
    << ",\"tank_exit_to_ccd_mm\":" << cameraZ-tankExit
    << ",\"tank_exit_to_relay_mm\":" << z-tankExit
    << ",\"ip_to_relay_mm\":" << z-internalZ
    << ",\"relay_to_ccd_mm\":" << cameraZ-z
    << ",\"relay_model\":\"" << "existing_lens9_Nlak33a_quartz" << "\","
    << "\"relay_diameter_mm\":50.8,";
  s << "\"relay_radii_mm\":[50.08,41.7,247.7],"
    << "\"relay_axial_thickness_mm\":23,\"placement_convention\":\"active_Rz(phi)*Ry(theta); axial_midpoint\","
    << "\"calibration_status\":\"physical_lens9_prescription_unverified\",";
  s << "\"scoring\":\"first_forward_crossing_per_plane_per_track; no_material_at_internal_plane\"}";
  return s.str();
}
