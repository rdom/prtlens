#ifndef PrtRelayConfig_h
#define PrtRelayConfig_h 1

#include <string>

// Imran Hossain: physical lens-12 bench configuration adapted from prtlens_imran.
// Lengths in mm, angles in degrees. Fixed laboratory origin: nominal main-lens pivot.
// Moving mainZ never shifts the IP, tank, relay, camera, or source.
struct PrtRelayConfig {
  bool enabled = false;
  std::string model = "lens9";
  double mainZ = 0, sourceZ = -290;
  double x = 0, y = 0, z = 367;
  double theta = 0, phi = 0;
  double tankEntry = -300, tankExit = 280;
  double windowThickness = 0;
  std::string windowMaterial = "quartz";
  double cameraZ = 534, cameraHalfX = 4.2228, cameraHalfY = 3.5328;
  bool SetOption(const std::string& option, const std::string& value);
  void Validate(double internalZ, int lens, int geometry, int runType) const;
  std::string Json(double internalZ) const;
};
#endif
