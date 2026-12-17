# Lens 12 implementation and validation

Author: **Imran Hossain**. Date: 2026-12-15.

Target: `/w/eic-scshelf2104/users/ihossain/prtlens`.
Read-only reference: `/w/eic-scshelf2104/users/ihossain/prtlens_imran`.

## Reference behavior and diagram correspondence

`PrtDirc.cxx` interprets `-l 12` as a three-layer main lens followed by the physical
lens-9 achromat relay. It enables the relay, defaults the tank to oil unless `-g`
is explicit, rejects `-relay 0` and an ideal-model override, resolves dependent
positions, and validates the apparatus before creating the output file.
`PrtRelayConfig::{SetOption,Validate,Json}` implement the controls and metadata.

`PrtDetectorConstruction` maps the construction ID to 3, while the manager and
saved events retain ID 12. The main lens uses the lens-3 solids and
quartz/sapphire/quartz materials. Its ordinary-ray scalar sapphire table samples
1–6 eV in 0.01 eV steps using the reference dispersion coefficients. Existing
radius controls and the `-t3 > 1` PbF2 override remain available.

`MakeAchromat` builds the external relay with the reference lens-9 prescription:
radii 50.08, 41.7 and 247.7 mm, diameter 50.8 mm, axial thickness 23 mm,
N-LAK33A/quartz layers. The local axial range is -8.5 to 14.5 mm, so placement
subtracts 3 mm before applying active `Rz(phi)*Ry(theta)` about the requested
midpoint. Tank and optional exit window precede the relay; the camera is in air.
Geant4 handles physical refraction and interfaces; no ideal thin-lens kick is
used for lens 12.

| Laboratory coordinate | Default at `-z 200` | Default at `-z 300` |
| --- | ---: | ---: |
| Tank entrance | -300 mm | -300 mm |
| Source | -290 mm | -290 mm |
| Main-lens pivot | 0 mm | 0 mm |
| Internal observation plane | 200 mm | 300 mm |
| Tank exit | 280 mm | 380 mm |
| Relay midpoint | 367 mm | 467 mm |
| Camera plane | 534 mm | 634 mm |

The user confirmed that the reference prescription and distances should be
retained. This represents the supplied diagram's downstream optical path:
source → movable main lens in oil → internal image plane → relay in air → profiler.
`-lens-z` moves only the main lens, with source and downstream apparatus fixed.
The upstream mirror/fiber/polarizer assembly is represented by the reference's
Gaussian photon source; it is not modeled as separate optical components. There
is no independent profiler translation stage in the reference or this port.

The nominal internal-plane-to-relay and relay-to-camera distances are both
167 mm; tank-exit-to-camera is 254 mm. These are physical distances, not a
validation of exact 2f–2f conjugacy through oil and air. No focal-length tuning
or extra imaging assumption has been introduced.

`PrtPrimaryGeneratorAction` uses the configured source z. `PrtSteppingAction`
interpolates first forward crossings at the virtual internal plane and camera.
The internal plane introduces no material. The thin camera marker uses the same
air as its surroundings. `PrtManager::RecordBeamCrossing` deduplicates crossings
per run/event/track/plane, writes the reference `beam_profiles` schema, and adds
camera hits to `PrtEvent`. `PrtEventAction` fills events once because relay mode
has no PixelSD. `relay_config` and `command_line` preserve reproducibility.

Reference files inspected included the above source/header files, its build and
visualization configuration, `config/relay_achromat.json`, `macro/run_relay.py`,
`macro/plot_relay_profiles.py`, `tests/check_lens11.py`, `tests/check_relay.py`,
and the README. Unrelated reference changes were excluded after comparison.

## Changed files and attribution locations

Every changed or added source/support file identifies **Imran Hossain**. Related
changes share one explanatory attribution where that avoids repetitive comments.
Line numbers below refer to the completed implementation.

| File | Change | Attribution lines |
| --- | --- | --- |
| `PrtDirc.cxx` | Safe paired-option parsing, physical relay defaults/validation, metadata initialization, macro controls and relay visualization; legacy default macro paths retained | 40, 71, 204, 217, 249 |
| `src/PrtDetectorConstruction.cxx` | Lens-12 mapping, finite oil tank, movable sapphire main lens, physical relay, optional window, camera, sapphire table and virtual-scoring integration | 43, 73, 187, 403, 414, 459, 678, 780 |
| `src/PrtDetectorConstruction.h` | Declare physical relay builder and sapphire material | 36 |
| `src/PrtRelayConfig.h` (new) | Physical-bench configuration and defaults | 6 |
| `src/PrtRelayConfig.cxx` (new) | Numeric option parsing, layout validation and reference-compatible JSON | 1 |
| `src/PrtManager.h` | Relay state, crossing API and profile buffers/deduplication | 44 |
| `src/PrtManager.cxx` | Reset crossing state, write profiles/configuration/command, preserve camera-only event output | 87, 152 |
| `src/PrtPrimaryGeneratorAction.cxx` | Configurable source z for lens 12; legacy -200 mm retained | 45 |
| `src/PrtSteppingAction.cxx` | Unsmeared first-forward-crossing scoring and camera termination | 36 |
| `src/PrtEventAction.cxx` | Fill relay events exactly once without PixelSD | 11 |
| `CMakeLists.txt` | Copy relay visualization macro into build directory; existing source glob includes new configuration source | 59 |
| `relay_vis.mac` (new) | Side-view controls, tank visibility request and 24-segment Boolean-surface rendering | 1 |
| `config/relay_achromat.json` (new) | Reference 535 nm prescription and distances, with explicit assumptions; unrelated `-ps` option omitted | 44 |
| `macro/run_relay.py` (new) | JSON runner with override support and saved command/configuration | 2 |
| `macro/plot_relay_profiles.py` (new) | Internal/camera PNG/PDF plots and all-hit RMS summary, without fitting or smearing | 2; output summary also records author |
| `tests/check_lens12.py` (new) | Reference/legacy comparisons, scoring invariants, motion, overlaps, event persistence and invalid-input checks | 2 |
| `README.md` | Usage, complete option table, diagram interpretation, reference limitations and testing instructions | 104 |
| `docs/LENS12_IMPLEMENTATION.md` (new) | This implementation, attribution and reproducibility report | 3 |

## Build and reproducibility

The initial target had a clean Git working tree. Its original executable and
ROOT library/dictionaries were preserved in `build/lens12_validation/baseline/`
before editing. The current reference had local changes; its actual working-tree
source, including those changes, was used as the reference, rather than Git HEAD.
A source snapshot was built entirely under the target's
`build/lens12_validation/reference_source/` and `reference_build/`. A read-only
symlink to the existing sibling `prttools` supplies its relative include layout.
Nothing was built or written inside `prtlens_imran`.

Environment used: Geant4 11.1.2, ROOT/PyROOT 6.32.08, system C++ compiler and
Python 3.9.25. Local environment initialization used for the checks:

```bash
cd /w/eic-scshelf2104/users/ihossain/prtlens
export PATH=/u/group/halla/apps/ROOT/6.32-08/el9/RelWithDebInfo/bin:$PATH
export PYTHONPATH=/u/group/halla/apps/ROOT/6.32-08/el9/RelWithDebInfo/lib:${PYTHONPATH:-}
export LD_LIBRARY_PATH=/u/group/halla/apps/ROOT/6.32-08/el9/RelWithDebInfo/lib:${LD_LIBRARY_PATH:-}
export PYTHONDONTWRITEBYTECODE=1
source /u/group/halla/apps/Geant4/11.1.2/el9/bin/geant4.sh
cmake -S . -B build
cmake --build build -j4
```

The existing CMake cache supplies the Geant4 and ROOT package locations. These
site-specific paths are documented here only; they were not added to source code.
The site's `thisroot.sh` did not initialize this noninteractive shell correctly,
so the explicit paths above were used for PyROOT. No dependencies were installed.

Exact final integration command:

```bash
python3 tests/check_lens12.py \
  --build-dir build \
  --output-dir build/lens12_validation/final_checks \
  --reference-executable build/lens12_validation/reference_build/prtlens \
  --baseline-executable build/lens12_validation/baseline/prtlens
```

Use a **new output directory** when rerunning. Every subprocess command and log
is saved beside its ROOT output. Generated ROOT files, binaries and images remain
under ignored `build/` and are not source changes.

## Validation results

- Target and isolated reference snapshot compiled successfully. The one-photon
  `./prtlens -l 12 -b 1 -e 1` smoke run succeeded.
- **12 reference comparisons passed exactly** for every profile field,
  configuration JSON value, selected event metadata, and camera hit position,
  time and wavelength: nominal, air/oil at theta 10 degrees and z 300, relay
  shift/tilt, main-lens z -100/+100, tank-exit override, explicit relay/camera
  positions, quartz/air windows, PbF2 override and run type 0.
- Nominal **1,000 photons at 535 nm**, source sigma 0.2639842649508788 mm,
  seed 345354: **979 internal crossings and 837 camera hits**, matching reference.
- **18 legacy comparisons passed exactly**: lens IDs 1–9 in both air and oil,
  100 photons each, comparing selected event metadata and all recorded hit
  positions/times/wavelengths against the pre-change executable.
- Moving the virtual plane from 200 to 180 mm with the apparatus fixed preserved
  camera records exactly. Main-lens motion kept all other positions fixed and
  changed the camera profile. Relay shift/tilt also changed the camera profile.
- Three event entries across two runs were saved correctly, with unique crossing
  keys. Camera hit counts matched camera profile counts.
- Geometry overlap checks at 10,000 surface samples passed for the nominal bench
  and a translated/tilted relay with a 3 mm quartz exit window.
- **16 invalid configurations were rejected** before ROOT output creation.
- JSON runner and profile plotting succeeded. Nominal all-hit 4-sigma widths:
  internal x/y **0.462890/0.477016 mm**, camera x/y **0.333599/0.378867 mm**.
  These are population RMS widths, not Gaussian-fit diameters.
- The physical geometry and photon trajectories were rendered using Geant4's
  OGLSX driver under Xvfb and exported as PDF. The final 24-segment display
  tessellation avoids the Boolean-polyhedron fallback seen at 48 segments;
  this changes visualization only, not Geant4 tracking solids.
- SHA-256 checks confirmed **95 reference source/support files unchanged**.
  `git diff --check` passed.

Representative artifacts relative to the target:

- `build/lens12_validation/final_checks/validation.json`
- `build/lens12_validation/final_checks/nominal.root`
- `build/lens12_validation/target_build.log`
- `build/lens12_validation/reference_build.log`
- `build/lens12_validation/reference_integrity.json`
- `build/lens12_validation/runner.root`
- `build/lens12_validation/runner.profiles.png` and `.pdf`
- `build/lens12_validation/runner.profiles.json`
- `build/lens12_validation/lens12_geometry_0000.pdf`
- `build/lens12_validation/lens12_geometry_preview.png`
- `build/lens12_validation/visualization.json`

## Deliberate differences and remaining limitations

1. Only the physical lens-12 functionality is ported. The reference's ideal lens
   11, `-l 3 -relay 1`/lens-0 relay aliases, `-rotz`, and pixel-smearing feature are
   not imported. Relay options require lens 12. The target's older lens modes
   retain their original materials, geometry and transport, including lens 3's
   N-LAK33A rather than the reference's globally substituted sapphire.
2. The original target's 500 mm world half-length and 2000 mm tank are retained
   for legacy modes. The reference enlarges their world as an unrelated fix;
   lens 12 uses its own valid finite tank and adequately sized world. Existing
   lens 0/10 behavior was not modified or included in legacy regression coverage.
3. The physical achromat's experimental prescription and true 2f–2f imaging
   remain unverified, exactly as indicated by the reference metadata. With
   theta 10 degrees, z 300, 3 eV and 1 mm source sigma, only 2/1000 photons hit
   the oil-mode camera and 0/1000 in air; both match the reference exactly.
   The nominal centered camera is not automatically realigned or refocused.
4. Sapphire birefringence/bulk absorption, upstream fiber/polarizer optics,
   diffraction and camera response are not modeled. The reference and target
   issue `ZeroPolarization` warnings and assign random initial photon
   polarization. No polarization behavior was changed to force agreement with
   a bench polarizer absent from the reference model.
5. Existing CMake compatibility warnings, ROOT's compiler-library version
   warning, and Geant4's `/prt` UI-directory warning remain. The headless PDF
   exporter grew its OpenGL feedback buffer and completed successfully. No
   overlap, navigation or fatal transport errors occurred in the lens-12 checks.
6. Visualization was tested with headless OGLSX export; an interactive desktop
   Qt session was not manually exercised. The PDF preview shows the lenses and
   photon trajectories, but its tank wireframe is not visible despite explicitly
   enabling it. This is a display limitation: the tank volume passed overlap
   checks and its transport matches the reference. ROOT file bytes are not compared
   because file timestamps and saved command paths differ; physics records and
   the layout JSON are compared exactly.
