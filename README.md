## Synopsis
```
prtlens [OPTION] [ARGUMENT] ... [OPTION] [ARGUMENT]

example:
./prtlens -l 3 -theta 0 -m "2 eV" -e 100 -s 1 -z 300

```
## Options
```

-o    output file name
      focalplane.root (default)

-g    geometry configuration
                1    tank with air (default)
                2    tank with oil (default for -l 12)

-z   z position of the photodetection plane [mm]
                200 (default)

-beamx    x shift for the laser beam position [mm]
                0 (default)

-beamy    y shift for the laser beam position [mm]
                0 (default)

-s    Gaussian smearing of the laser beam (sigma) [mm]
                1 (default)

-d    Divergence of the laser beam [rad]
                0 (default)
		
-l    focusing system
                0    no lens
                1    2-layer spherical lens
                2    2-layer cylindrical lens
                3    3-layer spherical lens (default)
                4    1-layer spherical lens (with air-gap)
                5    test lens
                6    3-layer cylindrical lens
                9    2-layer sperical achromat lens
                10   ideal lens (thickness = 0, ideal focusing)
                12   3-layer sapphire lens, external physical achromat, camera

-theta    polar angle between particle beam and bar radiator [deg]
                0 (default)

-phi  azimuth angle between particle beam and bar radiator [deg]
                0 (default)

-e    number of simulated photons
                1 (default)

-m    particle momentum [GeV/c]
                "2 eV" (default)

-seed    seed number for the random generator 

-b    batch mode
               1    run silent (without GUI)

tank dimensions etc. can be configured in src/PrtDetectorConstruction.cxx

```

## Installation
```
Geant4 and root should be installed and initialized.

git clone https://github.com/rdom/prttools
git clone https://github.com/rdom/prtlens

cd prtlens
mkdir build
cd build
cmake ..
make -j4

```

## Example of event display
```
./prtlens -g 1 -l 3 -theta 10 -m "3 eV" -e 100 -s 1 -z 300 -b 0
```
![alt text](https://github.com/rdom/prtlens/raw/master/pics/example_1.png)
![alt text](https://github.com/rdom/prtlens/raw/master/pics/example_2.png)

## Example of script usage from macro folder
```
root loadlib.C drawHP.C


seq 200 5 400 | xargs -n1 -P4 -I{} ../build/prtlens -l 1 -theta 10 -m "2 eV" -e 10000 -s 2 -z {} -b 1 -o hits_{}.root

seq 200 5 400 | xargs -n1 -P4 -I{} root -b -q loadlib.C fit_sim.C"(\"hits_{}.root\")"

hdd out.root hits*out.root

```

## Physical relay bench (`-l 12`)

Implementation and documentation: **Imran Hossain**. Adapted from `prtlens_imran`;
existing lens modes retain this project's original materials and transport.

This mode follows the supplied bench diagram: beam → movable three-layer lens
inside oil → virtual internal observation plane → physical achromat in air →
beam profiler/camera. The upstream laser, mirrors, polarizers and fiber are
represented by the existing Gaussian optical-photon source, as in the reference.
The simulation uses increasing laboratory z along the beam, independent of the
left/right orientation of the drawing.

From the build directory:

```bash
./prtlens -l 12 -b 1 -e 1000 -seed 345354 -z 200 -o lens12.root
./prtlens -g 2 -l 12 -theta 10 -m "3 eV" -e 100 -s 1 -z 300 -b 0
```

The default lens-12 visualization uses lens-3 colors, axes and step markers,
with a wider, slightly oblique view centered between source and camera so the
whole bench and red detector face are visible. Rich trajectories are filtered by the final destination
volume (`FNVPath`) to show photons stopped on entry to the camera. Reflected
photons that escape remain simulated but are hidden from this view.
The red camera marker is 200 x 200 x 2 mm like the lens-3 detector (or larger
if the configured aperture requires it), with its front face at `-camera-z`.
It contains the same air as its surroundings; the active detection area remains
set by `-camera-halfx` and `-camera-halfy`.

The default source energy remains 2 eV. For the reference's nominal 535 nm
configuration, run from the repository root:

```bash
python3 macro/run_relay.py --output build/lens12_535nm.root
python3 macro/run_relay.py --output build/lens12_shift.root -- -lens-z -100
```

The JSON runner saves the command and resolved options beside
the ROOT output. Its explicit positions stay fixed when overriding `-lens-z` or
`-z`; edit/override those positions when a different apparatus is intended.

| Option | Meaning and default (mm unless stated) |
| --- | --- |
| `-g` | 2: oil by default for lens 12; explicit 1 selects air |
| `-z` | Internal observation plane, 200 |
| `-lens-z` | Main-lens rotation pivot, 0; moves only the main lens |
| `-source-z` | Source position, -290 |
| `-tank-entry` | Tank entrance, -300 |
| `-tank-exit` | Tank exit, derived as internal z + 80 |
| `-window-thickness` | Exit-window thickness, 0 (omitted) |
| `-window-material` | `quartz` or `air`, default `quartz` |
| `-relay-x`, `-relay-y` | Achromat midpoint offsets, both 0 |
| `-relay-z` | Achromat axial midpoint, derived as (internal z + camera z)/2 |
| `-relay-theta`, `-relay-phi` | Active `Rz(phi)*Ry(theta)` about the midpoint, degrees; both 0 |
| `-camera-z` | Camera plane, derived as tank exit + 254 |
| `-camera-halfx`, `-camera-halfy` | Active camera half-widths, 4.2228 and 3.5328 |
| `-relay-model` | Only `lens9` is valid for lens 12 |
| `-relay` | Optional 1; 0 conflicts with lens 12 |
| `-macro` | Additional Geant4 macro before the automatic run |
| `-postmacro` | Additional Geant4 macro after the automatic run |
| `-vis` | Override the default `relay_vis.mac` interactive view |

At `-z 200`, the tank exit, relay midpoint and camera are 280, 367 and 534 mm.
At `-z 300`, they are 380, 467 and 634 mm. Explicit positions override derived
values. The internal-plane-to-relay and relay-to-camera nominal distances are
both 167 mm. As requested, these match the reference prescription and distances;
they do **not** establish exact 2f–2f conjugacy across the oil–air interface.

The main lens uses quartz/sapphire/quartz with the reference scalar ordinary-ray
sapphire dispersion; crystal birefringence and sapphire bulk absorption are not
modeled. Existing `-t1`, `-t2` radius controls and the `-t3 > 1` PbF2 middle-layer
override also apply. Lens 3 keeps its original N-LAK33A middle layer.
The relay retains lens 9's 50.8 mm aperture, radii 50.08/41.7/247.7 mm,
23 mm axial thickness, and N-LAK33A/quartz materials. It uses physical Geant4
refraction, without an ideal-lens momentum correction or artificial image blur.

ROOT output includes `beam_profiles` (plane 0: internal; plane 1: camera),
`relay_config` JSON and `command_line`. Each photon contributes its first forward
crossing per plane/event. Profile columns are run/event/track/parent IDs, plane,
x/y/z in mm, dx/dy/dz, time_ns and wavelength_nm. The internal plane adds no
material. Camera hits alone populate the existing `data`/`PrtEvent` tree; events
retain lens ID 12. Invalid layouts and incompatible relay options fail before
creating an output file.

Build with `cmake -S . -B build && cmake --build build -j4`. Initialize your local
Geant4 and ROOT/PyROOT environments before simulation and validation. Run from
the build directory so the executable finds CMake's copied macros.

```bash
python3 tests/check_lens12.py --build-dir build --output-dir build/lens12_checks
```

Use a fresh test output directory. Optional `--reference-executable` and
`--baseline-executable` arguments enable exact comparisons with a separately
built `prtlens_imran` snapshot and a saved pre-change target executable.
Plot the two transported profiles with
`python3 macro/plot_relay_profiles.py build/lens12_535nm.root`. This writes PNG/PDF
plots and a JSON summary of all-hit RMS widths; it adds no fits or smearing.

See [the implementation and validation report](docs/LENS12_IMPLEMENTATION.md)
for the file inventory, attribution locations, results and remaining differences.
