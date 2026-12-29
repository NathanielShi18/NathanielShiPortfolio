# Folding-wing VTOL drone, 6S version

A 1.0 m, fully 3D printed drone that hovers as a quadcopter and unfolds its wings 120 degrees to cruise as a plane. Work in progress.

![General arrangement](drawings/VTL-6S-001-general-arrangement.jpg)

**Status:** not built or flown yet. Joint test prints are under way. All flight and strength numbers are estimates from computer models. The CAD and simulations were made with AI tools (Claude) from my requirements, design decisions and print tests.

| | Slider crank | Direct crank |
|---|---|---|
| Take-off mass, 6S 2800 mAh | 1.91 kg | 1.86 kg |
| Flight time (1.5 min hover, rest cruise, 80 % used) | 22 min | 24 min |
| Holds the wings folded with power off | yes | no |
| Drive limit, landing on one rear tip | about 5 g | about 3.5 g |

## Drawings and analysis sheets

[Full set as PDF](drawings/drawing-set.pdf)

| Sheet | Content |
|---|---|
| [VTL-6S-001](drawings/VTL-6S-001-general-arrangement.jpg) | General arrangement |
| [VTL-6S-002](drawings/VTL-6S-002-fold-drive-comparison.jpg) | Slider crank against direct crank |
| [VTL-6S-003](drawings/VTL-6S-003-mass-properties.jpg) | Mass properties, both versions |
| [VTL-6S-101](drawings/VTL-6S-101-fea-wing-fold-joint.jpg) | FEA, wing fold joint |
| [VTL-6S-102](drawings/VTL-6S-102-fea-lower-frame.jpg) | FEA, lower frame |
| [VTL-6S-201](drawings/VTL-6S-201-aerodynamics.jpg) | Vortex lattice aerodynamics in cruise |
| [VTL-6S-301](drawings/VTL-6S-301-flight-simulation.jpg) | Transition, control in wind, battery study |
| [BENCH-001](drawings/BENCH-001-torsion-rig.jpg) | Torsion test rig |
| [BENCH-002](drawings/BENCH-002-thrust-stand.jpg) | Motor thrust stand |

[Interactive mass properties viewer](https://nathanielshi18.github.io/NathanielShiPortfolio/vtol/mass-properties/): click any part to see its mass, center of gravity and inertia.

## Simulation

| File | What it is |
|---|---|
| `simulation/propeller_model.py` | Blade element model that compares 5 inch props in hover and cruise |
| `simulation/propeller_comparison.csv` | Its results |
| `simulation/battery_tradeoff.csv` | Flight time and range for 14 battery packs on both versions |
| `simulation/motor_mixer_table.csv` | Motor mixing against wing angle, from the control simulation |

## Joint tests

Printed in place in PA6-CF and PETG-CF, which do not bond to each other.

| File | Result so far |
|---|---|
| `joint-tests/ball-joint-20mm.3mf` | Printed: moves freely at 0.15 and 0.20 mm gap, with slightly more play at 0.20 |
| `joint-tests/ball-joint-18mm.3mf` | Not tested yet |
| `joint-tests/wing-joint-flat.3mf`, `wing-joint-45deg.3mf` | Compares two print directions, not tested yet |

## Test benches

Designs only, not built or load tested yet.

- `test-benches/torsion-rig-parts.3mf` and `torsion-test-joints.3mf`: twists fold joints until they break, up to about 20 N·m. Wear eye protection and keep the clear shields on.
- `test-benches/thrust-stand-parts.3mf` and `thrust_stand/`: motor thrust up to about 3 kg, load cell and Arduino. Use the prop guard and clear sheet, stand behind it, and plug the battery in last. Measure the hole spacing of your load cell before printing the pylon and head.

The 3MF files hold geometry only, no print settings.
