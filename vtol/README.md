# Folding-wing VTOL drone, 6S version

A 1.0 m, fully 3D printed drone that hovers as a quadcopter and unfolds its wings 120 degrees to cruise as a plane. Work in progress.

![Cruise and hover](../img/v3-cruise-hover.jpg)

**Status:** not built or flown yet. Joint test prints are under way. All flight and strength numbers are estimates from computer models. The CAD and simulations were made with AI tools (Claude) from my requirements, design decisions and print tests.

| | Slider crank | Direct crank |
|---|---|---|
| Take-off mass, 6S 2800 mAh | 1.93 kg | 1.88 kg |
| Flight time (1.5 min hover, rest cruise, 80 % used) | 22 min | 24 min |
| Holds the wings folded with power off | yes | no |

![Both fold drives](figures/slider-vs-direct.jpg)

## Simulation

| File | What it is |
|---|---|
| `simulation/propeller_model.py` | Blade element model that compares 5 inch props in hover and cruise |
| `simulation/propeller_comparison.csv` | Its results |
| `simulation/battery_tradeoff.csv` | Flight time and range for 14 battery packs on both versions |
| `simulation/motor_mixer_table.csv` | Motor mixing against wing angle, from the control simulation |
| `figures/` | Control authority, transition, stall and stress plots |

Figures named `early-version` are from an earlier, lighter 0.9 m shape.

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
