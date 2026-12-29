# Speed quadcopter, 700 km/h target

Outer shape, CAD model and drag simulations for a record-class quadcopter.
Status: concept. Not built, not flown. Current shape: revision 20 (2026-12-28).

![General arrangement drawing](../img/speed-drawing.png)

| Item | Value |
|---|---|
| Body | teardrop, 98 mm diameter x 490 mm, widest 140 mm from the nose |
| Arms | 4, swept 15° forward, 60 mm chord, 9.15 mm thick, NACA 64A-series section |
| Motor pods | 44 mm diameter x 155 mm, pusher props |
| Motor axes | 249.4 mm across the diagonal |
| Arm root fillet | 2 mm radius, all round |
| Drag area at 700 km/h | 10.4 cm² (airframe only: no props, cooling air or roughness) |

![Surface pressure coefficient](../img/speed-cp.png)

## Folders

| Folder | Contents |
|---|---|
| `model/` | STEP model of the outer surface, and a reduced STL that GitHub can show in 3D |
| `drawing/` | Dimensioned drawing, PDF |
| `simulation/whole_drone/` | Scripts and results for the complete drone, including the small-step shape study and the no-fin stability check |
| `simulation/openfoam_case/` | OpenFOAM settings for the compressible run |
| `simulation/arm_fillet/` | Arm root fillet radius study |
| `simulation/arm_airfoil/` | Arm section comparison in XFOIL |
| `simulation/body_shapes/` | Body and pod shapes in SU2, with results for every case |

See [simulation/README.md](simulation/README.md) for setup, checks and limits.
