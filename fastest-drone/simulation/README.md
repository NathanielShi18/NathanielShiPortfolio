# Simulations

All cases: 700 km/h (194.4 m/s, Mach 0.571), sea level, 15 °C.
Drag area = drag force / dynamic pressure, in cm². Dynamic pressure is 23.2 kPa, so 10 cm² is about 23 N.

## Whole drone (`whole_drone/`, `openfoam_case/`)
OpenFOAM 1912, rhoSimpleFoam, k-omega SST, wall functions, quarter model with two symmetry planes, about 440 000 cells, 600 iterations.

    apt-get install openfoam ; pip install numpy scipy
    cd whole_drone
    python3 param.py p0          # parametric baseline; other case names are in CASES in param.py
    LEV=1 python3 param.py p0    # finer mesh, about 1.1 million cells

To run a CAD model instead, export it as a binary STL in mm, then:

    RPOD=124.7 python3 onesolid.py model.stl quarter.stl
    STL=quarter.stl python3 rho.py my_case

Results are JSON files in `results/`. `rho_v20_baseline.json` is the CAD model of revision 20 (10.43 cm²).
The parametric copy has no fillet and reads 10.76, so compare shape steps only with `rho_par_p0.json`.

| Case | Change | Drag area, cm² |
|---|---|---|
| p0 | baseline, 98 x 490 mm | 10.76 |
| w92 / w89 | body 92 / 89 mm wide (batteries do not fit) | 10.37 / 10.18 |
| w89f | 89 mm wide with a straight middle so the batteries fit | 10.79 |
| xw110 / xw180 | widest point 110 / 180 mm from the nose | 10.74 / 10.87 |
| sw5 / sw25 | arms 5° / 25° forward | 10.69 / 10.70 |
| az-20 | arms 20 mm further back | 10.77 |
| c72 | arm chord 72 mm | 10.66 |
| pt12 | pod tail 20% longer | 10.65 |

`stab.py` tilts the airflow by +2° and -2° to find the center of pressure. Baseline: 25 mm behind the estimated center of gravity.

## Arm root fillet (`arm_fillet/`)
Incompressible, finer mesh at the joint. Constant radius 0.5 / 1 / 2 / 3 / 4 / 7 mm gives 9.91 / 9.91 / 9.92 / 9.94 / 9.95 / 10.02 cm².
A fillet growing from 3 to 8 mm with a 32 mm tail gives 10.11.

## Arm section (`arm_airfoil/`)
XFOIL comparison of six section families, thickness held at 8 mm. `naca64a014_arm.dat` is the section used.

## Bodies and pods (`body_shapes/`)
SU2 8.4.0, compressible RANS, SST. Axisymmetric cases in `results/axisymmetric.csv`, 3D cases in `results/results3d.csv` and `results/teardrops_all.csv`.

## Checks
- SUBOFF bare hull against tow-tank data: SU2 setup 3% low, OpenFOAM whole-drone recipe (incompressible) 1.2% low.
- Wall forces against a momentum balance around the domain: within 0.03% on an earlier shape.

## Limits
- Differences under 5% between whole-drone cases are treated as ties, because each shape gets its own mesh.
- Drag totals from different studies used different meshes and solvers and are not comparable with each other.
- No spinning props, cooling air, surface roughness or panel gaps. Flow is treated as fully turbulent.
