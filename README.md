# Reachability and Capability Analysis for Contactless Forearm Ultrasound

Simulation code for the seminar paper *Reachability and Capability Analysis for Robotic Manipulation*
(Medical Robotics, University of Lübeck). It analyses which probe poses around a water tank
(contactless forearm ultrasound) a **KUKA LBR iiwa 7 R800** (7 DoF) and a **UR5** (6 DoF) can reach,
using inverse kinematics with joint limits and collision checks, and computes capability maps
(reachability index *R_i*) for both arms.

## Contents

```
scenes/    scene_iiwa.ttt, scene_ur5.ttt      CoppeliaSim 4.1 scenes (robot, tables, water tank, probe)
tools/     iiwa.lua                           reachability + capability analysis, run in CoppeliaSim
           ur5_scan_capability.lua            UR5 scan planner and capability run (writes capability_ur5.csv)
           ur5_capability.lua                 the iiwa.lua method applied to the UR5 (writes reachability_ur5.csv)
           make_figures.py                    reachability and capability map figures + table rows from the CSVs
           workspace_capability_map.py        cross-section capability maps of the whole workspace
results/   reachability_iiwa.csv, capability_ur5.csv, console output of the iiwa run
figures/   output folder of the Python scripts
requirements.txt                              Python packages for the two Python scripts
```

## Requirements

- **CoppeliaSim 4.1** (the scenes and Lua scripts were written for this version; other versions may not work).
- **Python 3.8+** with the packages in `requirements.txt` (`pip install -r requirements.txt`).
  The Lua scripts need no extra packages.

## Setup in the scene

Each scene contains the robot, a robot table (`UR5_Table`), a second table (`Tank_Table`, 99 x 60 cm),
the water tank (`Water_Tank`, 200 mm diameter, 400 mm length) and the probe (`Tool`, a 100 mm cuboid on
the flange; the TCP is the centre of its far face). The scripts look these objects up by name, so keep
the names. The robot-specific prerequisites (dynamics off, the robot's own child script disabled,
`UR5_Tip` dummy for the scan planner) are described in the comment at the top of each script.

## Running the analysis

1. Open the scene in CoppeliaSim.
2. Put the script into a **non-threaded child script** of a dummy called `Controller`
   (replace its content), as described in the script header.
3. Save the scene once (the CSV is written next to the scene file) and press Play.

| Script | Scene | What it does | Output |
|---|---|---|---|
| `iiwa.lua` | iiwa | 144 surface-normal poses (24 angles x 6 heights), IK with joint limits and collision check, classification (reachable / collision / joint limits / unreachable), manipulability, smallest singular value, joint-limit margin, capability map over 5 approach directions x 12 rolls per position | `reachability_iiwa.csv` |
| `ur5_scan_capability.lua` | UR5 | collision-aware scan planner (9 angles x 4 heights on a 120 degree arc, free roll) and the capability run on the same 144-position grid | `capability_ur5.csv` |
| `ur5_capability.lua` | UR5 | the `iiwa.lua` method applied to the UR5 | `reachability_ur5.csv` |

The analysis computes everything before the robot moves, so the CoppeliaSim window can stay frozen
for a while. The iiwa run took about 45 minutes (2687 s) on the machine used for the paper.
The random seed is fixed (12345), so reruns give the same results.
All settings (grid, seeds, tolerances, safety margin) are at the top of each script.

## Figures and tables

```bash
pip install -r requirements.txt

# reachability map (a) and capability map (b); the second CSV only adds the UR5 table column
python tools/make_figures.py results/reachability_iiwa.csv

# cross-section capability maps of the whole workspace (forward-kinematics sampling)
python tools/workspace_capability_map.py --robot iiwa
python tools/workspace_capability_map.py --robot ur5
```

Figures are saved to `figures/`. See the header of each Python script for further options
(`--voxel`, `--samples`, `--smooth`, `--dpi`).

## Notes and limitations

- Inverse kinematics is solved numerically from a finite number of seeds and may miss existing solutions.
- The arm is modelled by spheres; self-collisions, the forearm, its fixture and cables are ignored.
- Joint limits are enforced for the iiwa; the UR5 joints are not restricted (they rotate by +/-360 degrees).
- Motion between the iiwa poses is not planned, and a single base position is analysed.
- The workspace cross-sections contain the arm and a 100 mm probe only (no tables, tank or self-collision).

## Paper

Reachability and Capability Analysis for Robotic Manipulation, 2026.

## Author

Saurabh Kulkarni, University of Lübeck

