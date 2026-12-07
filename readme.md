# Determinate Beam Analysis

A Python-based beam analysis tool that calculates reactions, forces, slope, and deflection, then generates engineering diagrams and a PDF report.

A Python tool for analyzing determinate beams. Enter beam geometry, support
conditions, and loads in the terminal to calculate reactions, internal forces,
slope, and deflection. Each completed analysis automatically generates a
numbered A4 PDF report and five high-resolution diagrams.

## Features

- Simply supported beams, including overhangs.
- Cantilever beams fixed at either the left or right end.
- Point loads, uniformly distributed loads (UDL), varying distributed loads
  (UVL), applied moments, and axial loads.
- Support reactions, shear force, bending moment, and axial force.
- Zero shear, zero moment, and zero slope locations.
- Slope and deflection equations using Macaulay's method.
- Maximum and minimum analysis results with locations.
- Automatically generated PDF reports and separate 300 DPI diagrams.
- Sequential report numbering that continues across program runs without
  replacing existing reports or diagrams.

## Requirements

- Python 3
- NumPy
- Matplotlib
- ReportLab

Install the Python dependencies from the project directory:

```powershell
python -m pip install -r requirements.txt
```

## Run

Start the interactive program:

```powershell
python app.py
```

Choose a beam mode:

1. **Simply supported beam** — enter the pin and roller positions. The default
   positions are at the two ends of the beam; moving them inward allows
   overhangs.
2. **Cantilever beam** — choose whether the fixed end is on the left or right.

Then enter the beam span and flexural rigidity, and add loads from the menu.
Choose `0) Done` to run the analysis and generate the report. Blank EI input
uses the default value of `10000 kN.m2`. The interactive run displays the
diagrams; close each plot window to continue.

### Load menu

| Option | Load | Inputs |
|---|---|---|
| 1 | Point load | Magnitude (kN), position (m) |
| 2 | UDL | Intensity (kN/m), start and end positions (m) |
| 3 | UVL | Start and end intensities (kN/m), start and end positions (m) |
| 4 | Applied moment | Magnitude (kN.m), position (m) |
| 5 | Axial load | Magnitude (kN), position (m) |
| 0 | Finish loading | Analyze the beam and create report files |

## Units

- Length and position: metres (m)
- Force and distributed load: kN and kN/m
- Moment: kN.m
- Flexural rigidity: EI in kN.m2

## Sign convention

- Point loads and distributed loads: positive downward.
- Applied moments: positive clockwise.
- Axial loads: positive to the right.
- Shear force (V): positive clockwise shear.
- Bending moment (M): positive sagging.
- Axial force (N): positive tension.
- Deflection (y): positive upward; downward deflection is negative.

## Generated files

The program creates the following folders in the project directory:

```text
output/
├── 01_Beam_Analysis_Report.pdf
├── 02_Beam_Analysis_Report.pdf
└── diagrams/
    ├── 01LD10m.png
    ├── 01SFD10m.png
    ├── 01BMD10m.png
    ├── 01AFD10m.png
    └── 01ElasticCurve10m.png
```

The serial number and span in the filenames are generated dynamically. Each
PDF is named `[serial]_Beam_Analysis_Report.pdf`; each run also creates a
loading diagram (LD), shear force diagram (SFD), bending moment diagram (BMD),
axial force diagram (AFD), and elastic curve in `output/diagrams/`. The report
includes the input data, support reactions, Macaulay equations, critical
points, diagrams, and summary results. Its page header links to
[sakibzyx.github.io](https://sakibzyx.github.io).

Serial numbering continues from the highest existing report or diagram number.
Existing generated files are not overwritten.

## Limitations

- The program supports simply supported and cantilever beams only; it does not
  analyze indeterminate structures.
- The beam is modeled with a constant flexural rigidity (EI) and linear-elastic
  double-integration analysis.
- Shear deformation, material nonlinearity, buckling, and automated member
  design/code checks are not included.
- Results depend on correct geometry, support positions, load values, units,
  and sign conventions supplied by the user.

## Disclaimer

This software is intended for educational and preliminary analysis. Its results
are not a substitute for independent verification, applicable design codes, or
review by a qualified structural engineer. Do not rely on this program alone
for construction or other safety-critical decisions.

## Author

**Md Sakibul Hasan**  
BSc in Civil Engineering, Dhaka University of Engineering & Technology (DUET)  
Email: [2301094@student.duet.ac.bd](mailto:2301094@student.duet.ac.bd)
