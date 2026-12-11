# Record Hail Analysis

This Python script analyzes a hailstone STL mesh and calculates dimensional and physical properties. It also creates a static 3D PNG, a CSV results file, and an interactive HTML 3D view.

## Requirements

- Python 3
- NumPy
- Trimesh
- SciPy
- Matplotlib
- Plotly

Install the dependencies from the project directory:

```powershell
python -m pip install -r requirements.txt
```

## Prepare the STL

Place the STL file in the `Mesh Files` folder. The script currently uses:

```text
Mesh Files/potential OK record.stl
```

To analyze a different file, change `STL_PATH` near the top of `Hail Dimension Analysis.py`:

```python
STL_PATH = "Mesh Files/your-file-name.stl"
```

The STL coordinates must use inches. The script is configured for inch-based geometry and converts cubic inches to cubic centimeters for mass estimates.

## Run the Script

Open a terminal in this project directory and run:

```powershell
python "Hail Dimension Analysis.py"
```

Keep the Matplotlib plot window open to inspect the static 3D view. The script creates the `output` folder if needed and saves all generated files there.

## Output Files

Output filenames are derived from the STL filename. For `potential OK record.stl`, the script creates:

- `output/potential OK record.csv` - measurement values and units
- `output/potential OK record.png` - static 3D plot
- `output/potential OK record.html` - interactive 3D Plotly view

Open the HTML file in a browser to rotate and zoom the model.

## Measurements

- `Dmax`: Maximum caliper diameter.
- `Dint`: Widest perpendicular span relative to Dmax.
- `Dmin`: Minimum extent perpendicular to Dmax and Dint.
- `Min thickness`: Minimum width found across convex-hull face normal directions.
- `Oriented bbox extent`: Sorted extents of the mesh's oriented bounding box.
- `Aspect ratio Dmin/Dmax`: Dmin divided by Dmax.
- `Surface area`: Mesh surface area in square inches.

When the mesh is watertight, the CSV and terminal output also include:

- Volume in cubic inches
- Equivalent-sphere diameter in inches
- Estimated mass in grams
- Ice density in grams per cubic centimeter

## Watertight Mesh Status

Volume, equivalent-sphere diameter, and estimated mass are skipped when `mesh.is_watertight` is `False`. The script reports this status in the terminal and CSV. A visually complete STL can still fail Trimesh's topological watertight check due to boundary edges or other mesh topology issues.
