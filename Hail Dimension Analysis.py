import csv
from pathlib import Path
import numpy as np
import trimesh
import matplotlib.pyplot as plt
import plotly.graph_objects as go
from scipy.spatial import ConvexHull
from scipy.spatial.distance import pdist, squareform

STL_PATH = "Mesh Files/potential OK record.stl"   # path to your scan
OUTPUT_STEM = Path(STL_PATH).stem
CSV_PATH = Path("output") / f"{OUTPUT_STEM}.csv"
PNG_PATH = Path("output") / f"{OUTPUT_STEM}.png"
HTML_PATH = Path("output") / f"{OUTPUT_STEM}.html"
ICE_DENSITY = 0.9            # g/cm^3 -- solid ice ~0.917; real hail is often 0.7-0.9 (air bubbles)
CUBIC_INCH_TO_CM3 = 16.387064

# ---- Load mesh ----
mesh = trimesh.load(STL_PATH, force="mesh")      # force a single Trimesh object
print(f"Vertices: {len(mesh.vertices)}, Faces: {len(mesh.faces)}")
print(f"Watertight (closed surface): {mesh.is_watertight}")  # volume only trustworthy if True
print(f"Raw bounding-box extents (in): {mesh.extents}")

# ---- Convex hull: the 'shrink-wrapped' outer surface, used for all caliper measurements ----
hull = ConvexHull(mesh.vertices)
pts = mesh.vertices[hull.vertices]               # only hull vertices matter for calipers

# ---- 1) Dmax: farthest pair of points ----
D = squareform(pdist(pts))                       # all pairwise distances between hull points
i, j = np.unravel_index(np.argmax(D), D.shape)   # indices of the farthest pair
dmax = D[i, j]
ax1 = (pts[j] - pts[i]) / dmax                   # unit vector along the major axis

# ---- 2) Dint: widest span perpendicular to Dmax ----
ref = np.array([1.0, 0, 0]) if abs(ax1[0]) < 0.9 else np.array([0, 1.0, 0])  # any non-parallel vector
u = np.cross(ax1, ref); u /= np.linalg.norm(u)   # first in-plane basis vector
v = np.cross(ax1, u)                             # second in-plane basis vector
p2 = np.c_[pts @ u, pts @ v]                     # 2D coordinates of points projected onto the plane
p2h = p2[ConvexHull(p2).vertices]                # 2D hull to keep pdist fast
D2 = squareform(pdist(p2h))
a, b = np.unravel_index(np.argmax(D2), D2.shape)
dint = D2[a, b]
dir2 = (p2h[b] - p2h[a]) / dint                  # direction in 2D plane
ax2 = dir2[0] * u + dir2[1] * v                  # convert back to a 3D unit vector

# ---- 3) Dmin: extent along the axis orthogonal to both ----
ax3 = np.cross(ax1, ax2)
proj3 = pts @ ax3
dmin = np.ptp(proj3)                             # max - min projection = thickness

# ---- Minimum thickness from any direction (check every hull face normal) ----
normals = hull.equations[:, :3]                  # outward unit normals of hull faces
min_width = np.inf
for k in range(0, len(normals), 2000):           # chunked to limit memory use
    proj = pts @ normals[k:k+2000].T             # project points onto each normal
    min_width = min(min_width, np.ptp(proj, axis=0).min())

# ---- Oriented bounding box (cross-check) ----
obb = np.sort(mesh.bounding_box_oriented.primitive.extents)[::-1]

# ---- Volume-based metrics ----
print("\n=== Results (inches unless noted) ===")
print(f"Dmax (max caliper):       {dmax:.2f}")
print(f"Dint (perp. to Dmax):     {dint:.2f}")
print(f"Dmin (perp. to both):     {dmin:.2f}")
print(f"Min thickness (any dir):  {min_width:.2f}")
print(f"Oriented bbox extents:    {obb.round(2)}")
print(f"Aspect ratio Dmin/Dmax:   {dmin/dmax:.3f}")
print(f"Surface area (in^2):      {mesh.area:.2f}")
if mesh.is_watertight:
    vol = abs(mesh.volume)
    esd = (6 * vol / np.pi) ** (1/3)             # diameter of a sphere with the same volume
    mass_g = vol * CUBIC_INCH_TO_CM3 * ICE_DENSITY
    print(f"Volume (in^3):            {vol:.2f}")
    print(f"Equivalent sphere diam:   {esd:.2f} in")
    print(f"Estimated mass:           {mass_g:.2f} g @ {ICE_DENSITY} g/cm^3")
else:
    print("Mesh not watertight -- volume/ESD/mass skipped. Repair holes first (e.g., Meshmixer, or mesh.fill_holes()).")

measurements = [
    ("Watertight", mesh.is_watertight, ""),
    ("Dmax", dmax, "in"),
    ("Dint", dint, "in"),
    ("Dmin", dmin, "in"),
    ("Min thickness", min_width, "in"),
    ("Oriented bbox extent 1", obb[0], "in"),
    ("Oriented bbox extent 2", obb[1], "in"),
    ("Oriented bbox extent 3", obb[2], "in"),
    ("Aspect ratio Dmin/Dmax", dmin / dmax, "ratio"),
    ("Surface area", mesh.area, "in^2"),
]
if mesh.is_watertight:
    measurements.extend([
        ("Volume", vol, "in^3"),
        ("Equivalent sphere diameter", esd, "in"),
        ("Estimated mass", mass_g, "g"),
        ("Ice density", ICE_DENSITY, "g/cm^3"),
    ])

CSV_PATH.parent.mkdir(parents=True, exist_ok=True)
with open(CSV_PATH, "w", newline="", encoding="utf-8") as csv_file:
    writer = csv.writer(csv_file)
    writer.writerow(["Measurement", "Value", "Units"])
    writer.writerows(measurements)
print(f"Measurements saved to {CSV_PATH}")

# ---- Plot so you can visually verify the axes ----
c = mesh.vertices.mean(axis=0)                   # centroid for drawing axes
fig = plt.figure(figsize=(7, 7))
axp = fig.add_subplot(projection="3d")
s = mesh.vertices[::max(1, len(mesh.vertices)//5000)]  # subsample for speed
axp.scatter(*s.T, s=1, alpha=0.3, c="gray")
axp.set_xlabel("X (in)")
axp.set_ylabel("Y (in)")
axp.set_zlabel("Z (in)")
for vec, L, col, name in [(ax1, dmax, "r", "Dmax"), (ax2, dint, "g", "Dint"), (ax3, dmin, "b", "Dmin")]:
    seg = np.array([c - vec * L/2, c + vec * L/2])  # line centered on centroid
    axp.plot(*seg.T, col, lw=3, label=f"{name} = {L:.1f}")
axp.plot(*np.array([pts[i], pts[j]]).T, "ko", ms=6)  # actual Dmax endpoints
axp.set_box_aspect(np.ptp(mesh.vertices, axis=0))     # equal scaling
axp.legend()
plt.savefig(PNG_PATH, dpi=150)

interactive_fig = go.Figure()
interactive_fig.add_trace(go.Scatter3d(
    x=s[:, 0], y=s[:, 1], z=s[:, 2],
    mode="markers",
    marker=dict(size=2, color="gray", opacity=0.35),
    name="STL surface samples",
))
plotly_colors = {"r": "red", "g": "green", "b": "blue"}
for vec, length, color, name in [(ax1, dmax, "r", "Dmax"), (ax2, dint, "g", "Dint"), (ax3, dmin, "b", "Dmin")]:
    segment = np.array([c - vec * length / 2, c + vec * length / 2])
    interactive_fig.add_trace(go.Scatter3d(
        x=segment[:, 0], y=segment[:, 1], z=segment[:, 2],
        mode="lines",
        line=dict(color=plotly_colors[color], width=6),
        name=f"{name} = {length:.2f} in",
    ))
interactive_fig.update_layout(
    title="Hailstone dimensions",
    scene=dict(
        xaxis_title="X (in)",
        yaxis_title="Y (in)",
        zaxis_title="Z (in)",
        aspectmode="data",
    ),
)
interactive_fig.write_html(str(HTML_PATH), include_plotlyjs=True)
plt.show()