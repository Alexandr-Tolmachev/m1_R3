"""Render the full modified component and the strip between two adjacent components."""
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
import numpy as np
from scipy.spatial import ConvexHull

from verify import load_points

base = Path(__file__).resolve().parent
scale, spacing, height, layers = load_points(base / "data/ab.txt.gz")
integer_points = np.array([(x, y, z) for z, poly in layers for x, y in poly])
points = integer_points * (np.array([1, math.sqrt(3), math.sqrt(6)]) / scale)
hull = ConvexHull(points)

# Orthographic projection of the visible facets of the full convex hull.
view = np.array([.76, .45, .46])
view /= np.linalg.norm(view)
right = np.cross([0, 0, 1], view)
right /= np.linalg.norm(right)
up = np.cross(view, right)
facets = hull.equations[:, :3] @ view > 0
projected = np.column_stack([points @ right, points @ up])
light = np.array([-.20, -.42, .88])
shading = .70 + .27 * (hull.equations[facets, :3] @ light)
body_color = "#216e86"
base_rgb = np.array(matplotlib.colors.to_rgb(body_color))
colors = shading[:, None] * base_rgb

# Intersect the full hull with the vertical plane of azimuth 30 degrees.
# In integer coordinates that plane has equation x-3y=0.
side = integer_points[:, 0] - 3 * integer_points[:, 1]
edges = np.unique(np.sort(np.concatenate([hull.simplices[:, [0, 1]],
                 hull.simplices[:, [1, 2]], hull.simplices[:, [0, 2]]]), axis=1), axis=0)
left, right = edges.T
crossing = (side[left] * side[right]) < 0
a, b = left[crossing], right[crossing]
fraction = side[a] / (side[a] - side[b])
on_plane = hull.vertices[side[hull.vertices] == 0]
intersections = np.vstack([points[on_plane], points[a] + fraction[:, None]*(points[b]-points[a])])
horizontal = np.array([math.sqrt(3)/2, 1/2, 0])
vertical = np.array([0, 0, 1])
projection = np.column_stack([intersections @ horizontal, intersections @ vertical])
section = projection[ConvexHull(projection).vertices]
offset = np.array([spacing / (math.sqrt(3)*scale), math.sqrt(6)*height/scale])
normal = offset / np.linalg.norm(offset)
tangent = np.array([-normal[1], normal[0]])
foot = (np.linalg.norm(offset)-1) / 2 * normal

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "pdf.fonttype": 42})
fig, (shape, placement) = plt.subplots(1, 2, figsize=(7.1, 2.75), layout="constrained",
                                      gridspec_kw={"width_ratios": [1, 1.35]})
shape.add_collection(PolyCollection(projected[hull.simplices[facets]], facecolors=colors,
                                   edgecolors=colors, linewidths=.18, rasterized=True))
shape.autoscale()
shape.set_title("(a) Convex component")

placement.fill(*section.T, color=body_color, alpha=.90)
placement.fill(*(offset-section).T, color="#bb481b", alpha=.83)
placement.scatter(*np.vstack([[0, 0], offset]).T, s=15, marker="+", color="#111111")
for anchor in (foot, offset-foot):
    line = anchor + np.outer([-.43, .43], tangent)
    placement.plot(*line.T, ls="--", lw=1, color="#455661")
shift = -.075*tangent
placement.annotate("", xy=offset-foot+shift, xytext=foot+shift,
                   arrowprops={"arrowstyle": "<->", "color": "#334450", "shrinkA": 0, "shrinkB": 0})
placement.text(*(offset/2+shift-.13*tangent), "1", ha="center", va="center")
placement.set_title("(b) Vertical section through two sites")
placement.margins(.06)
for ax in (shape, placement):
    ax.set_aspect("equal")
    ax.axis("off")
fig.savefig(base/"component-and-gap.pdf", dpi=280,
            metadata={"Author": "", "Title": "Convex component and separating planes"})
