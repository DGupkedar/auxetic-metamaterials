"""
Auxetic helmet-liner test specimens (Round 1, Taguchi L9 + control)

Every specimen is a 60 x 60 x 30 mm pad:
  - re-entrant (or hexagonal) honeycomb pattern drawn in the X-Z plane,
    extruded 60 mm along Y
  - Z (30 mm) is the impact / compression direction
  - X is the sliding direction for the oblique (33 deg) test: put the anvil's
    slope along X so the tangential load lies in the plane of the cells
  - thin solid face sheets on top and bottom spread the load

Cell geometry (standard honeycomb notation):
  h  = vertical rib length (along Z)
  l  = inclined rib length
  th = rib angle from horizontal; negative = re-entrant (auxetic),
       positive = conventional hexagon
  cell size = unit-cell width along X = 2 * l * cos(th)
  h / l is held fixed (H_OVER_L) so only angle, wall and cell size vary.

Run:  pip install trimesh shapely mapbox_earcut numpy
      python make_specimens.py
"""
import csv, math, os
import numpy as np
import trimesh
from shapely.geometry import LineString, MultiLineString, box
from shapely.ops import unary_union

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "specimens")
PAD_X, PAD_Y, PAD_Z = 60.0, 60.0, 30.0   # mm
FACE = 1.0          # face-sheet thickness top and bottom (mm); 0 = none
H_OVER_L = 2.0      # vertical rib / inclined rib length ratio
TPU_DENSITY = 1.21  # g/cm^3, typical for 95A TPU (check your spool)

# Taguchi L9 levels
ANGLES = [10, 25, 40]        # re-entrant angle (deg)
WALLS  = [0.8, 1.2, 1.6]     # wall thickness (mm)
CELLS  = [7.5, 10.0, 12.0]   # cell width (mm); each divides the 60 mm pad evenly (8, 6, 5 cells)
# (thicker walls on smaller cells nearly close the cells up; these levels
#  keep every L9 combination open and printable)
MIN_HOLE_AREA = 2.0          # mm^2: sliver gaps smaller than this are filled solid
L9 = [(1,1,1),(1,2,2),(1,3,3),(2,1,2),(2,2,3),(2,3,1),(3,1,3),(3,2,1),(3,3,2)]


def lattice_2d(theta_deg, wall, cell_w):
    """2-D lattice (shapely polygon) in the X-Z plane, clipped to the pad,
    with face sheets added. Returns (polygon, actual_cell_w, lattice_rel_density)."""
    n = max(1, round(PAD_X / cell_w))          # whole cells across X -> clean sides
    cw = PAD_X / n
    th = math.radians(theta_deg)
    l = cw / (2 * math.cos(th))
    h = H_OVER_L * l
    a1 = np.array([2 * l * math.cos(th), 0.0])
    a2 = np.array([l * math.cos(th), h + l * math.sin(th)])
    if a2[1] <= 0:
        raise ValueError("cell collapses: increase H_OVER_L or reduce angle")
    p0 = np.array([0.0, 0.0]); p1 = np.array([0.0, h])
    ribs = []
    ni = int(PAD_X / a1[0]) + 6
    nj = int(PAD_Z / a2[1]) + 6
    for j in range(-3, nj):
        for i in range(-ni, ni):
            o = i * a1 + j * a2
            q0, q1 = p0 + o, p1 + o
            ribs.append((tuple(q0), tuple(q1)))
            ribs.append((tuple(q1), tuple(q1 + [l * math.cos(th), l * math.sin(th)])))
            ribs.append((tuple(q1), tuple(q1 + [-l * math.cos(th), l * math.sin(th)])))
    net = MultiLineString(ribs).buffer(wall / 2, cap_style="round", join_style="round")
    # centre the pattern on the pad in X; start a vertical-rib node at the bottom face
    net = shapely_translate(net, PAD_X / 2 - 0.0, FACE)
    core = box(0, FACE, PAD_X, PAD_Z - FACE)
    lat = net.intersection(core)
    rel = lat.area / core.area
    shape = lat
    if FACE > 0:
        shape = unary_union([lat, box(0, 0, PAD_X, FACE), box(0, PAD_Z - FACE, PAD_X, PAD_Z)])
    return clean(shape), cw, rel


def clean(shape):
    """Close micro-gaps, fill sliver holes, drop loose crumbs, simplify."""
    from shapely.geometry import Polygon, MultiPolygon
    shape = shape.buffer(0.05, join_style="mitre").buffer(-0.05, join_style="mitre")
    parts = shape.geoms if shape.geom_type == "MultiPolygon" else [shape]
    out = []
    for p in parts:
        if p.area < 1.0:
            continue
        holes = [r for r in p.interiors if Polygon(r).area >= MIN_HOLE_AREA]
        out.append(Polygon(p.exterior, holes).simplify(0.01, preserve_topology=True))
    import shapely
    res = shapely.set_precision(unary_union(out).buffer(0), 0.001)  # snap to 1 micron grid -> clean meshes
    return res


def shapely_translate(g, dx, dz):
    from shapely import affinity
    return affinity.translate(g, dx, dz)


def to_mesh(poly):
    parts = list(poly.geoms) if poly.geom_type == "MultiPolygon" else [poly]
    meshes = [trimesh.creation.extrude_polygon(p, PAD_Y) for p in parts]
    m = trimesh.util.concatenate(meshes)
    m.merge_vertices()
    # polygon was drawn in (x, z); extrusion went along local z -> rotate so the
    # drawing lies in X-Z and the extrusion runs along +Y
    R = trimesh.transformations.rotation_matrix(math.radians(90), [1, 0, 0])
    m.apply_transform(R)                    # (x, y, z) -> (x, -z, y)
    m.apply_translation([0, PAD_Y, 0])
    return m


def hole_stats(poly):
    holes = []
    for p in (poly.geoms if poly.geom_type == "MultiPolygon" else [poly]):
        for r in p.interiors:
            from shapely.geometry import Polygon
            hp = Polygon(r)
            # smallest dimension ~ 2 * inradius estimate
            holes.append(2 * hp.area / max(hp.length, 1e-9) * 2)
    return len(holes), (min(holes) if holes else 0.0)


def build(name, theta, wall, cell, rows, note):
    poly, cw, rel = lattice_2d(theta, wall, cell)
    mesh = to_mesh(poly)
    # export lying on the patterned face (print orientation): no overhangs,
    # every wall prints vertically. Pad is then 60 (X) x 30 (Y) x 60 (Z tall).
    pm = mesh.copy()
    pm.apply_transform(trimesh.transformations.rotation_matrix(math.radians(-90), [1, 0, 0]))
    pm.apply_translation(-pm.bounds[0])
    pm.export(os.path.join(OUT, f"{name}.stl"))
    nh, min_hole = hole_stats(poly)
    mass = mesh.volume / 1000 * TPU_DENSITY
    rows.append({"file": f"{name}.stl", "angle_deg": theta, "wall_mm": wall,
                 "cell_width_mm": round(cw, 2), "lattice_rel_density": round(rel, 3),
                 "mass_g_TPU": round(mass, 1), "watertight": mesh.is_watertight,
                 "closed_cells": nh, "smallest_opening_mm": round(min_hole, 2), "note": note})
    return poly, rel


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    rows, polys = [], {}
    for k, (a, b, c) in enumerate(L9, 1):
        th, w, cs = ANGLES[a-1], WALLS[b-1], CELLS[c-1]
        name = f"R1-{k:02d}_reentrant_{th}deg_{w}mm-wall_{cs}mm-cell"
        polys[name], _ = build(name, -th, w, cs, rows, f"Taguchi L9 run {k}")
    # control: conventional hexagonal honeycomb (+30 deg), mid cell size,
    # wall thickness solved so its lattice density matches the L9 average
    target = float(np.mean([r["lattice_rel_density"] for r in rows]))
    lo, hi = 0.3, 3.0
    for _ in range(30):
        mid = (lo + hi) / 2
        _, _, rel = lattice_2d(30, mid, CELLS[1])
        lo, hi = (mid, hi) if rel < target else (lo, mid)
    w = round((lo + hi) / 2, 2)
    name = f"CTRL_hexagonal_30deg_{w}mm-wall_{CELLS[1]}mm-cell"
    polys[name], _ = build(name, 30, w, CELLS[1], rows,
                           f"Conventional honeycomb control, density matched to L9 mean ({target:.3f})")
    with open(os.path.join(OUT, "specimen_list.csv"), "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        wr.writeheader(); wr.writerows(rows)
    for r in rows:
        print(r)
    # preview sheet
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(2, 5, figsize=(20, 6.6))
    for ax, (name, poly), r in zip(axs.flat, polys.items(), rows):
        geoms = poly.geoms if poly.geom_type == "MultiPolygon" else [poly]
        for g in geoms:
            x, y = g.exterior.xy; ax.fill(x, y, color="#3b6fb6")
            for hole in g.interiors:
                x, y = hole.xy; ax.fill(x, y, color="white")
        ax.set_aspect("equal"); ax.set_xlim(-1, 61); ax.set_ylim(-1, 31); ax.axis("off")
        ax.set_title(f"{name.split('_')[0]}: {r['angle_deg']}°, {r['wall_mm']} mm wall,\n"
                     f"{r['cell_width_mm']} mm cell · {r['mass_g_TPU']} g", fontsize=10)
    plt.suptitle("Front face of each 60 x 60 x 30 mm specimen (impact is downward, top to bottom)", fontsize=12)
    plt.tight_layout(); plt.savefig(os.path.join(OUT, "specimen_preview.png"), dpi=80)
