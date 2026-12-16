#!/usr/bin/env python3
"""
Spiral minora (twisted double-helix lattice skyscraper) - support-free, solid model.

The whole tower is ONE radial surface r(theta, z): every horizontal slice is a
star-shaped region around the vertical axis.  That gives three guarantees:

  * the mesh is a closed, watertight, solid body (no hollow core);
  * every slice contains the axis, so no part can start "in the air"
    (no floating islands -> no supports for islands);
  * overhangs only come from dr/dz, which we keep below ~1 (<= ~45 deg).

Features are surface relief on a solid twisted core:
  - two helical lattice bands (rails + crossing diagonal braces) = "double helix";
  - floor slabs as rings with a chamfered (<=42 deg) underside and flat top;
  - a flared base and a flame-like crown (two fins + a central needle),
    all of which only narrow upwards;
  - rectangular plinth with optional small cone trees.

Usage:  python3 generate.py [--height 200] [--out out_dir] [--no-trees]
Requires: numpy, trimesh, manifold3d
"""
import argparse
import os

import numpy as np
import trimesh
import manifold3d as m3d


# ---------------------------------------------------------------- parameters
def default_params(height=200.0):
    k = height / 200.0          # everything below is designed for 200 mm, then scaled
    P = dict(
        height=height,          # total height incl. plinth [mm]
        plinth_h=5.0 * k,
        plinth_x=150.0 * k,
        plinth_y=125.0 * k,
        plinth_chamfer=1.2 * k,
        R_body=24.0 * k,        # mean radius of the tower body
        bulge=8.0 * k,          # extra radius at mid height
        ellipse=0.11,           # cross-section ovality (twisted)
        env_twist_turns=0.40,   # twist of the oval core
        flare_R=34.0 * k,       # extra radius at the ground
        flare_h=36.0 * k,       # height of the flared base
        band_turns=1.0,        # turns of the double helix bands
        band_hw=0.62,           # half width of a band [rad]
        relief=3.8 * k,         # depth of lattice relief (rib top above core)
        flank=0.85,             # rib flank slope (dr / d(perp. distance)); 0.85 -> 40 deg
        rail_w=3.4 * k,         # flat top width of band edge rails
        brace_w=2.4 * k,        # flat top width of diagonal braces
        brace_period=30.0 * k,  # vertical period of the diagonal braces
        floor_period=6.2 * k,   # floor to floor height
        floor_p=1.5 * k,        # how far a floor slab sticks out of the core
        floor_ramp=2.0 * k,     # chamfered underside height (p/ramp = slope)
        floor_top=1.0 * k,      # flat slab edge height
        crown_t=0.72,           # crown starts at this fraction of tower height
        needle_R=0.30,          # needle radius at crown start (x R)
        needle_tip=0.7 * k,     # needle tip radius
        trees=True,
        tree_r=4.5 * k,
        tree_h=15.0 * k,
        n_theta=640,
        dz=0.28 * k,
    )
    return P


def smoothstep(a, b, x):
    t = np.clip((x - a) / (b - a), 0.0, 1.0)
    return t * t * (3 - 2 * t)


def wrap(a):
    return (a + np.pi) % (2 * np.pi) - np.pi


def rib(dist, top_w, relief, flank):
    """Trapezoid rib profile: 1*relief on the flat top, falling with slope `flank`."""
    return np.clip(relief - (np.abs(dist) - top_w / 2) * flank, 0.0, relief)


# ---------------------------------------------------------------- radius field
def smax(a, b, k):
    """Smooth maximum (rounded crease). Gradient is a convex mix of the inputs'
    gradients, so it never makes a slope steeper than the steeper input."""
    h = np.clip(k - np.abs(a - b), 0, None) / k
    return np.maximum(a, b) + h * h * k * 0.25


def smin(a, b, k):
    return -smax(-a, -b, k)


def radius_field(P, z, th):
    """z: (M,) tower-local heights (0 = top of plinth). th: (N,) angles.
    Returns r with shape (M, N)."""
    Ht = P["height"] - P["plinth_h"]
    Z = z[:, None]
    TH = th[None, :]
    t = np.clip(Z / Ht, 0, 1)
    tc = P["crown_t"]
    sc = Ht / 195.0

    # twist rates fade out in the crown so the fins rise vertically (no overhang)
    zz = np.linspace(0, Ht, 4001)
    rate = 1.0 - smoothstep((tc - 0.07) * Ht, (tc + 0.02) * Ht, zz)
    cum = np.concatenate([[0], np.cumsum((rate[1:] + rate[:-1]) / 2 * np.diff(zz))])

    def twist(turns, zq):
        return np.interp(np.clip(zq, 0, Ht), zz, cum) * turns * 2 * np.pi / Ht

    def twist_rate(turns, zq):
        return np.interp(np.clip(zq, 0, Ht), zz, rate) * turns * 2 * np.pi / Ht

    def band_hw(zq):  # band half width shrinks inside the crown (fins get slimmer)
        sq = np.clip((zq / Ht - tc) / (1 - tc), 0, 1)
        return P["band_hw"] * (1 - 0.75 * sq ** 1.2)

    phi_env = twist(P["env_twist_turns"], Z)
    phi_b = twist(P["band_turns"], Z)
    w_b = twist_rate(P["band_turns"], Z)
    hw = band_hw(Z)
    sq_ = np.clip((t - tc) / (1 - tc), 1e-6, 1)
    dhw = np.where((t > tc) & (t < 1), -0.75 * 1.2 * sq_ ** 0.2 * P["band_hw"] / ((1 - tc) * Ht), 0.0)

    # ---- envelope (outer surface of the ribs)
    R = P["R_body"] + P["bulge"] * np.sin(np.pi * np.clip((t - 0.05) / 0.85, 0, 1)) ** 1.5
    zf = P["flare_h"]
    R = R + P["flare_R"] * np.clip(1 - Z / zf, 0, 1) ** 2.0
    ell = 1 + P["ellipse"] * np.cos(2 * (TH - phi_env))
    env = R * ell

    # ---- crown: body tapers to a needle, the two bands rise as flame fins,
    #      two smaller fins in between.  Everything only narrows upwards.
    s = np.clip((t - tc) / (1 - tc), 0, 1)
    Rc = P["R_body"] + P["bulge"] * np.sin(np.pi * min((tc - 0.05) / 0.85, 1)) ** 1.5
    taper = env * np.clip(1 - (s / 0.38) ** 1.3, 0, 1) ** 0.6
    needle = Rc * P["needle_R"] * (1 - s) ** 1.3 + P["needle_tip"]
    fins = np.zeros_like(env)
    for k, top_s, wfac in [(0, 0.88, 1.0), (1, 0.88, 1.0), (0.5, 0.66, 0.6), (1.5, 0.66, 0.6)]:
        d = wrap(TH - phi_b - k * np.pi)
        h = hw * wfac
        G = np.where(np.abs(d) < h, ((1 + np.cos(np.pi * d / h)) / 2) ** 0.6, 0.0)
        hp = np.clip(1 - (s / top_s) ** 3.0, 0, 1) ** 0.7
        fins = np.maximum(fins, env * hp * G)
    crown_env = np.maximum(np.maximum(taper, fins), needle)
    env = np.where(t > tc, crown_env, env)

    # ---- lattice relief (in mm on the unrolled surface)
    relief, fl = P["relief"], P["flank"]
    Rloc = R
    lat = np.zeros(np.broadcast(Z, TH).shape)
    per = P["brace_period"]
    for k in range(2):
        d = wrap(TH - phi_b - k * np.pi)         # angle from band centre
        # rails on both band edges
        for sgn in (-1, 1):
            slope = Rloc * (w_b + sgn * dhw)
            dist = (d - sgn * hw) * Rloc / np.sqrt(1 + slope ** 2)
            lat = np.maximum(lat, rib(dist, P["rail_w"], relief, fl))
        # two crossing zig-zag braces -> diamond cells
        # (true point-to-segment distance, so the ribs are continuous at the apexes)
        for ph in (0.0, 0.5):
            c = ph + 0.25 * k
            m0 = np.floor((Z / per + c) * 2)
            best = np.full(np.broadcast(Z, TH).shape, 1e9)
            for o in (-1, 0, 1):
                ma, mb = m0 + o, m0 + o + 1
                za, zb = (ma / 2 - c) * per, (mb / 2 - c) * per
                ta = np.where(ma % 2 == 0, 1.0, -1.0) * 0.92
                tha = twist(P["band_turns"], za) + k * np.pi + ta * band_hw(za)
                thb = twist(P["band_turns"], zb) + k * np.pi - ta * band_hw(zb)
                px, pz = wrap(TH - tha) * Rloc, Z - za
                sx, sz = wrap(thb - tha) * Rloc, zb - za
                lam = np.clip((px * sx + pz * sz) / (sx * sx + sz * sz), 0, 1)
                best = np.minimum(best, np.hypot(px - lam * sx, pz - lam * sz))
            lat = np.maximum(lat, rib(best, P["brace_w"], relief, fl))
    lat = smin(lat, np.full_like(lat, relief), 0.8 * sc)      # rounded rib tops
    # feet of the lattice: full contact with the plinth on the first millimetre
    lat = np.maximum(lat, relief * np.clip(1 - Z / (1.0 * sc), 0, 1))
    # relief fades out at the very top of the fins so tips stay solid
    lat = lat + (relief - lat) * smoothstep((tc + 0.13) * Ht, (tc + 0.17) * Ht, Z)

    # ---- floor slabs on the core
    fp = P["floor_period"]
    z0 = zf * 0.95                               # first floor slab
    z_end = (tc - 0.01) * Ht                     # last slab must end below the crown
    w = (Z - z0) % fp
    ramp, top, p = P["floor_ramp"], P["floor_top"], P["floor_p"]
    slab = np.where(w < ramp, p * w / ramp, np.where(w < ramp + top, p, 0.0))
    # only complete slabs: each starts at r=0 (chamfer) and ends with a drop (upward face)
    slab_start = Z - w
    slab = np.where((Z >= z0) & (slab_start + ramp + top <= z_end), slab, 0.0)

    core = env - relief + slab
    r = smax(core, env - relief + lat, 0.9 * sc)
    r = np.maximum(r, needle * (t > tc))
    return r


# ---------------------------------------------------------------- mesh
def tower_mesh(P):
    Ht = P["height"] - P["plinth_h"]
    n = P["n_theta"]
    th = np.linspace(0, 2 * np.pi, n, endpoint=False)
    nz = int(np.ceil((Ht + 0.6) / P["dz"]))
    z = np.linspace(-0.6, Ht, nz + 1)
    r = radius_field(P, np.clip(z, 0, None), th)
    r = np.maximum(r, 0.35)
    M = len(z)
    X = r * np.cos(th)[None, :]
    Y = r * np.sin(th)[None, :]
    Zg = np.repeat(z[:, None], n, axis=1)
    V = np.stack([X, Y, Zg], -1).reshape(-1, 3)
    bot = len(V)
    top = bot + 1
    V = np.vstack([V, [0, 0, z[0]], [0, 0, Ht + 0.0]])
    # top ring sits at Ht: pull the cap a little above so the tip is a short cone
    V[top, 2] = Ht + P["needle_tip"] * 0.8

    idx = np.arange(M * n).reshape(M, n)
    a = idx[:-1, :]
    b = idx[:-1, np.r_[1:n, 0]]
    c = idx[1:, np.r_[1:n, 0]]
    d = idx[1:, :]
    F = np.concatenate([np.stack([a, b, c], -1).reshape(-1, 3),
                        np.stack([a, c, d], -1).reshape(-1, 3)])
    ring0 = idx[0]
    ringT = idx[-1]
    Fb = np.stack([np.full(n, bot), np.roll(ring0, -1), ring0], -1)
    Ft = np.stack([np.full(n, top), ringT, np.roll(ringT, -1)], -1)
    F = np.vstack([F, Fb, Ft])
    return V, F


def box_manifold(sx, sy, sz, ch):
    """Plinth with chamfered top edges (chamfer only on top -> no overhang)."""
    lo = m3d.Manifold.cube([sx, sy, sz - ch]).translate([-sx / 2, -sy / 2, 0])
    pts = np.array([[-sx / 2, -sy / 2], [sx / 2, -sy / 2], [sx / 2, sy / 2], [-sx / 2, sy / 2]])
    top = m3d.Manifold.extrude(m3d.CrossSection([pts]), ch, scale_top=[(sx - 2 * ch) / sx, (sy - 2 * ch) / sy])
    return lo + top.translate([0, 0, sz - ch])


def tree_manifold(r, h, x, y, z0):
    """Small pine: trunk + 3 tiers. Each tier's underside widens at ~39 deg, so the
    tree prints without supports (no flat undersides)."""
    tr = max(0.8, 0.18 * r)                      # trunk radius (>= 1.6 mm wide)
    t = m3d.Manifold.cylinder(h * 0.35, tr, tr, 24)
    zt = h * 0.18
    for i, f in enumerate((1.0, 0.8, 0.6)):
        R = r * f
        uh = (R - tr) * 1.25                                                     # 39 deg underside
        under = m3d.Manifold.cylinder(uh, tr * 0.9, R, 48).translate([0, 0, zt])
        cone = m3d.Manifold.cylinder(h * 0.34, R, 0.3, 48).translate([0, 0, zt + uh])  # narrows upward
        t = t + under + cone
        zt += uh + h * 0.17
    return t.translate([x, y, z0 - 0.3])


def build(P):
    V, F = tower_mesh(P)
    V[:, 2] += P["plinth_h"]
    tower = m3d.Manifold(m3d.Mesh(vert_properties=V.astype(np.float32), tri_verts=F.astype(np.uint32)))
    if tower.status() != m3d.Error.NoError:
        raise RuntimeError(f"tower mesh not manifold: {tower.status()}")
    plinth = box_manifold(P["plinth_x"], P["plinth_y"], P["plinth_h"], P["plinth_chamfer"])
    model = plinth + tower
    if P["trees"]:
        sx, sy, ph = P["plinth_x"], P["plinth_y"], P["plinth_h"]
        for fx, fy, sc in [(-0.40, -0.36, 1.0), (-0.33, -0.40, 0.75), (0.40, -0.34, 0.9),
                           (0.42, 0.30, 1.0), (0.34, 0.38, 0.8), (-0.41, 0.33, 0.85),
                           (0.0, -0.43, 0.7), (0.08, -0.42, 0.9)]:
            model = model + tree_manifold(P["tree_r"] * sc, P["tree_h"] * sc, fx * sx, fy * sy, ph)
    out = model.to_mesh()
    mesh = trimesh.Trimesh(vertices=np.asarray(out.vert_properties)[:, :3],
                           faces=np.asarray(out.tri_verts), process=False)
    return mesh


# ---------------------------------------------------------------- checks
def overhang_report(mesh, bed_z=0.0):
    n = mesh.face_normals
    A = mesh.area_faces
    zc = mesh.triangles_center[:, 2]
    down = -n[:, 2]
    on_bed = zc < bed_z + 1e-3
    ang = np.degrees(np.arcsin(np.clip(down, 0, 1)))   # overhang angle measured from vertical
    rep = {}
    total_down = A[(down > 0) & ~on_bed].sum()
    for lim in (30, 40, 45, 50, 60, 70):
        rep[f">{lim}deg_from_vertical_mm2"] = float(A[(ang > lim) & ~on_bed].sum())
    rep["max_overhang_deg_from_vertical"] = float(ang[~on_bed].max())
    rep["p99.9_overhang_deg"] = float(np.percentile(ang[~on_bed & (down > 0)], 99.9))
    rep["downward_area_mm2"] = float(total_down)
    return rep


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--height", type=float, default=200.0)
    ap.add_argument("--out", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "output"))
    ap.add_argument("--no-trees", action="store_true")
    ap.add_argument("--n-theta", type=int, default=None)
    ap.add_argument("--dz", type=float, default=None)
    a = ap.parse_args()
    P = default_params(a.height)
    P["trees"] = not a.no_trees
    if a.n_theta:
        P["n_theta"] = a.n_theta
    if a.dz:
        P["dz"] = a.dz
    os.makedirs(a.out, exist_ok=True)
    mesh = build(P)
    name = f"spiral_minora_{int(round(a.height))}mm"
    mesh.export(os.path.join(a.out, name + ".stl"))
    try:
        mesh.export(os.path.join(a.out, name + ".3mf"))
    except Exception as e:  # 3mf export needs lxml / networkx
        print("3mf export skipped:", e)
    ext = mesh.bounds
    print("bounds mm:", np.round(ext, 2).tolist())
    print("triangles:", len(mesh.faces))
    print("watertight:", mesh.is_watertight, " winding consistent:", mesh.is_winding_consistent,
          " volume cm3:", round(mesh.volume / 1000, 1))
    for k, v in overhang_report(mesh).items():
        print(f"  {k}: {v:.2f}")


if __name__ == "__main__":
    main()
