#!/usr/bin/env python3
"""
Barg shaklidagi osvejitel ushlagichi -- car cup-holder adapter that holds a
spherical air-freshener ball between two upward leaves.

Printed upright (cup bottom on the bed), support-free:
  * cup: slightly tapered solid cylinder with vertical grooves (no overhang);
  * collar: ring wider than the cup, its underside is a 45 deg chamfer;
  * seat: spherical dish in the collar top (concave up -> no overhang);
  * leaves: shells that follow the ball (radius R + clearance) below the ball's
    equator and flare slightly outward above it, so the inner face never faces
    down. Each leaf grows out of a 45 deg foot on the collar top, so the low,
    flat part of the sphere never has to be printed in the air.
  * leaf veins: low raised ridges (midrib + side veins) with ~39 deg flanks.

Usage:  python3 generate.py [--ball 88] [--cup 70] [--out out_dir]
Requires: numpy, trimesh, manifold3d (lxml, networkx for 3MF)
"""
import argparse
import os

import numpy as np
import trimesh
import manifold3d as m3d


# ---------------------------------------------------------------- parameters
def default_params(ball_d=88.0, cup_d=70.0):
    P = dict(
        ball_d=ball_d,          # air-freshener ball diameter
        clear=0.8,              # radial clearance around the ball
        cup_d=cup_d,            # cup diameter at its top (goes into the car cup holder)
        cup_taper=4.0,          # bottom is this much smaller in diameter
        cup_h=40.0,             # straight (tapered) cup height
        collar_over=6.0,        # collar sticks out this much past the cup (radius)
        collar_h=5.0,           # vertical part of the collar (above the 45 deg chamfer)
        seat_depth=7.0,         # how deep the ball sinks into the collar top
        groove_n=16, groove_w=2.2, groove_d=0.8,   # vertical grooves on the cup
        bed_chamfer=0.6,        # 45 deg chamfer at the bed (against elephant foot)
        top_z=110.0,            # tip height of the leaves (= total height)
        leaf_t=3.4,             # leaf thickness at base ...
        leaf_t_tip=2.4,         # ... and at the tip
        leaf_w0=30.0,           # leaf half width (arc length) at the base
        leaf_wm=45.0,           # max half width
        leaf_wpos=0.40,         # where the max width is (0..1 of leaf height)
        leaf_tip_w=0.9,         # half width kept at the very tip (printable)
        flare=5.5,              # outward flare of the tips above the ball equator
        curl=0.10,              # tip shifts sideways (rad) -> slightly asymmetric leaf
        vein_h=0.7, vein_w=1.0, vein_flank=0.8,
        n_u=140, n_v=260,
    )
    return P


def derived(P):
    D = {}
    D["R_ball"] = P["ball_d"] / 2
    D["Ri"] = D["R_ball"] + P["clear"]                  # seat / leaf inner radius
    D["R_cup_top"] = P["cup_d"] / 2
    D["R_cup_bot"] = (P["cup_d"] - P["cup_taper"]) / 2
    D["R_collar"] = D["R_cup_top"] + P["collar_over"]
    D["z_collar0"] = P["cup_h"]
    D["z_top_flat"] = P["cup_h"] + P["collar_over"] + P["collar_h"]   # 45 deg chamfer height = overhang
    D["z_ball_bot"] = D["z_top_flat"] - P["seat_depth"]
    D["zc"] = D["z_ball_bot"] + D["Ri"]                 # centre of the clearance sphere
    return D


def smoothstep(a, b, x):
    t = np.clip((x - a) / (b - a), 0.0, 1.0)
    return t * t * (3 - 2 * t)


# ---------------------------------------------------------------- body
def body_manifold(P, D):
    c = P["bed_chamfer"]
    prof = [
        (0, 0),
        (D["R_cup_bot"] - c, 0),
        (D["R_cup_bot"], c),
        (D["R_cup_top"], D["z_collar0"]),
        (D["R_collar"], D["z_collar0"] + P["collar_over"]),   # 45 deg chamfer
        (D["R_collar"], D["z_top_flat"] - 0.8),
        (D["R_collar"] - 0.8, D["z_top_flat"]),                # soft top edge
        (0, D["z_top_flat"]),
    ]
    body = m3d.Manifold.revolve(m3d.CrossSection([np.array(prof)]), 256)
    # vertical V grooves, open at the bed. Near the collar each groove runs out
    # at 45 deg, so its upper end is a slope, not a flat ceiling.
    gw, gd = P["groove_w"], P["groove_d"]
    zt = D["z_collar0"] - 3.0

    def r_cup(z):
        return D["R_cup_bot"] + (D["R_cup_top"] - D["R_cup_bot"]) * z / D["z_collar0"]

    def section(z, depth):
        r = r_cup(z)
        return [[r - depth, 0, z], [r + 2.0, -gw / 2 - (2.0 + depth) * gw / (2 * gd), z],
                [r + 2.0, gw / 2 + (2.0 + depth) * gw / (2 * gd), z]]

    pts = section(-0.5, gd) + section(zt, gd) + section(zt + gd + 0.4, -0.4)
    groove = m3d.Manifold.hull_points(pts)
    for k in range(P["groove_n"]):
        a = 360.0 * (k + 0.5) / P["groove_n"]
        body = body - groove.rotate([0, 0, a])
    return body


# ---------------------------------------------------------------- leaves
def leaf_width(P, t):
    w0, wm, tp, wt = P["leaf_w0"], P["leaf_wm"], P["leaf_wpos"], P["leaf_tip_w"]
    lo = w0 + (wm - w0) * np.sin(0.5 * np.pi * np.clip(t / tp, 0, 1))
    s = np.clip((t - tp) / (1 - tp), 0, 1)
    hi = wt + (wm - wt) * np.cos(0.5 * np.pi * s) ** 0.85
    return np.where(t <= tp, lo, hi)


def inner_radius(P, D, z):
    Ri, zc = D["Ri"], D["zc"]
    dz = np.minimum(z - zc, 0.0)
    sph = np.sqrt(np.maximum(Ri ** 2 - dz ** 2, 1.0))
    below = sph - 0.4 * (1 - smoothstep(zc - 8, zc, z))       # dips into the ball (cut later)
    s = np.clip((z - zc) / (P["top_z"] - zc), 0, 1)
    return below + P["flare"] * s ** 2


def outer_radius(P, D, z, t):
    Ri, zc = D["Ri"], D["zc"]
    thick = P["leaf_t"] + (P["leaf_t_tip"] - P["leaf_t"]) * t
    Ro = Ri + thick
    dz = np.minimum(z - zc, 0.0)
    sph = np.sqrt(np.maximum(Ro ** 2 - dz ** 2, 1.0))
    s = np.clip((z - zc) / (P["top_z"] - zc), 0, 1)
    shell = sph + P["flare"] * s ** 2
    foot = (D["R_collar"] - 3.0) - (z - D["z_top_flat"])        # 45 deg foot, narrows upward
    return np.maximum(shell, foot)


def vein_relief(P, s, z, W, z0, H):
    """s: arc-length coordinate across the leaf, z: height. Returns radial relief."""
    h, w, f = P["vein_h"], P["vein_w"], P["vein_flank"]

    def ridge(d, top):
        return np.clip(h - (np.abs(d) - top / 2) * f, 0, h)

    rel = np.zeros_like(s)
    # midrib: follows the leaf centre, from just above the foot to near the tip
    t = (z - z0) / H
    mid = ridge(s, w * 1.3) * smoothstep(0.10, 0.18, t) * (1 - smoothstep(0.86, 0.93, t))
    rel = np.maximum(rel, mid)
    # side veins: straight segments from the midrib going up and out
    for tk in np.linspace(0.20, 0.74, 6):
        za = z0 + tk * H
        for side in (-1, 1):
            Wk = float(leaf_width(P, np.array(tk + 0.12))) * 0.80
            a = np.array([0.0, za])
            b = np.array([side * Wk, za + 0.42 * Wk + 2.0])
            ab = b - a
            q = np.stack([s - a[0], z - a[1]], -1)
            u = np.clip((q @ ab) / (ab @ ab), 0, 1)
            d = np.hypot(s - (a[0] + u * ab[0]), z - (a[1] + u * ab[1]))
            fade = 1 - smoothstep(0.75, 1.0, u)
            rel = np.maximum(rel, ridge(d, w) * fade)
    return rel


def leaf_mesh(P, D, phi0):
    nu, nv = P["n_u"], P["n_v"]
    z0 = D["z_top_flat"] - 1.5                         # starts inside the collar
    z1 = P["top_z"]
    H = z1 - z0
    v = np.linspace(0, 1, nv)
    # finer near the tip
    z = z0 + H * (1 - (1 - v) ** 1.25)
    t = (z - z0) / H
    W = leaf_width(P, t)
    u = np.linspace(-1, 1, nu)
    S = u[None, :] * W[:, None]                         # arc length (nv, nu)
    Z = np.repeat(z[:, None], nu, 1)
    T = np.repeat(t[:, None], nu, 1)
    ri = inner_radius(P, D, Z)
    ro = outer_radius(P, D, Z, T) + vein_relief(P, S, Z, W[:, None], z0, H) * smoothstep(0.0, 0.25, 1 - np.abs(u))[None, :]
    rmid = 0.5 * (ri + ro)
    centre = phi0 + P["curl"] * smoothstep(0.5, 1.0, T) * (1 if phi0 < 1 else -1)
    TH = centre + S / rmid
    Vi = np.stack([ri * np.cos(TH), ri * np.sin(TH), Z], -1)
    Vo = np.stack([ro * np.cos(TH), ro * np.sin(TH), Z], -1)
    return thick_sheet(Vi, Vo)


def thick_sheet(Vi, Vo):
    """Closed solid between two (nv, nu) grids sharing their boundary topology."""
    nv, nu = Vi.shape[:2]
    V = np.concatenate([Vi.reshape(-1, 3), Vo.reshape(-1, 3)])
    off = nv * nu
    idx = np.arange(off).reshape(nv, nu)
    F = []

    def quads(a, b, c, d):        # a-b-c-d counter-clockwise seen from outside
        return np.concatenate([np.stack([a, b, c], -1).reshape(-1, 3),
                               np.stack([a, c, d], -1).reshape(-1, 3)])

    i00, i10, i01, i11 = idx[:-1, :-1], idx[:-1, 1:], idx[1:, :-1], idx[1:, 1:]
    F.append(quads(i00 + off, i10 + off, i11 + off, i01 + off))     # outer
    F.append(quads(i00, i01, i11, i10))                              # inner (reversed)
    # boundary walls
    b0 = idx[0, :]                                   # bottom edge (v=0)
    F.append(quads(b0[:-1], b0[1:], b0[1:] + off, b0[:-1] + off))
    bt = idx[-1, :]
    F.append(quads(bt[:-1] + off, bt[1:] + off, bt[1:], bt[:-1]))
    l = idx[:, 0]
    F.append(quads(l[:-1], l[:-1] + off, l[1:] + off, l[1:]))
    r = idx[:, -1]
    F.append(quads(r[:-1], r[1:], r[1:] + off, r[:-1] + off))
    F = np.concatenate(F)
    m = trimesh.Trimesh(V, F, process=False)
    if m.volume < 0:
        F = F[:, ::-1]
    return V, F


def to_manifold(V, F):
    m = m3d.Manifold(m3d.Mesh(vert_properties=V.astype(np.float32), tri_verts=F.astype(np.uint32)))
    if m.status() != m3d.Error.NoError:
        raise RuntimeError(f"mesh not manifold: {m.status()}")
    return m


def build(P):
    D = derived(P)
    model = body_manifold(P, D)
    for phi0 in (0.0, np.pi):
        model = model + to_manifold(*leaf_mesh(P, D, phi0))
    seat = m3d.Manifold.sphere(D["Ri"], 360).translate([0, 0, D["zc"]])
    model = model - seat
    out = model.to_mesh()
    mesh = trimesh.Trimesh(vertices=np.asarray(out.vert_properties)[:, :3],
                           faces=np.asarray(out.tri_verts), process=False)
    return mesh, D


def ball_mesh(P, D):
    """The air-freshener ball resting in the seat (preview only)."""
    s = trimesh.creation.icosphere(5, D["R_ball"])
    s.apply_translation([0, 0, D["z_ball_bot"] + D["R_ball"]])
    return s


# ---------------------------------------------------------------- checks
def overhang_report(mesh, bed_z=0.0):
    n = mesh.face_normals
    A = mesh.area_faces
    zc = mesh.triangles_center[:, 2]
    down = -n[:, 2]
    on_bed = zc < bed_z + 1e-3
    ang = np.degrees(np.arcsin(np.clip(down, 0, 1)))   # measured from vertical
    rep = {}
    for lim in (40, 45, 50, 60, 70):
        rep[f">{lim}deg_from_vertical_mm2"] = float(A[(ang > lim) & ~on_bed].sum())
    rep["max_overhang_deg_from_vertical"] = float(ang[~on_bed].max())
    rep["p99.9_overhang_deg"] = float(np.percentile(ang[~on_bed & (down > 0)], 99.9))
    return rep


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ball", type=float, default=88.0, help="ball diameter, mm")
    ap.add_argument("--cup", type=float, default=70.0, help="cup diameter (top), mm")
    ap.add_argument("--out", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "output"))
    ap.add_argument("--preview-ball", action="store_true", help="also write ball.stl for renders")
    a = ap.parse_args()
    P = default_params(a.ball, a.cup)
    os.makedirs(a.out, exist_ok=True)
    mesh, D = build(P)
    name = f"barg_osvejitel_ushlagich_shar{int(round(a.ball))}_stakan{int(round(a.cup))}"
    mesh.export(os.path.join(a.out, name + ".stl"))
    try:
        mesh.export(os.path.join(a.out, name + ".3mf"))
    except Exception as e:
        print("3mf export skipped:", e)
    if a.preview_ball:
        ball_mesh(P, D).export(os.path.join(a.out, "ball_preview.stl"))
    b = mesh.bounds
    print("bounds mm:", np.round(b, 2).tolist(), " size:", np.round(b[1] - b[0], 1).tolist())
    print("ball centre z:", round(D["z_ball_bot"] + D["R_ball"], 1), " seat top z:", D["z_top_flat"])
    print("triangles:", len(mesh.faces))
    print("watertight:", mesh.is_watertight, " winding consistent:", mesh.is_winding_consistent,
          " volume cm3:", round(mesh.volume / 1000, 1), " bodies:", len(mesh.split(only_watertight=False)))
    for k, v in overhang_report(mesh).items():
        print(f"  {k}: {v:.2f}")


if __name__ == "__main__":
    main()
