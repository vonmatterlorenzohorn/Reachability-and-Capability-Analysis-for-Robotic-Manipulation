"""Cross-section capability maps (style of Porges et al., Fig. 1) for the KUKA LBR iiwa 7 R800 and the UR5.

Forward-kinematics sampling: random joint angles, TCP pose binned into (radius, height) voxels and
d_a x d_r orientation bins; R_i = share of bins hit. Joint 1 is vertical, so the workspace is symmetric
about it and every sample is turned into the x-z plane.
Arm and 100 mm probe only: no tables, no tank, no self-collision. Joint ranges: iiwa as in its data
sheet, UR5 +/-360 deg (= unlimited, as in the UR5 scan script).

    python3 workspace_capability_map.py --robot iiwa        # or ur5
    python3 workspace_capability_map.py --robot ur5 --voxel 0.025 --samples 300 --smooth --dpi 900
"""
import argparse
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize

PROBE = 0.100
DA, DR = 50, 10


def mix(R, a, b, c, s):
    A, B = R[:, :, a].copy(), R[:, :, b].copy()
    R[:, :, a] = A * c + B * s
    R[:, :, b] = B * c - A * s


def fk_iiwa(q):
    axes = "zyzYzyz"
    link = [0.340, 0.0, 0.400, 0.0, 0.400, 0.0, 0.0]
    R = np.tile(np.eye(3, dtype=np.float32), (len(q), 1, 1))
    p = np.zeros((len(q), 3), np.float32)
    for j, ax in enumerate(axes):
        c, s = np.cos(q[:, j])[:, None], np.sin(q[:, j])[:, None]
        if ax == "Y":
            s = -s
        mix(R, *((0, 1) if ax == "z" else (2, 0)), c, s)
        p += R[:, :, 2] * link[j]
    p += R[:, :, 2] * (0.126 + PROBE)
    return p, R


UR5_D = [0.089159, 0, 0, 0.10915, 0.09465, 0.0823]
UR5_A = [0, -0.425, -0.39225, 0, 0, 0]
UR5_ALPHA = [np.pi / 2, 0, 0, np.pi / 2, -np.pi / 2, 0]


def fk_ur5(q, probe=PROBE):
    R = np.tile(np.eye(3, dtype=np.float32), (len(q), 1, 1))
    p = np.zeros((len(q), 3), np.float32)
    for j in range(6):
        c, s = np.cos(q[:, j])[:, None], np.sin(q[:, j])[:, None]
        p += R[:, :, 2] * UR5_D[j]
        mix(R, 0, 1, c, s)
        p += R[:, :, 0] * UR5_A[j]
        mix(R, 1, 2, np.cos(UR5_ALPHA[j]), np.sin(UR5_ALPHA[j]))
    p += R[:, :, 2] * probe
    return p, R


ROBOTS = {
    "iiwa": dict(fk=fk_iiwa, lim=np.radians([170, 120, 170, 120, 170, 120, 175]), joint1_free=False,
                 xmax=1.05, zmin=-0.70, zmax=1.40, base_h=0.34, title="KUKA LBR iiwa 7 R800"),
    "ur5": dict(fk=fk_ur5, lim=np.full(6, np.pi), joint1_free=True,
                xmax=1.15, zmin=-1.10, zmax=1.30, base_h=0.089, title="UR5"),
}

_k = np.arange(DA) + 0.5
_z = 1 - 2 * _k / DA
_ph = _k * np.pi * (3 - np.sqrt(5))
DIRS = np.stack([np.sqrt(1 - _z**2) * np.cos(_ph), np.sqrt(1 - _z**2) * np.sin(_ph), _z], 1).astype(np.float32)
_ref = np.where(np.abs(DIRS[:, 2:3]) < 0.9, [0, 0, 1], [1, 0, 0]).astype(np.float32)
E1 = np.cross(_ref, DIRS)
E1 /= np.linalg.norm(E1, axis=1)[:, None]
E2 = np.cross(DIRS, E1)


def add(hit, q, rb, vox):
    nz, nx = hit.shape[:2]
    p, R = rb["fk"](q)
    az = np.arctan2(p[:, 1], p[:, 0])
    rad = np.hypot(p[:, 0], p[:, 1])
    for plane, side in ((0.0, 1), (np.pi, -1)):
        turn = np.angle(np.exp(1j * (plane - az))).astype(np.float32)
        ok = np.ones(len(q), bool) if rb["joint1_free"] else np.abs(q[:, 0] + turn) <= rb["lim"][0]
        c, s = np.cos(turn[ok])[:, None], np.sin(turn[ok])[:, None]

        def rot(v):
            return np.concatenate([c * v[:, :1] - s * v[:, 1:2], s * v[:, :1] + c * v[:, 1:2], v[:, 2:]], 1)

        d, x = rot(R[ok, :, 2]), rot(R[ok, :, 0])
        ix = np.floor((side * rad[ok] + rb["xmax"]) / vox).astype(int)
        iz = np.floor((p[ok, 2] - rb["zmin"]) / vox).astype(int)
        ia = np.argmax(d @ DIRS.T, 1)
        roll = np.arctan2((x * E2[ia]).sum(1), (x * E1[ia]).sum(1))
        ir = np.floor((roll + np.pi) / (2 * np.pi) * DR).astype(int) % DR
        m = (ix >= 0) & (ix < nx) & (iz >= 0) & (iz < nz)
        hit[iz[m], ix[m], ia[m], ir[m]] = True


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--robot", choices=sorted(ROBOTS), default="iiwa")
    ap.add_argument("--samples", type=int, default=60, help="millions of random joint configurations")
    ap.add_argument("--voxel", type=float, default=0.05, help="voxel edge in m; halving it needs about 4x the samples")
    ap.add_argument("--smooth", action="store_true", help="draw interpolated colour bands instead of voxel squares")
    ap.add_argument("--dpi", type=int, default=300)
    ap.add_argument("--outdir", default=str(Path(__file__).resolve().parent.parent / "figures"),
                    help="folder for the figures (default: figures/ next to tools/)")
    ap.add_argument("--name", default=None, help="file name without extension (default capability_section_<robot>)")
    args = ap.parse_args()

    rb, vox = ROBOTS[args.robot], args.voxel
    nx, nz = int(round(2 * rb["xmax"] / vox)), int(round((rb["zmax"] - rb["zmin"]) / vox))
    rng = np.random.default_rng(1)
    hit = np.zeros((nz, nx, DA, DR), bool)
    nj = len(rb["lim"])
    for i in range(args.samples * 4):
        add(hit, (rng.uniform(-1, 1, (250000, nj)) * rb["lim"]).astype(np.float32), rb, vox)
        if (i + 1) % 40 == 0:
            r = hit.mean((2, 3))
            print(f"{(i+1)//4} M samples: mean R_i of reached voxels {100*r[r>0].mean():.2f} %, max {100*r.max():.1f} %", flush=True)
    ri = 100 * hit.mean((2, 3))
    reached = hit.any((2, 3))
    if reached[0].any() or reached[-1].any() or reached[:, 0].any() or reached[:, -1].any():
        print("WARNING: reached voxels touch the edge of the plotted area; widen xmax/zmin/zmax in ROBOTS.")

    cmap = LinearSegmentedColormap.from_list("rb", ["#ff0000", "#ffff00", "#00ff00", "#00ffff", "#0000ff"])
    plt.rcParams.update({"font.family": "serif", "font.size": 7})
    fig, ax = plt.subplots(figsize=(3.5, 3.5))
    norm = Normalize(0, np.ceil(ri.max() / 10) * 10)
    data = np.ma.masked_equal(ri, 0)
    if args.smooth:
        xc = -rb["xmax"] + (np.arange(nx) + 0.5) * vox
        zc = rb["zmin"] + (np.arange(nz) + 0.5) * vox
        im = ax.contourf(xc, zc, data, levels=np.linspace(0, norm.vmax, 201), cmap=cmap, norm=norm)
        im.set_edgecolor("face")
    else:
        im = ax.imshow(data, origin="lower", extent=[-rb["xmax"], rb["xmax"], rb["zmin"], rb["zmax"]],
                       cmap=cmap, norm=norm, interpolation="nearest")
    ax.set_xlim(-rb["xmax"], rb["xmax"])
    ax.set_ylim(rb["zmin"], rb["zmax"])
    ax.set_aspect("equal")
    ax.plot([0, 0], [0, rb["base_h"]], color="black", lw=2)
    ax.plot(0, 0, "ks", ms=4)
    ax.set_xlabel("x (m)")
    ax.set_ylabel("z above robot base (m)")
    fig.colorbar(im, ax=ax, orientation="horizontal", label="Reachability index $R_i$ (%)",
                 ticks=range(0, int(norm.vmax) + 1, 20), shrink=0.9, aspect=30, pad=0.17)

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    name = args.name or f"capability_section_{args.robot}"
    for ext in ("pdf", "png"):
        fig.savefig(out / f"{name}.{ext}", dpi=args.dpi, bbox_inches="tight")
        print("saved", out / f"{name}.{ext}")
    print(f"SUMMARY {args.robot}: voxel {vox*100:.1f} cm, {args.samples} M samples, {DA*DR} orientations per voxel, "
          f"{int(reached.sum())} voxels reached, mean R_i {ri[reached].mean():.1f} %, max {ri.max():.1f} %")


if __name__ == "__main__":
    main()
