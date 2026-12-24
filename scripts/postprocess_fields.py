"""Pure-Python OpenFOAM ASCII field reader and 2D contour plotter (no ParaView required)."""
import os
import re
import sys
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.tri as mtri


def _read_list_block(filepath):
    with open(filepath, "r", encoding="utf-8") as f:
        txt = f.read()
    m = re.search(r"\n(\d+)\s*\(\s*\n", txt)
    n = int(m.group(1))
    end = txt.find("\n)", m.end())
    return n, txt[m.end():end]


def compute_cell_centres(poly_mesh_dir):
    n_pts, b = _read_list_block(os.path.join(poly_mesh_dir, "points"))
    pts = np.fromstring(b.replace("(", " ").replace(")", " "), sep=" ", count=3 * n_pts).reshape((n_pts, 3))
    n_f, b = _read_list_block(os.path.join(poly_mesh_dir, "faces"))
    b = re.sub(r"\d+\(", " ", b).replace(")", " ")
    faces = np.fromstring(b, sep=" ", dtype=np.int32, count=4 * n_f).reshape((n_f, 4))
    n_o, b = _read_list_block(os.path.join(poly_mesh_dir, "owner"))
    owner = np.fromstring(b, sep="\n", dtype=np.int32, count=n_o)
    n_n, b = _read_list_block(os.path.join(poly_mesh_dir, "neighbour"))
    neigh = np.fromstring(b, sep="\n", dtype=np.int32, count=n_n)

    fc = pts[faces].mean(axis=1)
    n_cells = int(owner.max()) + 1
    cc = np.zeros((n_cells, 3), dtype=np.float64)
    cnt = np.zeros(n_cells, dtype=np.int32)
    np.add.at(cc, owner, fc)
    np.add.at(cnt, owner, 1)
    np.add.at(cc, neigh, fc[:n_n])
    np.add.at(cnt, neigh, 1)
    return cc / cnt[:, None]


def read_internal_field(filepath, n_cells):
    with open(filepath, "r", encoding="utf-8") as f:
        txt = f.read()
    mu = re.search(r"internalField\s+uniform\s+([^\s;]+|\([^)]+\))\s*;", txt)
    if mu:
        s = mu.group(1).strip()
        if s.startswith("("):
            return np.tile(np.array([float(v) for v in s.strip("()").split()]), (n_cells, 1))
        return np.full(n_cells, float(s), dtype=np.float64)

    mn = re.search(r"internalField\s+nonuniform\s+List<(scalar|vector)>\s*(\d+)\s*\(", txt)
    em = re.search(r"\n\)[ \t\r\n]*;", txt[mn.end():])
    b = txt[mn.end():mn.end() + em.start()]
    nv = int(mn.group(2))
    if mn.group(1) == "scalar":
        return np.fromstring(b, sep="\n", count=nv)
    return np.fromstring(b.replace("(", " ").replace(")", " "), sep=" ", count=3 * nv).reshape((nv, 3))


def plot_case(case_dir, out_png="contours_preview.png"):
    times = sorted(
        (float(d), d) for d in os.listdir(case_dir)
        if os.path.isdir(os.path.join(case_dir, d)) and re.match(r"^\d+(\.\d+)?$", d) and float(d) > 0
    )
    if not times:
        raise FileNotFoundError(f"No converged time directory found inside {case_dir}")

    td = os.path.join(case_dir, times[-1][1])
    cc = compute_cell_centres(os.path.join(case_dir, "constant", "polyMesh"))
    n_cells = len(cc)
    T_c = read_internal_field(os.path.join(td, "T"), n_cells) - 273.15
    Yv_g = read_internal_field(os.path.join(td, "Yv"), n_cells) * 1000.0

    tri = mtri.Triangulation(cc[:, 0], cc[:, 1])
    tri.set_mask((cc[:, 0][tri.triangles].mean(1) > 1.052) & (cc[:, 1][tri.triangles].mean(1) > 3.002))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 4.2), dpi=300)
    c1 = ax1.tricontourf(tri, T_c, levels=22, cmap="RdYlBu_r")
    fig.colorbar(c1, ax=ax1, label="T (°C)")
    ax1.set_aspect("equal"); ax1.set_xlabel("x (m)"); ax1.set_ylabel("y (m)"); ax1.set_title("Air Temperature")

    c2 = ax2.tricontourf(tri, Yv_g, levels=22, cmap="YlGnBu")
    fig.colorbar(c2, ax=ax2, label="Yv (g/kg)")
    ax2.set_aspect("equal"); ax2.set_xlabel("x (m)"); ax2.set_title("Vapor Mass Fraction")

    fig.tight_layout()
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_png}")


if __name__ == "__main__":
    cdir = sys.argv[1] if len(sys.argv) > 1 else "case_template"
    plot_case(cdir)
