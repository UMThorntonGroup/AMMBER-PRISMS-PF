"""
Measure solute trapping in runs of the antitrapping-1d example.

For each output, finds the front (eta_FCC = 0.5) and the chemical potential of the
liquid extrapolated to it (a quadratic through mu over 1.5-4.5 l_int ahead of the front),
and from that the solid composition local equilibrium would give,
c_s(mu_ext) = c_ref + (mu_ext - B) / A. The solid diffuses negligibly, so the
composition at that position in the last output is what the solid actually took.
The trapping error is

    E = (c_frozen - c_s(mu_ext)) / (c_L(mu_ext) - c_s(mu_ext)),

0 for local equilibrium, 1 for complete trapping. It is reported against the
interface Peclet number V l_int / D_L. Also reports the change of total Cu.

Usage: python analyze.py RUN_DIR [RUN_DIR ...] [--plot out.png]
(each RUN_DIR holds system.json, parameters.prm and solutions/*.vtu)
"""

import argparse
import base64
import json
import re
import zlib
from pathlib import Path

import numpy as np


# ---------------------------------------------------------------------------- VTU reading

def _decode(text, dtype):
    """deal.II's zlib-compressed binary DataArray: base64 header, then base64 blocks."""
    text = "".join(text.split())
    first = base64.b64decode(text[:8])           # 6 bytes: enough for the block count
    n_blocks = int(np.frombuffer(first[:4], np.uint32)[0])
    header_len = 4 * (3 + n_blocks)
    header_chars = 4 * ((header_len + 2) // 3)
    header = np.frombuffer(base64.b64decode(text[:header_chars])[:header_len], np.uint32)
    data = base64.b64decode(text[header_chars:])
    out, pos = [], 0
    for size in header[3:]:
        out.append(zlib.decompress(data[pos:pos + size]))
        pos += size
    return np.frombuffer(b"".join(out), dtype)


def read_vtu(path):
    """Points and point data of every piece (one per MPI rank), concatenated."""
    text = Path(path).read_text()
    time = float(re.search(r'Name="TIME"[^>]*>\s*([^<\s]+)', text).group(1))
    points, fields = [], {}
    for piece in re.findall(r"<Piece.*?</Piece>", text, re.S):
        pts = re.search(r"<Points>\s*<DataArray[^>]*>(.*?)</DataArray>", piece, re.S).group(1)
        points.append(_decode(pts, np.float32).reshape(-1, 3))
        point_data = re.search(r"<PointData[^>]*>(.*?)</PointData>", piece, re.S).group(1)
        for name, body in re.findall(r'<DataArray[^>]*Name="([^"]+)"[^>]*>(.*?)</DataArray>', point_data, re.S):
            fields.setdefault(name, []).append(_decode(body, np.float32))
    return time, np.vstack(points), {k: np.concatenate(v) for k, v in fields.items()}


def profile(path, axis=1):
    """Fields averaged over the strip's width, as functions of the growth coordinate."""
    time, points, fields = read_vtu(path)
    y = np.round(points[:, axis], 6)
    ys, inverse = np.unique(y, return_inverse=True)
    counts = np.bincount(inverse)
    return time, ys, {k: np.bincount(inverse, v) / counts for k, v in fields.items()}


# ---------------------------------------------------------------------------- analysis

def phase_params(system, name, T):
    """Nondimensional A, B, c_ref of a binary phase at T (as the C++ code scales them)."""
    p = system["phases"][name]
    energy = system["dimensions"]["energy_density_scale"]
    scale = energy * (system["Vm"] if system["convert_fractional_to_volumetric_energy"] else 1.0)
    A = (p["A"][0][0] + p["A1"][0][0] * T) / scale
    B = (p["B"][0] + p["B1"][0] * T) / scale
    return A, B, p["c_ref"][0] + p["c_ref_1"][0] * T


def crossing(y, f, level=0.5):
    """Position where f (decreasing in y) crosses level."""
    i = np.nonzero((f[:-1] >= level) & (f[1:] < level))[0]
    if len(i) == 0:
        return None
    i = i[0]
    return y[i] + (f[i] - level) / (f[i] - f[i + 1]) * (y[i + 1] - y[i])


def analyze(run):
    run = Path(run)
    system = json.loads((run / "system.json").read_text())
    prm = (run / "parameters.prm").read_text()
    T = float(re.search(r"temperature\s*=\s*([0-9.eE+-]+)", prm).group(1))
    length = system["dimensions"]["length_scale"]
    time_scale = system["dimensions"]["time_scale"]
    l_int = system["l_int"] / length
    D_liquid = system["phases"]["LIQUID"]["D"][0][0] / (length**2 / time_scale)
    A_s, B_s, r_s = phase_params(system, "FCC_A1_0", T)
    A_l, B_l, r_l = phase_params(system, "LIQUID", T)

    files = sorted((run / "solutions").glob("*.vtu"), key=lambda p: int(re.findall(r"\d+", p.stem)[-1]))
    rows, total_cu = [], []
    for path in files:
        t, y, f = profile(path)
        total_cu.append(np.trapezoid(f["c_CU"], y))
        front = crossing(y, f["eta_FCC_A1_0_0"])
        if front is None:
            continue
        ahead = (y > front + 1.5 * l_int) & (y < front + 4.5 * l_int)
        # The liquid's mu decays over D/V = l_int / Pe, a few l_int here: a line
        # through it misses the value at the front by O(Pe), a quadratic by O(Pe^2)
        mu_ext = np.polyval(np.polyfit(y[ahead], f["mu_CU"][ahead], 2), front)
        rows.append((t, front, mu_ext))
    t, front, mu_ext = map(np.array, zip(*rows))

    _, y_last, f_last = profile(files[-1])
    c_frozen = np.interp(front, y_last, f_last["c_CU"])
    c_s = r_s + (mu_ext - B_s) / A_s
    c_l = r_l + (mu_ext - B_l) / A_l
    error = (c_frozen - c_s) / (c_l - c_s)
    velocity = np.gradient(front, t)
    peclet = velocity * l_int / D_liquid
    # Keep positions passed after the initial transient and well behind the final front
    keep = (front > front[0] + 2.0 * l_int) & (front < front[-1] - 2.0 * l_int)
    return {
        "name": run.name, "l_int_nm": system["l_int"] * 1e9, "antitrapping": "antitrapping" in system,
        "peclet": peclet[keep], "error": error[keep],
        "cu_change": (total_cu[-1] - total_cu[0]) / total_cu[0],
        "travel_nm": (front[-1] - front[0]) * length * 1e9,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("runs", nargs="+")
    parser.add_argument("--plot")
    args = parser.parse_args()
    results = [analyze(run) for run in args.runs]
    for r in results:
        pe, e = r["peclet"], r["error"]
        print(f"{r['name']}: l_int {r['l_int_nm']:.0f} nm, anti-trapping {'on ' if r['antitrapping'] else 'off'}, "
              f"front moved {r['travel_nm']:.0f} nm, Pe {pe.min():.3f}-{pe.max():.3f}, "
              f"E {e.min():+.4f} to {e.max():+.4f} (E/Pe {np.median(e / pe):+.3f}), "
              f"total Cu {r['cu_change']:+.2e}")
    if args.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(6.4, 4.2), layout="constrained")
        styles = {(25, True): ("#0072B2", "-"), (25, False): ("#0072B2", "--"),
                  (50, True): ("#E69F00", "-"), (50, False): ("#E69F00", "--")}
        for r in results:
            color, ls = styles.get((round(r["l_int_nm"]), r["antitrapping"]), ("#555555", "-"))
            label = f"l_int = {r['l_int_nm']:.0f} nm, anti-trapping {'on' if r['antitrapping'] else 'off'}"
            ax.plot(r["peclet"], r["error"], ls, color=color, lw=1.6, label=label)
        ax.axhline(0.0, color="#1f1f1f", lw=0.8)
        ax.set_xlabel(r"interface Péclet number $V\,l_\mathrm{int}/D_L$")
        ax.set_ylabel("trapping error E")
        ax.set_title("Al-Cu FCC growth at 815 K: solute trapped by the diffuse interface", fontsize=10)
        ax.grid(color="#e6e6e6", lw=0.6)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.legend(frameon=False, fontsize=8.5)
        fig.savefig(args.plot, dpi=160)
        print("Saved", args.plot)


if __name__ == "__main__":
    main()
