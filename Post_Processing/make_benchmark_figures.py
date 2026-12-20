# Benchmark figures for the TBSBIEM paper: station histories and rupture-front contours,
# TBSBIEM (version 12) against the MDSBI reference data of the repository.
# Usage: python3 make_benchmark_figures.py <figure_data dir> <Post_Processing dir> <output dir>
import sys, os, glob
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.interpolate import RegularGridInterpolator

DATA, REFD, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"font.family": "serif", "font.size": 8, "mathtext.fontset": "cm",
                     "axes.linewidth": 0.5, "pdf.fonttype": 42, "lines.linewidth": 0.8,
                     "xtick.major.width": 0.5, "ytick.major.width": 0.5})
C_REF, C_FINE, C_COARSE = "black", "#c1272d", "#3b7dd8"

# problem -> (fine run, coarse run, labels, reference station files in station order)
P = {
 "TPV3": dict(fine="tpv3_dx050", coarse="tpv3_dx100", lf="50 m", lc="100 m", two_sided=False,
              ref=["faultst000dp-045.txt", "faultst075dp000.txt"]),
 "TPV5": dict(fine="tpv5_dx050", coarse="tpv5_dx100", lf="50 m", lc="100 m", two_sided=False,
              ref=["faultst-120dp000.txt", "faultst-120dp075.txt", "faultst-075dp000.txt", "faultst-075dp075.txt",
                   "faultst-045dp000.txt", "faultst-045dp075.txt", "faultst000dp000.txt", "faultst000dp075.txt",
                   "faultst000dp030.txt", "faultst000dp120.txt", "faultst045dp000.txt", "faultst045dp075.txt",
                   "faultst075dp000.txt", "faultst075dp075.txt", "faultst120dp000.txt", "faultst120dp075.txt"]),
 "TPV6": dict(fine="tpv6_dx050", coarse="tpv6_dx100", lf="50 m", lc="100 m", two_sided=True,
              ref=["Station_%02d_interface_dunham.txt" % k for k in range(1, 6)]),
 "TPV7": dict(fine="tpv7_dx075", coarse="tpv7_dx150", lf="75 m", lc="150 m", two_sided=True,
              ref=["Station_%02d_interface_dunham.txt" % k for k in range(1, 6)]),
}

def load_ours(run, pb, k, flip3):
    a = np.loadtxt(os.path.join(DATA, run, "%s_Station%02d.dat" % (pb, k)))
    d = dict(t=a[:, 0], s1=a[:, 1], v1=a[:, 2], t1=a[:, 3], s3=a[:, 4], v3=a[:, 5], t3=a[:, 6],
             s2=a[:, 7], v2=a[:, 8], t2=a[:, 9])
    if flip3:                       # sign convention of the repository's plotting script for TPV6 and TPV7
        for q in ("s3", "v3", "t3"): d[q] = -d[q]
    return d

def load_ref(pb, fname, two_sided):
    rows = []
    with open(os.path.join(REFD, pb + "_Benchmark_Data_dunham", fname), newline="\n") as f:   # some files carry \r inside a line
        for line in f:
            p = line.split()
            try: rows.append([float(x) for x in p])
            except ValueError: continue
    n = max(len(r) for r in rows); a = np.array([r for r in rows if len(r) == n])
    if not two_sided:
        return dict(t=a[:, 0], s1=a[:, 1], v1=a[:, 2], t1=a[:, 3], s3=a[:, 4], v3=a[:, 5], t3=a[:, 6])
    return dict(t=a[:, 0], s1=a[:, 1]-a[:, 11], v1=a[:, 2]-a[:, 12], t1=0.5*(a[:, 3]+a[:, 13]),
                s3=a[:, 4]-a[:, 14], v3=a[:, 5]-a[:, 15], t3=0.5*(a[:, 6]+a[:, 16]),
                s2=a[:, 7]-a[:, 17], v2=a[:, 8]-a[:, 18], t2=0.5*(a[:, 9]+a[:, 19]))

LAB = {"s1": r"$\delta_1$ (m)", "v1": r"$\dot\delta_1$ (m/s)", "t1": r"$\tau_1$ (MPa)",
       "s3": r"$\delta_3$ (m)", "v3": r"$\dot\delta_3$ (m/s)", "t3": r"$\tau_3$ (MPa)",
       "s2": r"$\delta_2$ (m)", "v2": r"$\dot\delta_2$ (m/s)", "t2": r"$\tau_2$ (MPa)"}

def station_figure(pb, k):
    c = P[pb]; two = c["two_sided"]
    ref = load_ref(pb, c["ref"][k-1], two)
    fine = load_ours(c["fine"], pb, k, two); coarse = load_ours(c["coarse"], pb, k, two)
    keys = ["s1", "v1", "t1", "s3", "v3", "t3"] + (["s2", "v2", "t2"] if two else [])
    nr = len(keys)//3
    fig, axs = plt.subplots(nr, 3, figsize=(6.6, 1.75*nr + 0.35), sharex=True)
    for ax, q in zip(axs.ravel(), keys):
        ax.plot(coarse["t"], coarse[q], color=C_COARSE, lw=0.6, label="TBSBIEM, " + c["lc"])
        ax.plot(fine["t"], fine[q], color=C_FINE, lw=0.8, label="TBSBIEM, " + c["lf"])
        ax.plot(ref["t"], ref[q], color=C_REF, lw=0.6, ls=(0, (4, 2)), label="MDSBI")
        ax.set_ylabel(LAB[q], labelpad=2); ax.set_xlim(0, 12); ax.set_xticks([0, 2, 4, 6, 8, 10, 12])
        ax.tick_params(length=2.5)
        lo = min(np.min(ref[q]), np.min(fine[q])); hi = max(np.max(ref[q]), np.max(fine[q]))
        if hi - lo < 1e-6: ax.set_ylim(lo - 0.03, hi + 0.03)        # a component that stays zero
    for ax in axs[-1]: ax.set_xlabel("t (s)")
    axs.ravel()[0].legend(frameon=False, fontsize=6.5, loc="upper left", handlelength=2.2)
    fig.suptitle("%s, station %02d" % (pb, k), fontsize=9, y=0.995)
    fig.tight_layout(pad=0.4, w_pad=0.8, h_pad=0.5, rect=(0, 0, 1, 0.975))
    fig.savefig(os.path.join(OUT, "%s_Station_%02d.pdf" % (pb, k)))
    fig.savefig(os.path.join(OUT, "%s_Station_%02d.png" % (pb, k)), dpi=150)
    plt.close(fig)
    return ref, fine, coarse

def metrics(d):
    v = np.hypot(d["v1"], d["v3"]); i = np.argmax(v > 0.1)
    tarr = d["t"][i] if v[i] > 0.1 else np.nan
    return tarr, v.max(), np.hypot(d["s1"], d["s3"])[-1]

def load_fields(run, pb):
    a = np.loadtxt(os.path.join(DATA, run, pb + "_Fields_thin.dat"))
    x = np.unique(a[:, 0]); z = np.unique(a[:, 1])
    T = np.full((x.size, z.size), np.nan)
    ix = np.searchsorted(x, a[:, 0]); iz = np.searchsorted(z, a[:, 1]); T[ix, iz] = a[:, 2]
    T[T < 0] = np.nan
    return x, z, T

def ref_contours(pb):
    """MDSBI rupture fronts. TPV5: rupture-time field (x, depth, t in m, m, s). TPV6, TPV7: contour lines."""
    path = os.path.join(REFD, pb + "_Benchmark_Data_dunham", "Contour_Plot_Data", "Contour.dat")
    if not os.path.exists(path): return None
    field, lines, cur = [], {}, None
    with open(path) as f:
        for line in f:
            p = line.split()
            if len(p) == 2 and p[0] == "Contour": cur = round(float(p[1]), 3); lines[cur] = []; continue
            try: v = [float(x) for x in p]
            except ValueError: continue
            if len(v) == 3: field.append(v)
            elif len(v) == 2 and cur is not None: lines[cur].append(v)
    if field: return ("field", np.array(field))
    return ("lines", {k: np.array(v) for k, v in lines.items() if v})

def contour_figure(pb):
    c = P[pb]; levels = [1, 2, 3, 4, 5, 6]
    x, z, T = load_fields(c["fine"], pb); xc, zc, Tc = load_fields(c["coarse"], pb)
    half = pb != "TPV3"
    fig, ax = plt.subplots(figsize=(5.0, 2.9))
    ax.contour(xc, zc, Tc.T, levels=levels, colors=C_COARSE, linewidths=0.6, zorder=2)
    cs = ax.contour(x, z, T.T, levels=levels, colors=C_FINE, linewidths=0.9, zorder=3)
    rc = ref_contours(pb); out = {}
    if rc is not None and rc[0] == "field":
        a = rc[1]; xr = np.unique(a[:, 0])/1000.0; zr = -np.unique(a[:, 1])[::-1]/1000.0
        Tr = np.full((xr.size, zr.size), np.nan)
        ixr = np.searchsorted(xr, a[:, 0]/1000.0); izr = np.searchsorted(zr, -a[:, 1]/1000.0); Tr[ixr, izr] = a[:, 2]
        ax.contour(xr, zr, Tr.T, levels=levels, colors=C_REF, linewidths=0.6, linestyles=[(0, (4, 2))], zorder=4)
        # root-mean-square difference of rupture time from MDSBI over its grid points
        for name, (xx, zz, TT) in (("fine", (x, z, T)), ("coarse", (xc, zc, Tc))):
            f = RegularGridInterpolator((xx, zz), TT, bounds_error=False, fill_value=np.nan)
            ours = f(np.column_stack([a[:, 0]/1000.0, -a[:, 1]/1000.0]))
            m = np.isfinite(ours) & (a[:, 2] > 0)
            d = ours[m] - a[m, 2]
            out[name] = (np.sqrt(np.mean(d**2)), 100*np.sqrt(np.mean(d**2))/np.mean(a[m, 2]), np.mean(d), np.max(np.abs(d)), int(m.sum()))
    elif rc is not None:
        for lev in levels:
            if float(lev) in rc[1]:
                q = rc[1][float(lev)]; ax.plot(q[:, 0]/1000.0, -q[:, 1]/1000.0, ".", color=C_REF, ms=2.2, mew=0, zorder=1)
    ax.clabel(cs, fmt="%d s", fontsize=6, inline=True, inline_spacing=2)
    z0 = -7.5 if half else 0.0
    ax.add_patch(plt.Rectangle((-1.5, z0 - 1.5), 3.0, 3.0, fill=False, ls=":", lw=0.7, ec="0.3"))
    ax.set_xlim(-15, 15); ax.set_ylim((-15, 0) if half else (-7.5, 7.5)); ax.set_aspect("equal")
    ax.set_xlabel(r"position $x_1$ (km)"); ax.set_ylabel(r"position $x_3$ (km)"); ax.tick_params(length=2.5)
    h = [plt.Line2D([], [], color=C_FINE, lw=0.9, label="TBSBIEM, " + c["lf"]),
         plt.Line2D([], [], color=C_COARSE, lw=0.6, label="TBSBIEM, " + c["lc"])]
    if rc is not None: h.append(plt.Line2D([], [], color=C_REF, lw=0.6, ls=(0, (4, 2)) if rc[0] == "field" else ":", label="MDSBI"))
    ax.legend(handles=h, frameon=False, fontsize=6.5, ncol=3, loc="lower center", bbox_to_anchor=(0.5, 1.0))
    fig.tight_layout(pad=0.4)
    fig.savefig(os.path.join(OUT, pb + "_Contour_Plot.pdf")); fig.savefig(os.path.join(OUT, pb + "_Contour_Plot.png"), dpi=150)
    plt.close(fig)
    return out

rep = open(os.path.join(OUT, "benchmark_metrics.txt"), "w")
def say(s=""):
    print(s); rep.write(s + "\n")

for pb in ("TPV3", "TPV5", "TPV6", "TPV7"):
    c = P[pb]
    say("=== %s: TBSBIEM %s (and %s) against MDSBI ===" % (pb, c["lf"], c["lc"]))
    say("station   arrival time (s): MDSBI, fine, coarse   peak slip rate (m/s): MDSBI, fine, coarse   final slip (m): MDSBI, fine, coarse")
    for k in range(1, len(c["ref"]) + 1):
        ref, fine, coarse = station_figure(pb, k)
        r, f, co = metrics(ref), metrics(fine), metrics(coarse)
        say("  %02d      %7.3f %7.3f %7.3f              %7.3f %7.3f %7.3f                 %7.3f %7.3f %7.3f"
            % (k, r[0], f[0], co[0], r[1], f[1], co[1], r[2], f[2], co[2]))
    o = contour_figure(pb)
    for name in ("fine", "coarse"):
        if name in o:
            say("  rupture time over the fault against MDSBI, %s grid: rms %.4f s (%.2f%% of the MDSBI mean), mean difference %+.4f s, largest %.3f s, %d points"
                % ((name,) + o[name]))
    say()
rep.close()
