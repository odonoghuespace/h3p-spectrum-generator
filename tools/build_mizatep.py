"""Filter the ExoMol MiZATeP H3+ line list to lines that matter at 0.5-10 um, 100-5000 K.

Usage: python -I build_mizatep.py <exomol_dir> <h3ppy_line_list> <out_npz>
A line is kept if, at any temperature in the grid, its emitted intensity is at least
REL x the strongest line at that temperature (strongest taken from all lines seen).
"""
import bz2, sys, time
import numpy as np
import pandas as pd

exo, h3ppy_list, out = sys.argv[1:4]
C2 = 1.4387769  # cm K
T_GRID = np.array([150., 300., 600., 1000., 1500., 2000., 3000., 4000., 5000.])
NU_LO, NU_HI = 1000.0, 20000.0  # 10 um .. 0.5 um
KEEP_REL = 1e-5  # matches the log-plot floor (1e-5 of the peak)

states = pd.read_csv(f"{exo}/1H3_p__MiZATeP.states.bz2", sep=r"\s+", header=None,
                     usecols=[0, 1, 2, 3, 10, 11, 12], names=["i", "E", "g", "J", "v1", "v2", "l2"])
n = int(states.i.max()) + 1
E = np.full(n, np.nan); g = np.zeros(n); J = np.zeros(n, int)
v1 = np.full(n, -1); v2 = np.full(n, -1); l2 = np.full(n, -1)
E[states.i] = states.E; g[states.i] = states.g; J[states.i] = states.J
v1[states.i] = states.v1; v2[states.i] = states.v2; l2[states.i] = states.l2

pf = np.loadtxt(f"{exo}/1H3_p__MiZATeP.pf")
Q = np.interp(T_GRID, pf[:, 0], pf[:, 1])

# Emitted power per molecule ~ g * nu * A * exp(-c2 E'/T) / Q (constants dropped).
def strength(gu, nu, A, Eu):
    return gu[:, None] * nu[:, None] * A[:, None] * np.exp(-C2 * Eu[:, None] / T_GRID[None, :]) / Q[None, :]

# Seed the per-temperature peak with the h3ppy subset (it holds the strongest lines),
# so early chunks are not judged against a tiny running maximum.
ref = np.loadtxt(h3ppy_list, skiprows=1)
peak = strength(ref[:, 4] * (2 * ref[:, 0] + 1), ref[:, 2], ref[:, 3], ref[:, 1]).max(axis=0)
keep = []
t0 = time.time(); total = 0
reader = pd.read_csv(f"{exo}/1H3_p__MiZATeP.trans.bz2", sep=r"\s+", header=None, names=["u", "l", "A"],
                     dtype={"u": np.int64, "l": np.int64, "A": np.float64}, chunksize=10_000_000, engine="c")
for chunk in reader:
    u = chunk.u.to_numpy(); lo = chunk.l.to_numpy(); A = chunk.A.to_numpy()
    total += len(u)
    nu = E[u] - E[lo]
    m = (nu >= NU_LO) & (nu <= NU_HI) & (g[u] > 0)
    u, lo, A, nu = u[m], lo[m], A[m], nu[m]
    if not len(u):
        continue
    S = strength(g[u], nu, A, E[u])
    peak = np.maximum(peak, S.max(axis=0))
    rel = (S / peak[None, :]).max(axis=1)
    k = rel >= KEEP_REL
    keep.append(np.stack([u[k], lo[k], A[k], nu[k]], axis=1))
    print(f"{total/1e6:.0f}M transitions read, {sum(len(x) for x in keep)} candidates, {time.time()-t0:.0f}s", flush=True)

cand = np.concatenate(keep)
u = cand[:, 0].astype(int); lo = cand[:, 1].astype(int); A = cand[:, 2]; nu = cand[:, 3]
S = strength(g[u], nu, A, E[u])
rel = (S / peak[None, :]).max(axis=1)
np.savez_compressed(out, u=u, l=lo, A=A, nu=nu, rel=rel, Eu=E[u], El=E[lo], g=g[u], J=J[u], Jl=J[lo],
                    v1u=v1[u], v2u=v2[u], l2u=l2[u], v1l=v1[lo], v2l=v2[lo], l2l=l2[lo], peak=peak, T=T_GRID)
for cut in (1e-5, 3e-5, 1e-4, 3e-4, 1e-3):
    print(f"rel >= {cut:g}: {(rel >= cut).sum()} lines")
print("done", total, "transitions", f"{time.time()-t0:.0f}s")
