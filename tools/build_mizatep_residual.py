"""Split the ExoMol MiZATeP H3+ list into strong lines plus a binned 'weak-line' background.

Usage: python -I build_mizatep_residual.py <exomol_dir> <candidates.npz> <n_strong> <out.npz>

- Strong lines: the n_strong lines with the highest peak-relative strength (from the candidates
  file made by build_mizatep.py) are kept individually.
- Background: every other transition between 0.5 and 10 um is summed, per temperature on a
  grid, into log-spaced wavelength bins (R_BIN). Stored as emitted power per molecule per bin
  (W sr^-1), using the same line-intensity formula as h3ppy and the ExoMol partition function.
"""
import sys, time
import numpy as np
import pandas as pd

exo, cand_path, n_strong, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
h, c, k = 6.62607015e-34, 299792458.0, 1.380649e-23
hc100 = h * c * 100.0
C2 = hc100 / k
NU_LO, NU_HI = 1000.0, 20000.0
R_BIN = 2000
T_GRID = np.geomspace(100.0, 5000.0, 40)
edges = 0.5 * (1 + 1 / R_BIN) ** np.arange(0, int(np.log(20) / np.log(1 + 1 / R_BIN)) + 2)
edges = edges[edges <= 10.0 * (1 + 1 / R_BIN)]
nbin = len(edges) - 1

states = pd.read_csv(f"{exo}/1H3_p__MiZATeP.states.bz2", sep=r"\s+", header=None, usecols=[0, 1, 2], names=["i", "E", "g"])
n = int(states.i.max()) + 1
E = np.full(n, np.nan); g = np.zeros(n)
E[states.i] = states.E; g[states.i] = states.g
pf = np.loadtxt(f"{exo}/1H3_p__MiZATeP.pf")
Q = np.interp(T_GRID, pf[:, 0], pf[:, 1])

cand = np.load(cand_path)
order = np.argsort(-cand["rel"])[:n_strong]
strong_u, strong_l = cand["u"][order], cand["l"][order]
rel_cut = cand["rel"][order].min()
strong_key = np.sort(strong_u.astype(np.int64) * n + strong_l)
print(f"{n_strong} strong lines, rel >= {rel_cut:.3g}", flush=True)

def power(gu, nu, A, Eu):  # W sr^-1 per molecule, shape (lines, T)
    return (gu * hc100 * nu * A)[:, None] * np.exp(-C2 * Eu[:, None] / T_GRID[None, :]) / (Q[None, :] * 4 * np.pi)

background = np.zeros((len(T_GRID), nbin))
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
    key = u * n + lo
    pos = np.searchsorted(strong_key, key)
    is_strong = (pos < len(strong_key)) & (strong_key[np.minimum(pos, len(strong_key) - 1)] == key)
    u, lo, A, nu = u[~is_strong], lo[~is_strong], A[~is_strong], nu[~is_strong]
    b = np.searchsorted(edges, 1e4 / nu, side="right") - 1
    ok = (b >= 0) & (b < nbin)
    u, lo, A, nu, b = u[ok], lo[ok], A[ok], nu[ok], b[ok]
    P = power(g[u], nu, A, E[u])
    for t in range(len(T_GRID)):
        background[t] += np.bincount(b, weights=P[:, t], minlength=nbin)
    print(f"{total/1e6:.0f}M read, {time.time()-t0:.0f}s", flush=True)

s = order
np.savez_compressed(out, nu=cand["nu"][s], Eu=cand["Eu"][s], A=cand["A"][s], g=cand["g"][s], J=cand["J"][s],
                    Jl=cand["Jl"][s], v1u=cand["v1u"][s], v2u=cand["v2u"][s], l2u=cand["l2u"][s],
                    v1l=cand["v1l"][s], v2l=cand["v2l"][s], l2l=cand["l2l"][s],
                    background=background, T=T_GRID, edges=edges, rel_cut=rel_cut)
print("done", total, f"{time.time()-t0:.0f}s")
