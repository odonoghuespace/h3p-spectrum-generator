"""Write app/h3p-lines-mizatep.js from mizatep_split.npz (see build_mizatep_residual.py).

Usage: python -I make_mizatep_js.py <split.npz> <exomol_dir> <out.js>
Arrays are stored as little-endian base64 typed arrays to keep the file small.
"""
import base64, json, sys
import numpy as np

src, exo, out = sys.argv[1:4]
d = np.load(src)
order = np.argsort(-d["nu"])  # ascending wavelength
pick = lambda key: d[key][order]

SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
def vib(v1, v2, l2):
    return f"{v1}{v2}{str(abs(l2)).translate(SUP)}" if v1 >= 0 and v2 >= 0 else "?"
labels = [f"{vib(a, b, c)}→{vib(e, f, g)}" for a, b, c, e, f, g in
          zip(pick("v1u"), pick("v2u"), pick("l2u"), pick("v1l"), pick("v2l"), pick("l2l"))]
bands = sorted(set(labels))
index = {b: i for i, b in enumerate(bands)}

b64 = lambda arr, dt: base64.b64encode(np.ascontiguousarray(arr, dtype=dt).tobytes()).decode()
bg = d["background"]
logbg = np.where(bg > 0, np.log10(np.maximum(bg, 1e-300)), -99.0)

pf = np.loadtxt(f"{exo}/1H3_p__MiZATeP.pf")
step = 10
Tq = np.arange(step, 5000 + step, step)
Q = np.interp(Tq, pf[:, 0], pf[:, 1])
cf = np.loadtxt(f"{exo}/1H3_p__MiZATeP.cf")

data = {
    "n": int(len(order)),
    "nu": b64(pick("nu"), "<f8"),
    "Eu": b64(pick("Eu"), "<f4"),
    "A": b64(pick("A"), "<f4"),
    "gtot": b64(pick("g"), "<u1"),
    "J": b64(pick("J"), "<u1"),
    "Jl": b64(pick("Jl"), "<u1"),
    "band": b64([index[b] for b in labels], "<u2"),
    "bands": bands,
    "pfStep": step,
    "pf": [float(f"{v:.6g}") for v in Q],
    # ExoMol cooling function (erg s^-1 per molecule, defined with 1/(4 pi)) -> W sr^-1 per molecule.
    "cf": [float(f"{v:.6g}") for v in np.interp(Tq, cf[:, 0], np.nan_to_num(cf[:, 1])) * 1e-7],
    "bg": {"T": [round(float(t), 3) for t in d["T"]], "edges": b64(d["edges"], "<f8"),
           "log10P": b64(logbg, "<f4"), "nbin": int(bg.shape[1])},
    "relCut": float(d["rel_cut"]),
}
head = ("// H3+ MiZATeP line list (Mizus et al. 2017, MNRAS 468, 1717; Bowesman et al. 2023, MNRAS 519, 6333),\n"
        "// from ExoMol (https://www.exomol.com), 0.5-10 um. The strongest lines are kept individually; all other\n"
        "// transitions are summed per temperature into log-spaced bins (R = 2000) as a weak-line background.\n"
        "// Arrays are base64 little-endian typed arrays: nu f64 (cm-1), Eu f32 (cm-1), A f32 (s-1), gtot u8, J/Jl u8,\n"
        "// band u16 (index into bands, upper->lower v1 v2^l2). pf: ExoMol Q(T), cf: ExoMol cooling function (W sr^-1),\n"
        "// both at T = pfStep*(i+1) K.\n"
        "// bg.log10P: log10 of emitted power per molecule (W sr^-1) per bin, [T][bin]; -99 = none.\n")
with open(out, "w", encoding="utf-8") as f:
    f.write(head + "window.H3P_LINES_MIZATEP = " + json.dumps(data, separators=(",", ":"), ensure_ascii=False) + ";\n")
print(len(order), "lines,", len(bands), "bands,", bg.shape, "background; wavelength", 1e4 / pick("nu")[0], "-", 1e4 / pick("nu")[-1])
