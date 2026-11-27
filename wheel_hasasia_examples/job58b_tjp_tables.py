"""JOB 58b Part D: compact side-by-side tables (SNR 10 | SNR 20) for the draft. Uses job58b_tjp_summary.load/series/crossing."""
import os, numpy as np
import job58b_tjp_summary as T
g = lambda x: f"{x:.2g}" if x < 100 else f"{x:.0f}"
def block(mode, lab, title, show, base=False):
    out = [f"\n**{title}**\n", "| N_dist | SNR 10: area [deg²] median (min–max) | islands | SNR 20: area [deg²] median (min–max) | islands |", "|---|---|---|---|---|"]
    R = {}
    for snr in T.SNRS:
        ds, ids = T.load(mode, snr)
        if base:
            b = [np.load(os.path.join(T.DA, f"tjp_step3_n100_L300_snr{snr}_seed{i}_b1e+07.npz")) for i in ids]
            R[snr] = (b[0]["nd"], np.array([x["A90"] for x in b]), np.array([x["n_isl"] for x in b]))
        else:
            R[snr] = T.series(ds, lab)[:3]
    nd = R[10][0]
    for j, n in enumerate(nd):
        if n not in show: continue
        row = f"| {n} |"
        for snr in T.SNRS:
            A, I = R[snr][1], R[snr][2]
            row += f" {g(np.median(A[:, j]))} ({g(A[:, j].min())}–{g(A[:, j].max())}) | {np.median(I[:, j]):.0f} |"
        out.append(row)
    for fac in (10, 1000):
        row = f"| N_dist for area ÷{fac} (median curve; range over cases) |"
        for snr in T.SNRS:
            A = R[snr][1]; c = T.crossing(nd, np.median(A, 0), fac); per = [T.crossing(nd, a, fac) for a in A]
            ok = [p for p in per if p is not None]; nr = len(per) - len(ok)
            row += f" {T.cr(c)} ({min(ok) if ok else '-'}–{max(ok) if ok else '-'}{', not reached in %d of %d' % (nr, len(per)) if nr else ''}) | |"
        out.append(row)
    return "\n".join(out)
S3 = [0, 1, 2, 4, 8, 12, 16, 20, 25, 30, 40, 50, 100]; S4 = [0, 1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 25, 30, 40, 50, 60, 80, 100, 135]
print(block("c3", None, "Reference: Job 58a step 3, 100 pulsars all at 300 pc, the same 8 arrays (seeds 58000–58007)", S3, base=True))
print(block("c3", "rand", "Change 3: same 8 arrays, real distances, known set = random subset", S3))
print(block("c3", "near", "Change 3: same, nearest first", S3))
print(block("c4", "i", "Change 4, ordering (i): best-timed first (8 source positions)", S4))
print(block("c4", "ii", "Change 4, ordering (ii): nearest first", S4))
print(block("c4", "rand", "Change 4, random order (reference)", S4))
print(block("c4", "pt", "Change 4, largest pulsar-term SNR² first (reference: the best possible order)", S4))
