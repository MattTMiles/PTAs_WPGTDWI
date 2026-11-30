# JOB 55 Part 2: talk_data/sources_strain.csv rewritten.  Rows: every binary of the first natural sky (sky 100) with
# Earth-term frequency 2-35 nHz that has signal-to-noise >= 1 against the background (version B) at any n_ph, or is among
# the 1,500 loudest by strain in that band.  Signal-to-noise exactly as job54_sens.py (its functions are exec'd from the file).
import os, csv, numpy as np
os.chdir((__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"))
src = open("job54_sens.py").read(); NSX = {"__name__": "job54_sens_defs"}
exec(compile(src[:src.index("FG = np.geomspace")], "<job54_sens defs>", "exec"), NSX)
CAP, NPH, NP, parts, ORD, SMOOTH = (NSX[k] for k in ("CAP", "NPH", "NP", "parts", "ORD", "SMOOTH"))
SMOOTH[0] = False; f2, h2, tcs = CAP["f2"], CAP["h2"], CAP["tc"]; o = ORD["nearest_first"]; SN = {}
for ver in ("A", "B"):
    snr = np.zeros((len(NPH), len(f2)))
    for c0 in range(0, len(f2), 1500):
        s = slice(c0, c0+1500); e, p = parts(f2[s], tcs[s], "machine", ver, own=CAP["P0"][s]*CAP["sc"])
        for k, n in enumerate(NPH): snr[k, s] = h2[s]*np.sqrt(NP*e+p[:, o[:n]].sum(1))
    SN[ver] = snr
band = (f2 >= 2e-9) & (f2 <= 3.5e-8); b30 = (f2 >= 2e-9) & (f2 <= 3e-8)
loud = np.zeros(len(f2), bool); ib = np.where(band)[0]; loud[ib[np.argsort(-h2[ib])[:1500]]] = True
det = band & (SN["B"].max(0) >= 1.0); keep = np.where(det | loud)[0]; keep = keep[np.argsort(f2[keep])]
rg = np.random.default_rng(5403); ra = rg.uniform(0, 360, len(f2)); dec = np.degrees(np.arcsin(rg.uniform(-1, 1, len(f2))))   # same assigned positions as Job 54
with open("talk_data/sources_strain.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["f_earth_nHz", "strain_amplitude", "ra_deg_assigned", "dec_deg_assigned"] + [f"snr_A_nph{n}" for n in NPH] + [f"snr_B_nph{n}" for n in NPH])
    for q in keep: w.writerow([f"{f2[q]*1e9:.5f}", f"{h2[q]:.5e}", f"{ra[q]:.3f}", f"{dec[q]:.3f}"] + [f"{SN['A'][k][q]:.4f}" for k in range(len(NPH))] + [f"{SN['B'][k][q]:.4f}" for k in range(len(NPH))])
print(f"wrote talk_data/sources_strain.csv: {len(keep)} rows ({int(det.sum())} with version-B signal-to-noise >= 1 at some n_ph; {int(loud.sum())} loudest by strain in 2-35 nHz; {int((det & loud).sum())} in both); frequency range {f2[keep].min()*1e9:.2f}-{f2[keep].max()*1e9:.2f} nHz")
r = list(csv.DictReader(open("talk_data/sources_strain.csv"))); f = np.array([float(x["f_earth_nHz"]) for x in r]); m = (f >= 2) & (f <= 30)
c0 = int((np.array([float(x["snr_B_nph0"]) for x in r])[m] >= 3).sum()); c1 = int((np.array([float(x["snr_B_nph116"]) for x in r])[m] >= 3).sum())
full0 = int(((SN["B"][0] >= 3) & b30).sum()); full1 = int(((SN["B"][-1] >= 3) & b30).sum())
print(f"check, 2-30 nHz, version B, signal-to-noise >= 3: in the file {c0} at n_ph = 0 and {c1} with all phased; in the full sky {full0} and {full1}; Job 54's table: 11 and 17")
assert (c0, c1) == (full0, full1) == (11, 17)
print(f"rows above 15.9 nHz: {int((f > 15.9).sum())}; the 11 detectable at n_ph = 0 sit at {np.sort(f[m][np.array([float(x['snr_B_nph0']) for x in r])[m] >= 3]).round(1).tolist()} nHz; in 30-35 nHz with SNR >= 3: {int((np.array([float(x['snr_B_nph0']) for x in r])[(f > 30)] >= 3).sum())}")
