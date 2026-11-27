"""JOB 58b Part E: tables from job58b_data/taylor_fisher_f*.npz (job58b_taylor_fisher.py) and taylor_like_src*.npz
(job58b_taylor_like.py).  Prints to stdout; writes job58b_data/taylor_post.json."""
import os, sys, json, glob, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "job58b_data")
NOISE = ["nosky_snr10", "sky_sameh", "sky_snr10"]; MODE = ["linked", "decoupled"]
med = lambda x: (float(np.median(x)), float(np.min(x)), float(np.max(x)))
fmt = lambda t: f"{t[0]:.3g} [{t[1]:.2g}, {t[2]:.2g}]"


def cross(lf, la, level):
    """log10 factor where the curve la (decreasing with decreasing factor; lf descending) first falls to level."""
    j = np.where(la <= level)[0]
    if len(j) == 0: return np.nan
    j = j[0]
    if j == 0: return np.inf
    return lf[j - 1] + (level - la[j - 1]) * (lf[j] - lf[j - 1]) / (la[j] - la[j - 1])


def analyse(fn, key, verbose=True):
    d = np.load(fn); fact = d["fact"]; lf = np.log10(fact); A = d[key + "_A"]; info = d[key + "_info"]; per = d[key + "_per"]
    sig = d["sig_pc"]; ns = A.shape[0]; res = dict(n_src=ns, median_sigma_d_pc=float(np.median(sig)))
    res["snr_sky_sameh"] = med(info[:, 1]); res["h"] = med(info[:, 0]); res["snrE_nosky"] = med(info[:, 2]); res["snrP_nosky"] = med(info[:, 3])
    res["snrE_sky10"] = med(info[:, 4]); res["snrP_sky10"] = med(info[:, 5]); res["neff_P"] = med(info[:, 6]); res["fP_over_f_median"] = med(info[:, 7])
    res["fP_over_f_all"] = [float(np.min(per[:, 1])), float(np.median(per[:, 1])), float(np.max(per[:, 1]))]
    kk = [int(np.argmin(abs(lf - x))) for x in (4, 3, 2, 1, 0, -0.5, -1, -1.5, -2, -2.5, -3, -3.5, -4, -5, -6)]
    res["factors"] = [float(fact[k]) for k in kk]
    res["n_phased"] = [med(np.sum(per[:, 0] * sig[None, :] * fact[k] < 1.0, 1)) for k in kk]
    for j, nz in enumerate(NOISE):
        for m, mo in enumerate(MODE):
            a = A[:, j, m]; r = {}
            r["plateau"] = med(a[:, -2]); r["floor"] = med(a[:, -1]); r["area"] = [med(a[:, k]) for k in kk]
            st, sa, sl, sl2 = [], [], [], []
            for i in range(ns):
                la = np.log10(a[i, :-2]); s0 = cross(lf, la, np.log10(a[i, -2] / 2)); s1 = cross(lf, la, np.log10(a[i, -1] * 2))
                st.append(s0); sa.append(s1)
                k0, k1 = np.argmin(abs(lf - 0)), np.argmin(abs(lf + 1.5))
                sl.append((la[k0] - la[k1]) / (lf[k0] - lf[k1]))
                sl2.append(np.max(np.diff(la) / np.diff(lf)))
            r["start_log10factor"] = med(np.array(st)); r["sat_log10factor"] = med(np.array(sa)); r["slope_1_to_0.03"] = med(sl); r["slope_max"] = med(sl2)
            r["_st"] = st; r["_sa"] = sa
            res[f"{nz}_{mo}"] = r
    # effect of the sky on the linked curve: ratio of areas at fixed factor, and shift in factor at fixed area
    for nz in NOISE[1:]:
        j = NOISE.index(nz); a0 = A[:, 0, 0, :-2]; a1 = A[:, j, 0, :-2]
        res[f"ratio_{nz}"] = [med(a1[:, k] / a0[:, k]) for k in kk]
        sh = []
        for i in range(ns):
            row = []
            for k in kk:
                # factor at which the sky curve equals the no-sky area at factor k
                c = cross(lf, np.log10(a1[i]), np.log10(a0[i, k]))
                row.append(lf[k] - c if np.isfinite(c) else np.nan)
            sh.append(row)
        sh = np.array(sh); res[f"shift_dex_{nz}"] = [(float(np.nanmedian(sh[:, q])), float(np.nanmin(sh[:, q])) if np.isfinite(sh[:, q]).any() else np.nan, float(np.nanmax(sh[:, q])) if np.isfinite(sh[:, q]).any() else np.nan, int(np.isnan(sh[:, q]).sum())) for q in range(len(kk))]
        for w in ("_st", "_sa"):
            d0 = np.array(res["nosky_snr10_linked"][w]); d1 = np.array(res[f"{nz}_linked"][w]); res[f"delay{w}_{nz}_dex"] = med(d0 - d1)
        res[f"floor_ratio_{nz}"] = med(A[:, j, 0, -1] / A[:, 0, 0, -1]); res[f"plateau_ratio_{nz}"] = med(A[:, j, 0, -2] / A[:, 0, 0, -2])
    if verbose:
        print(f"\n=== {os.path.basename(fn)} {key}: {ns} sources; SNR with sky at same h {fmt(res['snr_sky_sameh'])}; Earth/pulsar SNR nosky {fmt(res['snrE_nosky'])} / {fmt(res['snrP_nosky'])}; "
              f"sky10 {fmt(res['snrE_sky10'])} / {fmt(res['snrP_sky10'])}; n_eff(pulsar term) {fmt(res['neff_P'])}; fP/f min/med/max {res['fP_over_f_all']}")
        print("factor | med sigma_L pc | n_phased | " + " | ".join(f"{nz} {mo}" for nz in NOISE for mo in MODE) + " | ratio sky_sameh | ratio sky_snr10 | shift dex sameh | shift dex snr10")
        for q, k in enumerate(kk):
            print(f"{fact[k]:.3g} | {fact[k]*np.median(sig):.3g} | {fmt(res['n_phased'][q])} | " + " | ".join(fmt(res[f'{nz}_{mo}']['area'][q]) for nz in NOISE for mo in MODE)
                  + f" | {fmt(res['ratio_sky_sameh'][q])} | {fmt(res['ratio_sky_snr10'][q])} | {res['shift_dex_sky_sameh'][q]} | {res['shift_dex_sky_snr10'][q]}")
        for nz in NOISE:
            for mo in MODE:
                r = res[f"{nz}_{mo}"]
                print(f"  {nz} {mo}: plateau {fmt(r['plateau'])} floor {fmt(r['floor'])} start log10k {fmt(r['start_log10factor'])} sat log10k {fmt(r['sat_log10factor'])} slope(1..0.03) {fmt(r['slope_1_to_0.03'])} max slope {fmt(r['slope_max'])}")
        for nz in NOISE[1:]:
            print(f"  {nz}: delay of start {fmt(res['delay_st_'+nz+'_dex'])} dex, of saturation {fmt(res['delay_sa_'+nz+'_dex'])} dex; floor ratio {fmt(res['floor_ratio_'+nz])}; plateau ratio {fmt(res['plateau_ratio_'+nz])}")
    for nz in NOISE:
        for mo in MODE: res[f"{nz}_{mo}"].pop("_st"); res[f"{nz}_{mo}"].pop("_sa")
    return res


if __name__ == "__main__":
    allr = {}
    for fn in sorted(glob.glob(os.path.join(OUT, "taylor_fisher_f*.npz"))):
        for key in ("T45_mc3e+09", "T45_mc1e+09", "T15_mc3e+09", "T15_mc1e+09"):
            allr[os.path.basename(fn)[14:-4] + "_" + key] = analyse(fn, key, verbose=("-q" not in sys.argv) or (key == "T45_mc3e+09" and "f10.npz" in fn))
    json.dump(allr, open(os.path.join(OUT, "taylor_post.json"), "w"), indent=1)
