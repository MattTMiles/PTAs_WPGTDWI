# ================= JOB 58b -- the real array (PAPER_figures/ipta_array.csv) in the machine =================
# load_array(noise): dict for job50_common.collect50(array=...).
#   noise "own":  each pulsar's white noise per 14-day epoch = TRES / sqrt(N_TOA * 14 d / T_span) from its par file
#                 (TRES is the post-fit rms of the sub-banded TOAs; this averages them to one value per 14 days, as if white).
#                 Pulsars with no TRES, N_TOA or span in the table get the median of the others.
#   noise "flat": 100 ns per 14 days for every pulsar (the machine's standard set-up, Jobs 43-57).
#   No intrinsic red noise is added to any pulsar; none is dropped.
# resample(arr, n, seed): n rows drawn with replacement (position, distance, sigma_d and noise together) -- Part C.
# Stat58: job52_common.Stat52 with the array signal-to-noise summed over the pulsars' own noise.
import csv, numpy as np
import job52_common as H52
CSV = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/ipta_array.csv")


def load_array(noise="own"):
    R = list(csv.DictReader(open(CSV))); fl = lambda r, k: float(r[k]) if r[k] not in ("", None) else np.nan
    tres = np.array([fl(r, "white_rms_us") for r in R]); nt = np.array([fl(r, "n_toa") for r in R]); ts = np.array([fl(r, "tspan_yr") for r in R])
    s14 = tres/np.sqrt(nt*14.0/(ts*365.25)); have = np.isfinite(s14); s14 = np.where(have, s14, np.nanmedian(s14))
    if noise == "flat": s14 = np.full(len(R), 0.1)
    return dict(psr=[r["psr"] for r in R], ra=np.radians([float(r["ra_deg"]) for r in R]), dec=np.radians([float(r["dec_deg"]) for r in R]),
                dist_pc=np.array([float(r["dist_pc"]) for r in R]), sig_pc=np.array([float(r["sigma_d_pc"]) for r in R]),
                rule=np.array([int(r["rule"]) for r in R]), s14_us=s14, s14_own=have & (noise == "own"), nfac=0.1/s14)


def resample(arr, n, seed):
    k = np.random.default_rng([58, 3, seed, n]).integers(0, len(arr["sig_pc"]), n)
    out = {key: (np.asarray(v)[k] if key != "psr" else [v[i] for i in k]) for key, v in arr.items()}; out["row"] = k
    return out


class Stat58(H52.Stat52):
    """arr = sqrt(0.2 * sum_i 2 Psig / (Nt / nfac_i^2 + other_i)): each pulsar with its own timing noise."""
    def _new(self):
        super()._new(); self.nf = []

    def psr(self, loc):
        self.nf.append(float(loc["nfac"][loc["i"]])); return super().psr(loc)

    def sky(self, loc):
        Pc, sc, rho = loc["Pc"], loc["sc"], loc["rho_ref"]; nf = np.array(self.nf)
        ob = np.array(self.oth_bg); oo = np.array(self.oth_opt); Psig = Pc*sc; Nt = Psig*2.0/np.maximum(rho, 1e-300)**2
        arr = lambda oth: np.sqrt(0.2*np.sum(2.0*Psig[None, :]/(Nt[None, :]/nf[:, None]**2+oth), axis=0))
        a_noise = np.sqrt(0.2*np.sum(nf**2)*2.0*Psig/Nt)
        assert np.allclose(a_noise, loc["arr_all"][loc["cand"]], rtol=1e-6)
        # background common to all pulsars in its Earth term (Part C.2): the Earth-term part of "other" does not average down
        # over pulsars; only timing noise and the pulsar-term part do.  arr_common = signal / sqrt(common + independent / n_eff)
        out = dict(arr_noise=a_noise, arr_bg=arr(ob), arr_opt=arr(oo), nclean=len(self.pri), fc=loc["fc"].copy(), fP0=self.fP0, cand=loc["cand"].copy(),
                   oth_bg_mean=ob.mean(0), oth_opt_mean=oo.mean(0), Psig=Psig, Nt=Nt, neff=float(np.sum(nf**2)))
        self._new(); return out
