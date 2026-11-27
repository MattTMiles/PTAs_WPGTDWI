"""JOB 58a Part D step 1: Tsai, Jow & Pen (arXiv:2512.10795) AS PUBLISHED.

Full sky (nu = r/lambda = 2, 4, 8): matched-filter maps Re[(A^L)^dagger d] on HEALPix.
  incoherent map: Earth terms of n_earth pulsars at the centres of an N_side=20 map (4800)
  coherent map  : pulsar terms of N_dist pulsars at random isotropic positions, all at distance nu*lambda
  summed map    : inc/max(inc) + coh/max(coh)   ("normalize ... using the maximum pixel value in each map")
  area          : f_sky = fraction of pixels above (1-1/SNR)*p_max ; area = 4 pi f_sky / SNR
Flat sky (nu = 300): |f(x)|^2, f = (1/N) sum cos(k_i.x), by a 2D FFT on a periodic patch.

Arrays are arguments everywhere (earth_psr [P,3], dist_psr [N,3], nu per pulsar) so a real array can be swapped in.
Run with the default python (numpy + healpy).  usage: job58a_tjp_step1.py [full|flat|all]
"""
import os, sys, time
import numpy as np, healpy as hp
from scipy import sparse, ndimage
from scipy.sparse import csgraph
import scipy.fft as sfft
from math import gamma, pi

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "job58a_data")
DEG2 = (180 / np.pi) ** 2
SKY = 4 * np.pi * DEG2
SRC = (np.pi / 2, 0.0)
ND_MAX = 32
SNRS = (10.0, 20.0)


def unit(theta, phi):
    return np.stack([np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)], -1)


def iso_dirs(n, rng):
    z = rng.uniform(-1, 1, n); ph = rng.uniform(0, 2 * np.pi, n); s = np.sqrt(1 - z * z)
    return np.stack([s * np.cos(ph), s * np.sin(ph), z], 1)


def zeta_geom(psr, theta, phi, pol=+1):
    """Their Eq. (3) geometric factor for pulsars psr [P,3] and source directions (theta, phi) [M].
    Returns G [M,P] (complex) and cos_mu [M,P].  numerator = (-p.e_theta + i pol p.e_phi)^2, denominator = n.p - 1.
    |G| = 1 + n.p (finite everywhere; 0 for a pulsar opposite the source)."""
    theta = np.atleast_1d(theta); phi = np.atleast_1d(phi)
    n = unit(theta, phi)
    eth = np.stack([np.cos(theta) * np.cos(phi), np.cos(theta) * np.sin(phi), -np.sin(theta)], -1)
    eph = np.stack([-np.sin(phi), np.cos(phi), np.zeros_like(phi)], -1)
    cmu = n @ psr.T; a = -(eth @ psr.T); b = eph @ psr.T
    den = cmu - 1.0
    ok = np.abs(den) > 1e-12
    G = np.where(ok, (a + 1j * pol * b) ** 2 / np.where(ok, den, 1.0), 0.0)
    return G, cmu


def pterm(nu, cmu):
    """Pulsar-term phase factor P = exp(2 pi i nu (1 - n_src.p)).  (The paper prints (1 + n.r); with n the SOURCE
    direction the physical retardation is (1 - n.p). For isotropic random pulsars the two are mirror images.)"""
    return np.exp(2j * np.pi * nu * (1.0 - cmu))


def inc_map(earth_psr, theta, phi, src=SRC, chunk=20000):
    """Earth-term matched filter: Re sum_i conj(G_i(n)) G_i(n0)."""
    G0, _ = zeta_geom(earth_psr, src[0], src[1])
    out = np.empty(len(theta))
    for i0 in range(0, len(theta), chunk):
        G, _ = zeta_geom(earth_psr, theta[i0:i0 + chunk], phi[i0:i0 + chunk])
        out[i0:i0 + chunk] = np.real(np.conj(G) @ G0[0])
    return out


def coh_terms(dist_psr, nu, theta, phi, src=SRC, mode="pterm"):
    """Per-pulsar coherent matched-filter terms [M,N]: Re conj(A_i(n)) d_i.
    mode 'pterm': A = G P (pulsar term only, the paper's coherent map); 'full': A = G (1 - P)."""
    G0, c0 = zeta_geom(dist_psr, src[0], src[1]); G, c = zeta_geom(dist_psr, theta, phi)
    if mode == "pterm":
        return np.real(np.conj(G * pterm(nu, c)) * (G0 * pterm(nu, c0)))
    return np.real(np.conj(G * (1 - pterm(nu, c))) * (G0 * (1 - pterm(nu, c0))))


class Islands:
    """8-neighbour connected components on a HEALPix map."""
    def __init__(self, nside):
        npix = hp.nside2npix(nside)
        nb = hp.get_all_neighbours(nside, np.arange(npix))
        i = np.repeat(np.arange(npix)[None, :], 8, 0).ravel(); j = nb.ravel(); ok = j >= 0
        self.i, self.j, self.npix = i[ok], j[ok], npix

    def count(self, mask):
        k = int(mask.sum())
        if k <= 1:
            return k
        e = mask[self.i] & mask[self.j]
        idx = np.cumsum(mask) - 1
        g = sparse.coo_matrix((np.ones(e.sum(), np.int8), (idx[self.i[e]], idx[self.j[e]])), shape=(k, k))
        return int(csgraph.connected_components(g, directed=False)[0])


def area_rule(summed, snr, pmax=None):
    """Their rule on a noiseless map: f_sky above (1-1/SNR) p_max; returns mask, f_sky."""
    pm = summed.max() if pmax is None else pmax
    m = summed > (1 - 1 / snr) * pm
    return m, m.mean()


def run_full(nus=(2, 4, 8), nside_map=70, nside_psr=20, n_place=24, seed=58100, mode="pterm", tag=""):
    t0 = time.time()
    npix = hp.nside2npix(nside_map)
    theta, phi = hp.pix2ang(nside_map, np.arange(npix))
    earth = np.stack(hp.pix2vec(nside_psr, np.arange(hp.nside2npix(nside_psr))), 1)
    inc = inc_map(earth, theta, phi); inc_n = inc / inc.max()
    isl = Islands(nside_map)
    res = dict(nd=np.arange(ND_MAX + 1), nus=np.array(nus), snrs=np.array(SNRS), nside_map=nside_map, n_earth=len(earth), inc_max=inc.max())
    fs = np.zeros((len(nus), len(SNRS), n_place, ND_MAX + 1)); ni = np.zeros_like(fs)
    for a, nu in enumerate(nus):
        rng = np.random.default_rng(seed + int(nu))
        for p in range(n_place):
            dp = iso_dirs(ND_MAX, rng)
            cum = np.cumsum(coh_terms(dp, float(nu), theta, phi, mode=mode), 1)
            for n in range(ND_MAX + 1):
                summed = inc_n if n == 0 else inc_n + cum[:, n - 1] / cum[:, n - 1].max()
                for b, snr in enumerate(SNRS):
                    m, f = area_rule(summed, snr)
                    fs[a, b, p, n] = f; ni[a, b, p, n] = isl.count(m)
        print(f"full nu={nu} nside={nside_map} mode={mode}: {time.time()-t0:.0f}s", flush=True)
    res.update(f_sky=fs, n_isl=ni)
    np.savez(os.path.join(OUT, f"tjp_step1_full_ns{nside_map}_{mode}{tag}.npz"), **res)
    return res


# ------------------------------------------------------------------ flat sky, nu = 300
def flat_k(n, nu, rng, kind="physical"):
    """Wavevectors [rad^-1]. 'physical': k = 2 pi nu sin(mu) (cos a, sin a) for isotropic pulsars (gradient of the
    pulsar-term phase 2 pi nu (1 - cos mu) on the sky); rms |k| = 2 pi nu sqrt(2/3).
    'literal': 2D Gaussian with rms |k| = nu (the paper's words 'rms ~ nu' read literally)."""
    if kind == "physical":
        cm = rng.uniform(-1, 1, n); az = rng.uniform(0, 2 * np.pi, n)
        k = 2 * np.pi * nu * np.sqrt(1 - cm * cm)
        return np.stack([k * np.cos(az), k * np.sin(az)], 1)
    return rng.normal(0, nu / np.sqrt(2), (n, 2))


def torus_fraction(n, snr):
    """Fraction of phase space with (mean_i cos phi_i)^2 > 1 - 1/SNR, small-angle N-ball estimate:
    2 V_N (N eps)^(N/2) / (2 pi)^N, eps = 1/SNR (two lobes: all phases near 0 or all near pi)."""
    eps = 1 / snr
    return 2 * pi ** (n / 2) / gamma(n / 2 + 1) * (n * eps) ** (n / 2) / (2 * pi) ** n


def torus_fraction_mc(n, snr, nsamp=20_000_000, seed=1):
    rng = np.random.default_rng(seed); cnt = 0; ch = 2_000_000
    for _ in range(nsamp // ch):
        f = np.cos(rng.uniform(0, 2 * np.pi, (ch, n)).astype(np.float32)).mean(1)
        cnt += int((f * f > 1 - 1 / snr).sum())
    return cnt / nsamp


def peak_area(k, snr):
    """Area [sr] of the central peak: sum_i (k_i.x)^2 < N/SNR  (ellipse)."""
    M = k.T @ k
    return np.pi * len(k) / snr / np.sqrt(np.linalg.det(M))


def run_flat(nu=300.0, Lp=0.25, ng=4096, n_place=20, seed=58300, kind="physical", nd_max=16, tag=""):
    """|f|^2 on a periodic Lp x Lp [rad] patch, ng^2 pixels, f by an inverse real 2D FFT of delta functions at +-k_i
    (k rounded to the patch's Fourier grid). Fraction of the PATCH above (1-1/SNR) p_max, islands (8-connected)."""
    t0 = time.time()
    fs = np.zeros((len(SNRS), n_place, nd_max + 1)); ni = np.zeros_like(fs); pk = np.zeros_like(fs)
    fs[:, :, 0] = 1.0; ni[:, :, 0] = 1; pk[:, :, 0] = np.nan
    rng = np.random.default_rng(seed)
    dk = 2 * np.pi / Lp
    for p in range(n_place):
        k = flat_k(nd_max, nu, rng, kind)
        m = np.rint(k / dk).astype(int)
        m[m[:, 0] < 0] *= -1                              # cos is even: use the member of each +-k pair with kx >= 0
        S = np.zeros((ng, ng // 2 + 1), np.complex64)
        for n in range(1, nd_max + 1):
            mx, my = m[n - 1]
            if mx == 0:
                S[my % ng, 0] += 0.5 * ng * ng; S[(-my) % ng, 0] += 0.5 * ng * ng
            else:
                S[my % ng, mx] += 0.5 * ng * ng
            f = sfft.irfft2(S, s=(ng, ng), workers=2) / n
            pmap = f * f
            for b, snr in enumerate(SNRS):
                msk = pmap > (1 - 1 / snr) * pmap.max()
                fs[b, p, n] = msk.mean(); ni[b, p, n] = ndimage.label(msk, np.ones((3, 3)))[1]
                pk[b, p, n] = peak_area(m[:n] * dk, snr) if n >= 2 else np.nan
        print(f"flat place {p}: {time.time()-t0:.0f}s", flush=True)
    res = dict(nd=np.arange(nd_max + 1), snrs=np.array(SNRS), nu=nu, Lp=Lp, ng=ng, f_patch=fs, n_isl=ni, peak_area_sr=pk,
               torus=np.array([[torus_fraction(n, s) if n else 1.0 for n in range(nd_max + 1)] for s in SNRS]))
    np.savez(os.path.join(OUT, f"tjp_step1_flat_{kind}{tag}.npz"), **res)
    return res


def summarize_full(res, label):
    nd = res["nd"]
    for a, nu in enumerate(res["nus"]):
        for b, snr in enumerate(res["snrs"]):
            A = 4 * np.pi * res["f_sky"][a, b] / snr * DEG2
            med = np.median(A, 0); lo, hi = np.percentile(A, [16, 84], 0)
            im = np.median(res["n_isl"][a, b], 0)
            diff = (1 / nu) ** 2 / snr ** 2 * DEG2
            pix = SKY / len(hp.pix2ang(int(res["nside_map"]), np.arange(1))[0]) if False else SKY / hp.nside2npix(int(res["nside_map"])) / snr
            print(f"{label} nu={nu} SNR={snr:.0f}: diffraction formula (1/nu)^2/SNR^2 = {diff:.3g} deg2 ; one-pixel floor = {pix:.3g} deg2")
            for n in list(range(0, 17)) + [20, 24, 32]:
                print(f"   N_dist {n:2d}: area {med[n]:9.4g} [{lo[n]:.4g}, {hi[n]:.4g}] deg2  frac {med[n]/SKY:.3e}  islands {im[n]:.0f}")


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    if what in ("full", "all"):
        summarize_full(run_full(), "ns70 pterm")
        summarize_full(run_full(nside_map=280, n_place=12), "ns280 pterm")
        summarize_full(run_full(mode="full"), "ns70 full(1-P)")
    if what in ("flat", "all"):
        for kind in ("physical",):
            r = run_flat(kind=kind)
            for b, snr in enumerate(r["snrs"]):
                med = np.median(r["f_patch"][b], 0)
                print(f"flat {kind} SNR {snr:.0f}: f_patch median:", " ".join(f"{x:.2e}" for x in med[:17]))
                print("     torus N-ball:", " ".join(f"{x:.2e}" for x in r["torus"][b][:17]))
                print("     islands:", " ".join(f"{x:.0f}" for x in np.median(r["n_isl"][b], 0)[:17]))
                print("     peak area sr:", " ".join(f"{x:.2e}" for x in np.nanmedian(r["peak_area_sr"][b], 0)[:17]))
        for snr in SNRS:
            print(f"torus MC SNR {snr:.0f}:", " ".join(f"{torus_fraction_mc(n, snr):.2e}" for n in range(1, 7)),
                  "| ball:", " ".join(f"{torus_fraction(n, snr):.2e}" for n in range(1, 7)))
