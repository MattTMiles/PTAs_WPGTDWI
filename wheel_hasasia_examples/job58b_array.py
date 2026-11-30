#!/usr/bin/env python3
"""JOB 58b / A1 -- build PAPER_figures/ipta_array.csv: 135 real pulsars with sky
position, best distance and distance uncertainty, by fixed rules.

Run (light CPU, no GPU):
    MPLBACKEND=Agg OMP_NUM_THREADS=1 python job58b_array.py

Par-file source priority (first hit wins, one par file per pulsar):
  1 MPTA6   HSYMT_dump/partim_real/tdb/<J>_tdb.par     (MeerKAT PTA 6-yr, PINT re-fit 2025-08-15)
  2 NG15    NANOGrav15yr_PulsarTiming_v2.1.0/narrowband/par/<name>_PINT_*.nb.par
  3 EPTA2   EPTA-DR2/DR2full/<J>/<J>.par
  4 NG20    NG/ng20/results/<name>_PINT_*.nb.par        (UNRELEASED working files)
  5 MDC1    IPTA mock-data-challenge par (simulated data; POSITION ONLY)
  6 none -> ATNF psrcat (psrqpy cache) position + DM, flagged in par_file

Distance rules: see RULES in the job brief (1 table, 2 par PX tighter + agrees,
3 par PX >= 3 sigma, 4 YMW16 DM distance with 20 %).
DM distances: real YMW16 / NE2001 through pygedm 3.3.0 living in a private conda
prefix (job58b_data/gedm_env) called as a subprocess; ATNF psrcat DIST_DM /
DIST_DM1 are logged beside them as a cross-check only.
"""
import os, sys, io, glob, json, subprocess, csv, math, warnings
import numpy as np

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
OUT_CSV = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/ipta_array.csv")
LOG = os.path.join(HERE, "job58b_logs", "array.log")
DATA = os.path.join(HERE, "job58b_data")
GEDM_PY = os.path.join(DATA, "gedm_env", "bin", "python")
CENSUS = os.path.join(HERE, "job45_t2_parallax_census.csv")

NAMES = """J0023+0923 J0030+0451 J0034-0534 J0101-6422 J0125-2327 J0154+1833 J0218+4232 J0340+4130 J0406+3039 J0437-4715 J0509+0856 J0557+1551 J0605+3757 J0610-2100 J0613-0200 J0614-3329 J0621+1002 J0636-3044 J0636+5128 J0645+5158 J0709+0458 J0711-6830 J0732+2314 J0740+6620 J0751+1807 J0824+0028 J0900-3144 J0931-1902 J0955-6150 J1012-4235 J1012+5307 J1017-7156 J1022+1001 J1024-0719 J1036-8317 J1045-4509 J1101-6424 J1125-5825 J1125-6014 J1125+7819 J1216-6410 J1231-1411 J1312+0051 J1327-0755 J1327+3423 J1421-4409 J1431-5740 J1435-6100 J1446-4701 J1453+1902 J1455-3330 J1513-2550 J1514-4946 J1518+4904 J1525-5545 J1543-5149 J1545-4550 J1547-5709 J1600-3053 J1603-7202 J1614-2230 J1629-6902 J1630+3734 J1640+2224 J1643-1224 J1652-4838 J1653-2054 J1658-5324 J1705-1903 J1708-3506 J1710+4923 J1713+0747 J1719-1438 J1721-2457 J1730-2304 J1732-5049 J1737-0811 J1738+0333 J1741+1351 J1744-1134 J1745-0952 J1745+1017 J1747-4036 J1751-2857 J1757-5322 J1801-1417 J1802-2124 J1804-2717 J1804-2858 J1811-2405 J1825-0319 J1832-0836 J1843-1113 J1843-1448 J1853+1303 J1857+0943 J1902-5105 J1903-7051 J1903+0327 J1909-3744 J1910+1256 J1911-1114 J1911+1347 J1918-0642 J1923+2515 J1933-6211 J1939+2134 J1944+0907 J1946-5403 J1946+3417 J1955+2908 J2010-1323 J2017+0603 J2019+2425 J2022+2534 J2033+1734 J2039-3616 J2043+1711 J2055+3829 J2124-3358 J2129-5721 J2145-0750 J2150-0326 J2205+6012 J2214+3000 J2222-0137 J2229+2643 J2234+0611 J2234+0944 J2236-5527 J2241-5236 J2302+4442 J2317+1439 J2322+2057 J2322-2650""".split()
BNAME = {"J1857+0943": "B1855+09", "J1939+2134": "B1937+21", "J1955+2908": "B1953+29"}

TABLE_CSV = """psr,dist_pc,sigma_d_pc,method,source,flag
J0437-4715,156.96,0.11,orbital period derivative,Reardon et al. 2024,
J2222-0137,268.6,0.97,VLBI,Ding et al. 2024,
J1909-3744,1154,3.0,orbital period derivative,EPTA DR2,
J1744-1134,387.6,4.51,timing parallax,EPTA DR2 Table 3,
J0030+0451,328.95,5.41,VLBI + timing,Ding et al. 2023,
J1713+0747,1136.36,12.91,timing parallax,EPTA DR2 Table 3,TENSION
J2145-0750,623.83,13.56,VLBI,Deller et al. 2019,
J1730-2304,480.77,13.88,timing parallax,EPTA DR2 Table 3,
J1022+1001,720.98,17.78,VLBI,Deller et al. 2019,
J1518+4904,808.41,21.51,VLBI + timing,Ding et al. 2023,
J2124-3358,476.19,22.73,timing parallax,EPTA DR2 Table 3,
J1012+5307,877.19,30.82,VLBI + timing,Ding et al. 2023,
J1600-3053,1388.89,38.61,timing parallax,EPTA DR2 Table 3,TENSION
J0636-3044,232.56,38.89,timing parallax,Shamohammadi et al. 2024,MPTA-par-supersedes
J1024-0719,990.1,39.27,timing parallax,EPTA DR2 Table 3,
J2241-5236,1041.67,43.48,timing parallax,PPTA DR2,
J0613-0200,1000.0,50.13,timing parallax,EPTA DR2 Table 3,
J1614-2230,769.23,53.51,timing parallax,Guillemot et al. 2016,
J0751+1807,1176.47,55.49,timing parallax,EPTA DR2 Table 3,
J1455-3330,769.23,59.52,timing parallax,EPTA DR2 Table 3,
J1857+0943,1123.6,76.09,timing parallax,EPTA DR2 Table 3,
J1643-1224,909.09,83.33,VLBI + timing,Ding et al. 2023,
J1738+0333,1470.59,108.72,timing parallax,Freire et al. 2012 and EPTA DR2 Table 3,UNRESOLVED
J1640+2224,1369.86,113.36,VLBI + timing,Ding et al. 2023,
J2322-2650,769.23,121.21,timing parallax,Shamohammadi et al. 2024,MPTA-par-supersedes
J1918-0642,1333.33,125.54,timing parallax,EPTA DR2 Table 3,
J1652-4838,416.67,137.87,timing parallax,Shamohammadi et al. 2024,MPTA-par-supersedes
J0125-2327,1190.48,158.62,timing parallax,Shamohammadi et al. 2024,MPTA-par-supersedes
J1946-5403,1234.57,164.84,timing parallax,Shamohammadi et al. 2024,MPTA-par-supersedes
J1125-6014,833.33,166.67,timing parallax,Shamohammadi et al. 2024,MPTA-par-supersedes
J1658-5324,769.23,187.5,timing parallax,Shamohammadi et al. 2024,MPTA-par-supersedes
J0614-3329,666.67,191.39,timing parallax,Shamohammadi et al. 2024,MPTA-par-supersedes
J0610-2100,1388.89,217.26,VLBI + timing,Ding et al. 2023,
J1757-5322,833.33,222.22,timing parallax,Shamohammadi et al. 2024,MPTA-par-supersedes
J2322+2057,833.33,222.22,timing parallax,Shamohammadi et al. 2024,MPTA-par-supersedes
J1939+2134,2857.14,246.71,VLBI + timing,Ding et al. 2023,
J1804-2717,800,250.0,timing parallax,EPTA DR2 Table 3,
J1853+1303,1886.79,253.62,VLBI + timing,Ding et al. 2023,
J1629-6902,1111.11,259.74,timing parallax,Shamohammadi et al. 2024,MPTA-par-supersedes
J0621+1002,1351.35,265.15,VLBI + timing,Ding et al. 2023,
J1811-2405,1388.89,302.48,timing parallax,Shamohammadi et al. 2024,MPTA-par-supersedes
J1421-4409,833.33,312.5,timing parallax,Shamohammadi et al. 2024,MPTA-par-supersedes
J1751-2857,790,320.0,timing parallax,EPTA DR2 Table 3,
J1801-1417,1000,355.0,timing parallax,EPTA DR2 Table 3,
J1216-6410,880,390.0,timing parallax,Chisabi et al. 2025,
J2129-5721,7000,400.0,orbital period derivative,PPTA DR2,CHECK
J1446-4701,1428.57,444.44,timing parallax,Shamohammadi et al. 2024,MPTA-par-supersedes
J1933-6211,1428.57,444.44,timing parallax,Shamohammadi et al. 2024,MPTA-par-supersedes
J1910+1256,2777.78,476.19,VLBI + timing,Ding et al. 2023,
J1603-7202,3400,500.0,orbital period derivative,PPTA DR2 Table A5,
J1832-0836,1562.5,541.13,timing parallax,PPTA DR2 Table A2,
J1327-0755,1515.15,568.18,timing parallax,Chisabi et al. 2025,
J1911+1347,2500.0,592.5,timing parallax,EPTA DR2 Table 3,
J2010-1323,2083.33,619.66,VLBI,Deller et al. 2019,
J1545-4550,2222.22,765.45,timing parallax,PPTA DR2 Table A4,
J1911-1114,2702.7,1173.91,VLBI + timing,Ding et al. 2023,
J1017-7156,3500,1200.0,orbital period derivative,PPTA DR2 Table A3,CHECK
"""
TABLE = {r["psr"]: r for r in csv.DictReader(io.StringIO(TABLE_CSV))}

MPTA_DIR = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "_dump/partim_real/tdb")
NG15_DIR = "/home/mattm/projects/NG15/NANOGrav15yr_PulsarTiming_v2.1.0/narrowband/par"
EPTA_DIR = "/home/mattm/soft/JUG/data/pulsars/epta-dr2/EPTA-DR2/DR2full"
EPTA_NOISE = "/home/mattm/soft/JUG/data/pulsars/epta-dr2/EPTA-DR2/noisefiles/DR2full"
NG20_DIR = "/home/mattm/projects/NG/ng20/results"
MDC1_DIR = "/home/mattm/soft/PandorasBox/data/pulsars/base_pulsars/mdc1/par"
SRC_LABEL = {
    "MPTA6": "MPTA 6-yr par (HSYMT partim_real/tdb)",
    "NG15": "NANOGrav 15-yr v2.1.0 narrowband par",
    "EPTA2": "EPTA DR2full par",
    "NG20": "NANOGrav 20-yr working par (UNRELEASED)",
    "MDC1": "IPTA MDC1 par (simulated; position only)",
}
# obliquity of the ecliptic in arcsec (PINT ecliptic.dat / tempo2 values)
OBL = {"IERS2010": 84381.406, "IERS2003": 84381.4059, "IAU2005": 84381.406,
       "IAU1976": 84381.448, "DE405": 84381.40578, "DE421": 84381.40578}

_log_lines = []


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    _log_lines.append(s)


def fnum(tok):
    return float(tok.replace("D", "e").replace("d", "e"))


def parse_par(path):
    """key -> (value_string, err_float_or_None). First occurrence wins."""
    d = {}
    for line in open(path, errors="replace"):
        t = line.split()
        if len(t) < 2 or t[0].startswith("#"):
            continue
        k = t[0].upper()
        if k in d:
            continue
        err = None
        if len(t) >= 4:
            try:
                err = fnum(t[3])
            except ValueError:
                err = None
        elif len(t) == 3 and t[2] not in ("0", "1"):
            try:
                err = fnum(t[2])
            except ValueError:
                err = None
        d[k] = (t[1], err)
    return d


def find_par(psr):
    b = BNAME.get(psr)
    p = os.path.join(MPTA_DIR, psr + "_tdb.par")
    if os.path.exists(p):
        return "MPTA6", p
    for tag, d in (("NG15", NG15_DIR),):
        for n in (psr, b):
            if n:
                g = sorted(glob.glob(os.path.join(d, n + "_PINT_*.nb.par")))
                if g:
                    return tag, g[-1]
    p = os.path.join(EPTA_DIR, psr, psr + ".par")
    if os.path.exists(p):
        return "EPTA2", p
    for n in (psr, b):
        if n:
            g = sorted(glob.glob(os.path.join(NG20_DIR, n + "_PINT_*.nb.par")))
            if g:
                return "NG20", g[-1]
    g = sorted(glob.glob(os.path.join(MDC1_DIR, psr + "*.par")))
    if g:
        return "MDC1", g[0]
    return None, None


def sex2deg(s, hours):
    neg = s.strip().startswith("-")
    p = [abs(float(x)) for x in s.replace("+", "").replace("-", "").split(":")]
    while len(p) < 3:
        p.append(0.0)
    v = p[0] + p[1] / 60 + p[2] / 3600
    return (15 * v if hours else (-v if neg else v))


def position(par):
    """returns ra_deg, dec_deg, how"""
    if "RAJ" in par and "DECJ" in par:
        return sex2deg(par["RAJ"][0], True), sex2deg(par["DECJ"][0], False), "RAJ/DECJ"
    for a, b in (("ELONG", "ELAT"), ("LAMBDA", "BETA")):
        if a in par and b in par:
            ecl = par.get("ECL", ("IERS2010", None))[0].upper()
            eps = math.radians(OBL[ecl] / 3600.0)
            lam, bet = math.radians(fnum(par[a][0])), math.radians(fnum(par[b][0]))
            x = math.cos(bet) * math.cos(lam)
            y = math.cos(bet) * math.sin(lam)
            z = math.sin(bet)
            ye = y * math.cos(eps) - z * math.sin(eps)
            ze = y * math.sin(eps) + z * math.cos(eps)
            return math.degrees(math.atan2(ye, x)) % 360, math.degrees(math.asin(ze)), f"{a}/{b} ECL={ecl}"
    return None, None, "NO POSITION"


def px_dist(px, e):
    """d = 1/pi ; sigma = half[1/(pi-s) - 1/(pi+s)] ; mas -> kpc -> pc"""
    if px is None or e is None or not (px > 0) or not (px - e > 0):
        return None, None
    return 1e3 / px, 0.5 * (1e3 / (px - e) - 1e3 / (px + e))


def gedm(rows):
    """rows: list of (gl_deg, gb_deg, dm). Real YMW16 + NE2001 via pygedm in a private env."""
    code = (
        "import sys,json\n"
        # pygedm 3.3.0's unrelated halo module (yt2020) calls scipy.integrate.simps, removed in
        # scipy >= 1.14; alias it so the package imports. YMW16 / NE2001 code is untouched.
        "import scipy.integrate as si\n"
        "if not hasattr(si,'simps'): si.simps=si.simpson\n"
        "import pygedm\n"
        "rows=json.load(sys.stdin)\nout=[]\n"
        "for gl,gb,dm in rows:\n"
        "    y=pygedm.dm_to_dist(gl,gb,dm,method='ymw16')[0].to('pc').value\n"
        "    n=pygedm.dm_to_dist(gl,gb,dm,method='ne2001')[0].to('pc').value\n"
        "    out.append([float(y),float(n)])\n"
        "json.dump({'version':pygedm.__version__,'out':out},sys.stdout)\n")
    r = subprocess.run([GEDM_PY, "-c", code], input=json.dumps(rows), capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError("pygedm helper failed: " + r.stderr[-800:])
    j = json.loads(r.stdout[r.stdout.index("{"):])
    return j["version"], j["out"]


def fmt(x, nd=3):
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return ""
    return f"{x:.{nd}f}" if isinstance(x, float) else str(x)


def stats(label, s):
    s = np.asarray(s, float)
    s = s[np.isfinite(s)]
    log(f"{label}: n={len(s)}  min={s.min():.3g}  p10={np.percentile(s, 10):.4g}  median={np.median(s):.4g} pc ;"
        f"  <=0.3:{(s <= 0.3).sum()}  <=1:{(s <= 1).sum()}  <=3:{(s <= 3).sum()}  <=10:{(s <= 10).sum()}  <=30:{(s <= 30).sum()}")


def main():
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    assert len(NAMES) == 135 and len(set(NAMES)) == 135
    assert all(k in NAMES for k in TABLE), [k for k in TABLE if k not in NAMES]
    log(f"checked table rows: {len(TABLE)} (all in the 135)")

    # ATNF catalogue (cross-check for all; fallback position/DM where no par file exists)
    atnf, atnf_ver = None, "unavailable"
    try:
        import psrqpy
        q = psrqpy.QueryATNF(params=["JNAME", "RAJD", "DECJD", "DM", "DIST_DM", "DIST_DM1"], checkupdate=False)
        atnf = q.pandas.set_index("JNAME")
        atnf_ver = f"ATNF psrcat v{q.get_version} via psrqpy {psrqpy.__version__}"
    except Exception as ex:  # noqa
        log("ATNF unavailable:", ex)
    log("catalogue:", atnf_ver)

    recs = []
    for psr in NAMES:
        tag, path = find_par(psr)
        r = dict(psr=psr, tag=tag, par_file=path or "", px=None, pxe=None, dm=None, tres=None,
                 tspan=None, ntoa=None, red="", dm_src="par")
        if path:
            par = parse_par(path)
            nm = par.get("PSRJ", par.get("PSR", ("?", None)))[0]
            if nm not in (psr, BNAME.get(psr), psr[1:], (BNAME.get(psr) or "")[1:]):
                log(f"WARNING name mismatch {psr}: par says {nm} ({path})")
            r["ra"], r["dec"], r["pos_how"] = position(par)
            if tag != "MDC1":  # MDC1 = simulated data set: keep position only
                if "PX" in par:
                    r["px"], r["pxe"] = fnum(par["PX"][0]), par["PX"][1]
                if "DM" in par:
                    r["dm"] = fnum(par["DM"][0])
                if "TRES" in par:
                    r["tres"] = fnum(par["TRES"][0])
                if "START" in par and "FINISH" in par:
                    r["tspan"] = (fnum(par["FINISH"][0]) - fnum(par["START"][0])) / 365.25
                if "NTOA" in par:
                    r["ntoa"] = int(float(par["NTOA"][0]))
                red = any(k in par for k in ("TNREDAMP", "TNREDGAM", "RNAMP", "RNIDX", "TNRNAMP", "TNRNGAM"))
                white = any(k.startswith(("EFAC", "T2EFAC", "TNEF", "EQUAD", "T2EQUAD", "TNEQ", "TNGLOBALEF", "ECORR"))
                            for k in par)
                noisef = None
                if tag == "EPTA2":
                    nf = os.path.join(EPTA_NOISE, psr + "_noise.json")
                    if os.path.exists(nf):
                        noisef = json.load(open(nf))
                        red = red or any("red_noise" in k for k in noisef)
                        white = True
                # 1 = red-noise params present; 0 = a noise model is present but has no red term;
                # blank = par file carries no noise model at all (nothing to read)
                r["red"] = "1" if red else ("0" if white else "")
        else:
            r["ra"] = r["dec"] = None
            r["pos_how"] = "NO PAR FILE"
        a = atnf.loc[psr] if (atnf is not None and psr in atnf.index) else None
        r["atnf"] = a
        if r["ra"] is None and a is not None:
            r["ra"], r["dec"] = float(a["RAJD"]), float(a["DECJD"])
            r["pos_how"] = "ATNF RAJD/DECJD"
            r["par_file"] = f"NONE ({atnf_ver}: position and DM)"
        if r["dm"] is None and a is not None and np.isfinite(a["DM"]):
            r["dm"], r["dm_src"] = float(a["DM"]), "ATNF"
        recs.append(r)

    nopos = [r["psr"] for r in recs if r["ra"] is None]
    log("pulsars with NO position:", nopos or "none")

    # Galactic coordinates + DM distances
    sc = SkyCoord([r["ra"] for r in recs] * u.deg, [r["dec"] for r in recs] * u.deg, frame="icrs").galactic
    rows = [(float(sc.l.deg[i]), float(sc.b.deg[i]), float(r["dm"])) for i, r in enumerate(recs)]
    ver, out = gedm(rows)
    dm_pkg = f"pygedm {ver}"
    log("DM distances:", dm_pkg, "(dm_to_dist, method='ymw16' and 'ne2001'), env", os.path.dirname(os.path.dirname(GEDM_PY)))
    for r, (y, n) in zip(recs, out):
        r["ymw"], r["ne"] = y, n

    # cross-checks against ATNF
    log("\n== cross-check vs ATNF (position sep arcsec, DM, YMW16, NE2001) -- outliers only ==")
    seps = []
    for r in recs:
        a = r["atnf"]
        if a is None:
            log(f"  {r['psr']}: not in ATNF")
            continue
        sep = SkyCoord(r["ra"] * u.deg, r["dec"] * u.deg).separation(SkyCoord(a["RAJD"] * u.deg, a["DECJD"] * u.deg)).arcsec
        seps.append(sep)
        dy = r["ymw"] / (1e3 * a["DIST_DM"]) if np.isfinite(a["DIST_DM"]) and a["DIST_DM"] > 0 else np.nan
        dn = r["ne"] / (1e3 * a["DIST_DM1"]) if np.isfinite(a["DIST_DM1"]) and a["DIST_DM1"] > 0 else np.nan
        if sep > 2.0 or abs(r["dm"] - a["DM"]) > 0.05 * a["DM"] or not (0.97 < dy < 1.03) or not (0.9 < dn < 1.1):
            log(f"  {r['psr']:11s} sep={sep:7.3f}\"  DM {r['dm']:.4f} vs {a['DM']:.4f}  YMW16 {r['ymw']:.0f} vs {1e3*a['DIST_DM']:.0f}"
                f"  NE2001 {r['ne']:.0f} vs {1e3*a['DIST_DM1']:.0f} pc")
    log(f"  position separation vs ATNF: median {np.median(seps):.3f}\", max {np.max(seps):.3f}\" (no epoch propagation)")

    # ---------------- distance rules ----------------
    tensions, superseded, rule2, low_snr_rule2 = [], [], [], []
    for r in recs:
        psr = r["psr"]
        r["pd"], r["ps"] = px_dist(r["px"], r["pxe"])
        t = TABLE.get(psr)
        lab = SRC_LABEL.get(r["tag"], "")
        if t:
            td, ts = float(t["dist_pc"]), float(t["sigma_d_pc"])
            r.update(d=td, s=ts, method=t["method"], source=t["source"], rule="1")
            if r["ps"] is not None and r["ps"] < ts:
                nsig = abs(r["pd"] - td) / math.hypot(r["ps"], ts)
                info = (psr, td, ts, r["pd"], r["ps"], nsig, r["px"], r["pxe"], r["tag"], t["flag"])
                if t["flag"] == "MPTA-par-supersedes":
                    r.update(d=r["pd"], s=r["ps"], method="timing parallax", source=lab, rule="2")
                    superseded.append(info)
                elif nsig <= 2.0:
                    r.update(d=r["pd"], s=r["ps"], method="timing parallax", source=lab, rule="2")
                    rule2.append(info)
                else:
                    tensions.append(info)
                if r["rule"] == "2" and r["px"] / r["pxe"] < 3:
                    low_snr_rule2.append(info)
        elif r["ps"] is not None and r["px"] / r["pxe"] >= 3.0:
            r.update(d=r["pd"], s=r["ps"], method="timing parallax", source=lab, rule="3")
        else:
            r.update(d=r["ymw"], s=0.2 * r["ymw"], method="DM (YMW16)",
                     source=f"{dm_pkg} YMW16; DM from {'par file' if r['dm_src']=='par' else 'ATNF psrcat'}", rule="4")

    # ---------------- write CSV ----------------
    cols = ["psr", "ra_deg", "dec_deg", "dist_pc", "sigma_d_pc", "method", "source", "rule", "par_px_mas",
            "par_px_err_mas", "par_px_dist_pc", "par_px_sigma_d_pc", "dm", "ymw16_dist_pc", "ne2001_dist_pc",
            "white_rms_us", "tspan_yr", "n_toa", "red_noise_flag", "par_file"]
    with open(OUT_CSV, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(cols)
        for r in recs:
            w.writerow([r["psr"], f"{r['ra']:.7f}", f"{r['dec']:.7f}", fmt(float(r["d"]), 2), fmt(float(r["s"]), 2),
                        r["method"], r["source"], r["rule"], fmt(r["px"], 5), fmt(r["pxe"], 5), fmt(r["pd"], 2),
                        fmt(r["ps"], 2), fmt(r["dm"], 5), fmt(r["ymw"], 1), fmt(r["ne"], 1), fmt(r["tres"], 3),
                        fmt(r["tspan"], 3), fmt(r["ntoa"]), r["red"], r["par_file"]])
    log(f"\nwrote {OUT_CSV} ({len(recs)} rows)")

    # ---------------- report ----------------
    from collections import Counter
    log("\n== par-file source ==")
    c = Counter(r["tag"] or "NONE(ATNF)" for r in recs)
    for k, v in c.items():
        log(f"  {k}: {v}   {' '.join(r['psr'] for r in recs if (r['tag'] or 'NONE(ATNF)') == k) if k != 'MPTA6' else ''}")
    log("  B-name mappings used:", {k: os.path.basename(r["par_file"]) for r in recs for k in [r["psr"]] if k in BNAME})
    log("  position keys:", dict(Counter(r["pos_how"] for r in recs)))
    log("  DM taken from ATNF (par has none / no par):", [r["psr"] for r in recs if r["dm_src"] == "ATNF"])

    log("\n== pulsars by rule ==", dict(sorted(Counter(r["rule"] for r in recs).items())))
    for k in "234":
        log(f"  rule {k}:", " ".join(f"{r['psr']}[{r['tag'] or 'ATNF'}]" for r in recs if r["rule"] == k))
    log("  rule-3 rows from UNRELEASED NG20 par:", [r["psr"] for r in recs if r["rule"] in "23" and r["tag"] == "NG20"])

    log("\n== sigma_d statistics ==")
    stats("ipta_array (135)", [r["s"] for r in recs])
    stats("checked table alone (57)", [float(t["sigma_d_pc"]) for t in TABLE.values()])
    cen = [float(x["sigma_d_now_pc"]) for x in csv.DictReader(open(CENSUS)) if x["sigma_d_now_pc"].strip()]
    stats("job45 census sigma_d_now_pc", cen)

    log("\n== par-file parallax implying sigma_d < 10 pc ==")
    for r in recs:
        if r["ps"] is not None and r["ps"] < 10:
            log(f"  {r['psr']} [{r['tag']}] PX={r['px']:.4f}+-{r['pxe']:.4f} mas -> d={r['pd']:.1f} +- {r['ps']:.2f} pc ;"
                f" adopted {r['d']:.1f} +- {r['s']:.2f} (rule {r['rule']})")

    def show(title, L):
        log(f"\n== {title} ({len(L)}) ==")
        for (p, td, ts, pd, ps, ns, px, pxe, tag, flag) in L:
            log(f"  {p} [{tag}] table {td:.1f}+-{ts:.1f}  par {pd:.1f}+-{ps:.1f} pc (PX {px:.3f}+-{pxe:.3f}, {px/pxe:.1f} sig)"
                f"  diff {ns:.2f} sigma  flag={flag or '-'}")
    show("TENSIONS: par tighter than table but > 2 sigma away (table kept)", tensions)
    show("rule 2: par tighter and within 2 sigma (par used)", rule2)
    show("MPTA-par-supersedes rows replaced by par (no agreement test)", superseded)
    kept = [p for p, t in TABLE.items() if t["flag"] == "MPTA-par-supersedes" and p not in [x[0] for x in superseded]]
    log("  supersedes rows NOT replaced (par not tighter / PX unusable):", kept)
    show("rule-2 replacements whose par parallax is below 3 sigma", low_snr_rule2)

    log("\n== blanks ==")
    for k, n in (("tres", "white_rms_us"), ("tspan", "tspan_yr"), ("ntoa", "n_toa")):
        log(f"  {n}: {sum(r[k] is None for r in recs)} blank")
    log(f"  red_noise_flag: {sum(r['red'] == '' for r in recs)} blank, {sum(r['red'] == '1' for r in recs)} = 1,"
        f" {sum(r['red'] == '0' for r in recs)} = 0")
    log(f"  par_px: {sum(r['px'] is None for r in recs)} blank; par_px_dist: {sum(r['pd'] is None for r in recs)} blank")

    # MPTA par-file caveat: are the PX errors from a fit with a noise model?
    chi = []
    for r in recs:
        if r["tag"] == "MPTA6":
            p = parse_par(r["par_file"])
            if "CHI2R" in p:
                chi.append(fnum(p["CHI2R"][0]))
    if chi:
        log(f"\n== MPTA6 par CHI2R (no noise model in these files): median {np.median(chi):.1f},"
            f" min {np.min(chi):.1f}, max {np.max(chi):.1f}, n>2: {(np.array(chi) > 2).sum()}/{len(chi)} ==")

    os.makedirs(os.path.dirname(LOG), exist_ok=True)
    with open(LOG, "w") as f:
        f.write("\n".join(_log_lines) + "\n")


if __name__ == "__main__":
    main()
