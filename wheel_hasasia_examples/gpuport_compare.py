# Compare joint parts record by record:   python gpuport_compare.py A B      (A, B: two .pkl files, or two directories of joint_XXX.pkl)
import os, sys, glob, pickle
import numpy as np
sys.path.insert(0, (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"))
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import gpuport_common as GP
if __name__ == "__main__":
    A, B = sys.argv[1:3]
    pairs = [(A, B)] if os.path.isfile(A) else [(f, os.path.join(B, os.path.basename(f))) for f in sorted(glob.glob(os.path.join(A, "joint_*.pkl"))) if os.path.exists(os.path.join(B, os.path.basename(f)))]
    tot = dict(flags=0, flips=[], m=0.0, mrel=0.0, other=0.0, nrec=0, nw=0); otherfam = {}
    for a, b in pairs:
        ra, ia = pickle.load(open(a, "rb")); rb, ib = pickle.load(open(b, "rb"))
        import io, contextlib
        with contextlib.redirect_stdout(io.StringIO()): r = GP.compare(ra, rb)
        tot["nrec"] += len(ra); tot["flips"] += r["flips"]; tot["nw"] += sum(e["n"] for f, e in r["fam"].items() if f in ("w", "wb", "booked", "j_cap"))
        for f, e in r["fam"].items():
            if f == "m": tot["m"] = max(tot["m"], e["maxabs"]); tot["mrel"] = max(tot["mrel"], e["maxrel"])
            elif e["ndiff"] or e["nan_mismatch"]: otherfam[f] = max(otherfam.get(f, 0.0), e["maxrel"])
        print(f"{os.path.basename(a)}: records {len(ra)}, flags that differ {len(r['flips'])}, m max|diff| {r['fam'].get('m', {}).get('maxabs', 0):.1e}, "
              f"other families not bit-equal: {sorted(f for f, e in r['fam'].items() if f != 'm' and (e['ndiff'] or e['nan_mismatch']))}, keys on one side only: {r['missing'][:5]}", flush=True)
    print(f"TOTAL {len(pairs)} files, {tot['nrec']} records, {tot['nw']} flags compared, {len(tot['flips'])} differ {tot['flips'][:10]}; margins max|diff| {tot['m']:.2e} (max rel {tot['mrel']:.2e}); "
          f"other key families that are not bit-equal (max rel diff): {otherfam}")
    if os.path.isdir(A):       # ranking parts, if both directories hold them
        n = sw = 0; mx = 0.0; nd = 0
        for f in sorted(glob.glob(os.path.join(A, "stat_*.pkl"))):
            g = os.path.join(B, os.path.basename(f))
            if not os.path.exists(g): continue
            a = pickle.load(open(f, "rb"))[1][0]; b = pickle.load(open(g, "rb"))[1][0]; n += 1
            same_c = np.array_equal(a["cand"], b["cand"]); same_o = same_c and np.array_equal(np.argsort(a["arr_opt"]), np.argsort(b["arr_opt"]))
            cnt = (int((a["arr_bg"] >= 3).sum()), int((a["arr_opt"] >= 3).sum())) == (int((b["arr_bg"] >= 3).sum()), int((b["arr_opt"] >= 3).sum()))
            rel = float(np.max(np.abs(a["arr_opt"]-b["arr_opt"])/b["arr_opt"])) if same_c else np.nan; mx = max(mx, rel); sw += (not same_o); nd += (not cnt)
            if not same_o and same_c:
                oa = np.argsort(a["arr_opt"])[::-1]; ob = np.argsort(b["arr_opt"])[::-1]; pos = np.where(oa != ob)[0]
                print(f"{os.path.basename(f)}: rank order differs at rank positions (0 = loudest) {pos[:12].tolist()}", flush=True)
            print(f"{os.path.basename(f)}: candidates equal {same_c}, rank order (arr_opt) equal {same_o}, det/detopt counts equal {cnt}, arr_opt max rel diff {rel:.1e}", flush=True)
        if n: print(f"RANKING {n} skies: rank order differs in {sw}, det/detopt counts differ in {nd}, arr_opt max rel diff {mx:.1e}")
