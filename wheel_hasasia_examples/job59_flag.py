# ================= JOB 59 -- mark the par files with reduced chi^2 above 2 in PAPER_figures/ipta_array.csv =================
# Adds two columns (run again after job58b_array.py, which does not write them): par_chi2r (CHI2R of the par file the row
# points to, blank if the file has none) and par_chi2r_gt2 (1 if it is a MeerKAT 6-year refit with CHI2R > 2, else 0).
# Then lists the flagged pulsars among the 30 tightest priors with the sigma_d each would have if its parallax error were
# multiplied by sqrt(CHI2R) (same formula as job58b_array.px_dist).  Nothing is changed in dist_pc or sigma_d_pc.
import csv, os, sys
import numpy as np
os.chdir((__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples")); sys.path.insert(0, ".")
import job58b_array as A
CSV = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/ipta_array.csv")
R = list(csv.DictReader(open(CSV))); cols = [c for c in R[0].keys() if c not in ("par_chi2r", "par_chi2r_gt2")]
for r in R:
    r["par_chi2r"] = ""; r["par_chi2r_gt2"] = "0"
    if r["par_file"] and os.path.exists(r["par_file"]):
        p = A.parse_par(r["par_file"])
        if "CHI2R" in p:
            c = A.fnum(p["CHI2R"][0]); r["par_chi2r"] = f"{c:.3f}"
            if "partim_real/tdb" in r["par_file"] and c > 2: r["par_chi2r_gt2"] = "1"
with open(CSV, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols+["par_chi2r", "par_chi2r_gt2"]); w.writeheader(); w.writerows(R)
fl = [r for r in R if r["par_chi2r_gt2"] == "1"]; have = [r for r in R if r["par_chi2r"]]
print(f"rows {len(R)}; par files with CHI2R {len(have)}; MeerKAT refits flagged (CHI2R > 2): {len(fl)}")
print("flagged:", ", ".join(f"{r['psr']} ({float(r['par_chi2r']):.1f}, rule {r['rule']})" for r in sorted(fl, key=lambda r: -float(r["par_chi2r"]))))
order = sorted(R, key=lambda r: float(r["sigma_d_pc"])); rank = {r["psr"]: k+1 for k, r in enumerate(order)}; s30 = float(order[29]["sigma_d_pc"])
print(f"\n30th tightest prior: {s30:.1f} pc.  Flagged pulsars among the 30 tightest:")
out = []
for r in order[:30]:
    if r["par_chi2r_gt2"] != "1": continue
    c = float(r["par_chi2r"]); px = float(r["par_px_mas"]) if r["par_px_mas"] else None; e = float(r["par_px_err_mas"]) if r["par_px_err_mas"] else None
    d2, s2 = A.px_dist(px, e*np.sqrt(c)) if (px and e) else (None, None)
    uses_par = r["rule"] in ("2", "3"); t = A.TABLE.get(r["psr"]) if hasattr(A, "TABLE") else None
    new = (s2 if s2 is not None else float("nan")) if uses_par else float(r["sigma_d_pc"]); note = "prior comes from the par file" if uses_par else ("prior comes from the checked table: unchanged" if r["rule"] == "1" else "prior comes from the dispersion measure: unchanged")
    if r["rule"] == "2" and t is not None and s2 is not None and s2 >= float(t["sigma_d_pc"]): new = float(t["sigma_d_pc"]); note = f"inflated par error {s2:.1f} pc is no longer tighter than the table ({float(t['sigma_d_pc']):.1f} pc): rule 2 would fall back to the table"
    newrank = 1+sum(float(x["sigma_d_pc"]) < new for x in R if x["psr"] != r["psr"])
    out.append([r["psr"], rank[r["psr"]], r["rule"], f"{c:.2f}", r["sigma_d_pc"], f"{s2:.2f}" if s2 is not None else "", f"{new:.2f}", newrank, note])
    print("   " + " | ".join(str(x) for x in out[-1]))
with open((__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/job59_flagged_pars.csv"), "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["psr", "rank_by_sigma_d", "rule", "par_chi2r", "sigma_d_pc_used", "par_sigma_d_pc_if_px_err_times_sqrt_chi2r", "sigma_d_pc_if_inflated", "rank_if_inflated", "note"]); w.writerows(out)
