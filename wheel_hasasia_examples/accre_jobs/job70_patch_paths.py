# Job 70: route the Job 66 chain to another output folder, sky set and analysis folder through environment variables.
# With none of them set every script behaves exactly as before (paper_v2, job66_data/holo_ng15, job57_data/holo_heavy, an_ng, figsel_ng.json).
#   HSYMT_PAPER      folder under PAPER_figures/ (default paper_v2)          JOB66_NG_DIR     the -2.18 sky set (default job66_data/holo_ng15)
#   JOB66_HEAVY_DIR  the heavy sky set (default job57_data/holo_heavy)       JOB66_SFX        suffix of an_ng/, figsel_ng.json, fig_sel_ng.json, amp_<name>.json
# Run once: python accre_jobs/job70_patch_paths.py   (literal replacements, line count unchanged; every file compiled afterwards)
import py_compile
E = '__import__("os").environ.get'
R = [('+ "/PAPER_figures/paper_v2/")', f'+ "/PAPER_figures/" + {E}("HSYMT_PAPER", "paper_v2") + "/")'),
     ('("paper_v2/" if NG', f'({E}("HSYMT_PAPER", "paper_v2")+"/" if NG'),
     ('WD+"/job66_data/holo_ng15"', f'WD+"/"+{E}("JOB66_NG_DIR", "job66_data/holo_ng15")'),
     ('dict(dir="job66_data/holo_ng15"', f'dict(dir={E}("JOB66_NG_DIR", "job66_data/holo_ng15")'),
     ('"heavy": dict(dir="job57_data/holo_heavy")', f'"heavy": dict(dir={E}("JOB66_HEAVY_DIR", "job57_data/holo_heavy"))'),
     ('"job66_data/an_ng/', f'"job66_data/an_ng"+{E}("JOB66_SFX", "")+"/'),
     ('"job66_data/an_ng",', f'"job66_data/an_ng"+{E}("JOB66_SFX", ""),'),
     ('"job66_data/figsel_ng.json"', f'"job66_data/figsel_ng"+{E}("JOB66_SFX", "")+".json"'),
     ('"job66_data/fig_sel_ng.json"', f'"job66_data/fig_sel_ng"+{E}("JOB66_SFX", "")+".json"'),
     ('f"job66_data/amp_{k}.json"', f'f"job66_data/amp_{{k}}{{{E}(\'JOB66_SFX\', \'\')}}.json"'),
     ('"job66_data/amp_main.json"', f'"job66_data/amp_main"+{E}("JOB66_SFX", "")+".json"')]
FILES = "job66_analysis job66_figsel job66_fig job66_hist job66_ngtable job66_oldtable job66_interim job66_run job62_stack job68_deep".split()
for f in FILES:
    s = open(f+".py").read(); n0 = s.count("\n"); tot = 0
    for a, b in R:
        if f != "job66_run" and "heavy" in a: continue
        tot += s.count(a); s = s.replace(a, b)
    assert s.count("\n") == n0; open(f+".py", "w").write(s); py_compile.compile(f+".py", doraise=True); print(f"{f}.py: {tot} replacements")
