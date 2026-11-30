# T2: job58a_heatmap.py, "grid" mode restricted to N_s = 12 (same cell() calls, same seeds); result to accre_logs/t2_heat_grid_Ns12.npz
import os, sys, time
sys.path.insert(0, os.environ["HSYMT_ROOT"]+"/wheel_hasasia_examples")
import numpy as np, multiprocessing as mp
import job58a_heatmap as H
if __name__ == "__main__":
    t0 = time.time(); Ns = 12
    with mp.get_context("fork").Pool(int(sys.argv[1])) as pool:
        R = pool.map(H.cell, [(Ns, x, b, H.NREAL, 0) for b in H.BS for x in H.XS], chunksize=2)
    G = {f"{k}|{Ns}": np.array([r[k] for r in R], float).reshape(20, 20) for k in R[0]}
    np.savez("accre_logs/t2_heat_grid_Ns12.npz", XS=H.XS, BS=H.BS, **G); print(f"N_s = 12 grid done, {time.time()-t0:.0f} s")
