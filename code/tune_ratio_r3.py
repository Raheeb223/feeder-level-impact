"""Revision 3: tune the ratio planner (qE, qD) on the validation garages with the rules of analyse_r2.tune
(UNC reference from runs_r2/val_*). Writes results/v2/tuning_validation_r3.csv and tuning_choice_r3.json."""
import sys, json, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyse_r2 as A
R3 = A.R("results", "v2", "runs_r3")
U0 = np.mean([A.J(f"val_g{g}_UNC")["unserved_kWh"] for g in A.VAL]); I0 = np.mean([A.after(f"val_g{g}_UNC") for g in A.VAL])
rows = []; best = {"U": (np.inf, None), "B": (np.inf, None)}
for e in (0.5, 0.9, 0.98, 0.99):
    for q in (0.005, 0.02, 0.1, 0.5):
        n = lambda g: f"val_g{g}_RATIO_qE{e}_qD{q}"
        u = np.mean([A.J(n(g), R3)["unserved_kWh"] for g in A.VAL]); i = np.mean([A.after(n(g), R3) for g in A.VAL])
        sc = {"U": u, "B": u / U0 + i / I0}
        rows.append(dict(strategy="RATIO", qE=e, qD=q, U_mean=u, In_after_mean=i, score_B=sc["B"]))
        for r in sc:
            if sc[r] < best[r][0] - 1e-12: best[r] = (sc[r], dict(qE=e, qD=q))
pd.DataFrame(rows).to_csv(A.R("results", "v2", "tuning_validation_r3.csv"), index=False)
ch = {r: {"RATIO": best[r][1]} for r in best}
json.dump(ch, open(A.R("results", "v2", "tuning_choice_r3.json"), "w"), indent=1)
print(pd.DataFrame(rows).round(3).to_string()); print(ch)
