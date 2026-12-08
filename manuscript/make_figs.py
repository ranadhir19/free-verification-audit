import json, pathlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
base = pathlib.Path("/home/hatch/workspace/goals/10-journal-papers-submitted-to-good-journals/hidden_files/free_verification_work/rebuild/results")
out = pathlib.Path("/home/hatch/workspace/goals/10-journal-papers-submitted-to-good-journals/hidden_files/free_verification_work/fv_e2_2026-11-23/figures")
def load(n): return json.loads((base/n).read_text())
bar, t4, t5, t6, t7, t8 = load("bar.json"), load("table4.json"), load("table5.json"), load("table6.json"), load("table7.json"), load("table8.json")
# Fig1: bits by constraint (finite only), sorted
items=[]
for k,v in t4["rows"].items():
    if v["bits"]==v["bits"]: items.append((f"Relational: {k}", v["bits"]))
for k,v in t6.items(): items.append((f"Rule: {k}", v["bits"]))
items.append(("Holdout: structure only (honest)", t7["structure_only"]["honest"]["bits"]))
items.append(("Holdout: structure+target (honest)", t7["structure_target"]["honest"]["bits"]))
items.sort(key=lambda x:x[1])
fig,ax=plt.subplots(figsize=(8,5.2))
cols=["#b03030" if b<0 else "#1f6f4a" for b in [x[1] for x in items]]
ax.barh([x[0] for x in items],[x[1] for x in items],color=cols)
ax.axvline(0,color="black",lw=0.8); ax.set_xlabel("Bits (Lemma 1 accounting; negative = harmful constraint)")
ax.set_title("Figure 1. Constraint value in bits, by family (deposited Tables 4, 6, 7)")
plt.tight_layout(); plt.savefig(out/"fig1_constraint_bits.pdf"); plt.savefig(out/"fig1_constraint_bits.png",dpi=150); plt.close()
# Fig2: kappa sweep
ks=sorted(bar["kappa_sweep"].items(), key=lambda kv: float(kv[0]))
fig,ax=plt.subplots(figsize=(6.5,4))
ax.plot([float(k) for k,_ in ks],[v["bits"] for _,v in ks],marker="o")
ax.axhline(bar["static"]["bits"],ls="--",color="gray",label=f"Static bar (kappa=0): {bar['static']['bits']:.3f} bits")
ax.set_xlabel("kappa (imported schedule parameter)"); ax.set_ylabel("Bits"); ax.legend()
ax.set_title("Figure 2. Bar sensitivity over kappa (deposited bar.json kappa_sweep)")
plt.tight_layout(); plt.savefig(out/"fig2_kappa_sweep.pdf"); plt.savefig(out/"fig2_kappa_sweep.png",dpi=150); plt.close()
# Fig3: Table8 intervals for rules + headline quantities with finite CIs
rows=[]
for k in ["potent_ge1","tgt_hr_ge70","rule_ro5","rule_mw","rule_qed","rule_veber"]:
    v=t8[k]
    if v["bits"]==v["bits"] and v["bits_lo"]==v["bits_lo"]:
        rows.append((k, v["bits"], v["bits_lo"], v["bits_hi"]))
fig,ax=plt.subplots(figsize=(7.5,4))
for i,(k,b,lo,hi) in enumerate(rows):
    ax.errorbar(b,i,xerr=[[b-lo],[hi-b]],fmt="o",capsize=3)
ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows]); ax.axvline(0,color="black",lw=0.8)
ax.set_xlabel("Bits with edge-level 95% interval (deposited table8.json)")
ax.set_title("Figure 3. Headline bits with 95% intervals")
plt.tight_layout(); plt.savefig(out/"fig3_intervals.pdf"); plt.savefig(out/"fig3_intervals.png",dpi=150); plt.close()
print("fig1 items", len(items)); print("fig2 points", [(k,round(v['bits'],3)) for k,v in ks]); print("fig3 rows", rows)
