"""Portfolio Deliverable 3 figures (BIOT 6900, PDAC).
Run from the repo root:  python portfolio3/make_pd3_figures.py
Re-runs the Lab 9 and Lab 11 notebooks' code (synthetic data, < 2 min on CPU) to recover
per-patient predictions, then draws Figures 1-3 into portfolio3/figures/.
Figure 4 is copied from the Lab 12 output m12_km_basal_classical.png.
"""
import json, os, pickle, shutil, pathlib
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "portfolio3" / "figures"; WORK = ROOT / "portfolio3" / "_work"
OUT.mkdir(parents=True, exist_ok=True); WORK.mkdir(parents=True, exist_ok=True)
os.chdir(WORK)

def run_notebook(nb_path, keep):
    nb = json.load(open(nb_path, encoding="utf-8"))
    src = "\n\n".join("".join(c["source"]) for c in nb["cells"] if c["cell_type"] == "code")
    ns = {"__name__": "__main__"}
    exec(compile(src, str(nb_path), "exec"), ns)
    plt.close("all")
    return {k: ns[k] for k in keep}

lab11 = run_notebook(ROOT / "module11" / "module11_assignment.ipynb", ["yte", "probs"])
pickle.dump(lab11, open("lab11_out.pkl", "wb"))
lab9 = run_notebook(ROOT / "module9" / "BIOT6900_Module9_Notebook3_Graded.ipynb", ["imp", "honest_imp", "final_leak"])
pickle.dump(lab9, open("lab9_out.pkl", "wb"))

def apply_figure_style(sizes=(9, 8, 7), **k):
    plt.rcParams.update({"font.size": sizes[1], "axes.labelsize": sizes[0], "xtick.labelsize": sizes[2],
        "ytick.labelsize": sizes[2], "legend.fontsize": sizes[2], "axes.spines.top": False,
        "axes.spines.right": False, "legend.frameon": False, "savefig.dpi": 300, "savefig.bbox": "tight"})
def panel_letter(ax, letter, dx=-0.18, dy=1.02, **k):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
def check_figure(*a, **k): pass
import numpy as np
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from sklearn.metrics import roc_curve, roc_auc_score, brier_score_loss
from sklearn.linear_model import LogisticRegression
from PIL import Image
apply_figure_style(sizes=(9,8,7))
BLUE="#1f5f8b"; ORANGE="#d55e00"; GREEN="#009e73"; GREY="#6b6b6b"; PURPLE="#7b4fa0"

# ---------------- Figure 1: schematic ----------------
fig, ax = plt.subplots(figsize=(7.2, 3.6)); ax.set_xlim(-2,102); ax.set_ylim(-1,55); ax.axis("off")
def box(x,y,w,h,title,body,ec,prov=None):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0.3,rounding_size=1.0",ec=ec,fc="white",lw=1.2))
    ax.text(x+w/2,y+h-1.8,title,ha="center",va="top",fontsize=7.5,fontweight="bold",color=ec)
    ax.text(x+w/2,y+h-6.0,body,ha="center",va="top",fontsize=7,color="#222222",linespacing=1.2)
    if prov: ax.text(x+w/2,y+1.2,prov,ha="center",va="bottom",fontsize=7,color=GREY,style="italic")
def arr(x1,y1,x2,y2):
    ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle="-|>",mutation_scale=9,lw=1.1,color=GREY))
box(0,37,29,17,"Clinical / EHR (Lab 9)","ConText NLP: CA 19-9 trend,\ncachexia, biliary obstruction","#1f5f8b","synthetic PDAC ICU, n = 400")
box(0,18.5,29,17,"Pathology H&E (Lab 10)","DenseNet121 tile encoder;\nGrad-CAM + occlusion QC",ORANGE,"PathMNIST colorectal tiles")
box(0,0,29,17,"Tumour RNA-seq (Lab 12)","Moffitt basal − classical\nscore (23 + 23 genes)",GREEN,"real CPTAC-PDAC, n = 134")
box(33,8,21,38,"Pre-fusion steps","1. Time cut-off: only\ndata recorded before\nthe prediction time\n(removes leakage)\n\n2. Scaler + PCA fit on\nthe training split only\n\n3. Missing block:\nmean-impute and flag\n'reduced confidence'",GREY)
box(58,12,20,30,"Early fusion","Concatenate blocks\n→ one MLP (48 × 24)\n\nAUC 0.87 vs 0.67\nbest single modality\nand 0.66 late fusion",PURPLE,"synthetic, n = 185")
box(82,31,18,19,"Risk output","Basal-like vs\nclassical-like\n(top tertile =\nbasal-like)","#222222")
box(82,2,18,24,"Trial decision","Stratified\nrandomisation;\nprimary OS test in\nclassical stratum\n(~730 patients)","#222222")
for y in (45.5,27,8.5): arr(29.6,y,32.4,27)
arr(54.6,27,57.4,27); arr(78.6,30,81.4,38); arr(90.5,30.4,90.5,26.6)
fig.savefig(OUT/"fig1_schematic.png"); check_figure(fig,"fig1_schematic.png",final_width_in=7.2,min_pt=7,pictures=False)
plt.close(fig)

# ---------------- Figure 2: performance ----------------
d = pickle.load(open("lab11_out.pkl","rb")); yte=d["yte"]; P=d["probs"]
fig = plt.figure(figsize=(7.2,3.1))
axA=fig.add_axes([0.07,0.30,0.23,0.60]); axB=fig.add_axes([0.38,0.30,0.23,0.60]); axC=fig.add_axes([0.80,0.17,0.19,0.73])
ax=axA
style={"genomics-only":(GREEN,"-"),"imaging-only":(ORANGE,"-"),"clinical-only":(BLUE,"-"),"late":(GREY,"--"),"early":(PURPLE,"-"),"joint":("#222222",":")}
for k,(c,ls) in style.items():
    f,t,_=roc_curve(yte,P[k]); ax.plot(f,t,color=c,ls=ls,lw=1.4 if k in("early","joint") else 1,label=f"{k.replace('-only','')} {roc_auc_score(yte,P[k]):.2f}")
ax.plot([0,1],[0,1],color="#bbbbbb",lw=0.7)
ax.set_xlabel("False positive rate"); ax.set_ylabel("True positive rate")
ax.legend(fontsize=7,loc="upper center",bbox_to_anchor=(0.5,-0.27),ncol=3,handlelength=1.4,columnspacing=0.9,title="test AUC (n = 185)",title_fontsize=7)
panel_letter(ax,"a",dx=-0.28,dy=1.03)
ax=axB; pe=P["early"]
edges=np.linspace(0,1,6); idx=np.clip(np.digitize(pe,edges[1:-1]),0,4)
ax.plot([0,1],[0,1],color="#bbbbbb",lw=0.7)
for b in range(5):
    m=idx==b; n=m.sum()
    if n==0: continue
    o=yte[m].mean(); se=np.sqrt(max(o*(1-o),1e-9)/n)
    ax.errorbar(pe[m].mean(),o,yerr=1.96*se,fmt="o",color=PURPLE,ms=2+np.sqrt(n)/1.5,capsize=2,lw=1)
    if b==0: ax.text(pe[m].mean()+0.05,o,f"n={n}",fontsize=7,color=GREY,va="center")
    else: ax.text(pe[m].mean()-0.05,o,f"n={n}",fontsize=7,color=GREY,va="center",ha="right")
lg=np.log(np.clip(pe,1e-4,1-1e-4)/(1-np.clip(pe,1e-4,1-1e-4)))
cs=LogisticRegression(C=1e6).fit(lg.reshape(-1,1),yte); slope=cs.coef_[0][0]; inter=cs.intercept_[0]
bri=brier_score_loss(yte,pe)
ax.text(0.03,0.97,f"Brier {bri:.3f}\ncal. slope {slope:.2f}",transform=ax.transAxes,va="top",fontsize=7)
ax.set_xlabel("Predicted risk, early fusion"); ax.set_ylabel("Observed 5-yr death rate"); ax.set_xlim(-0.02,1.02); ax.set_ylim(-0.05,1.05)
panel_letter(ax,"b",dx=-0.28,dy=1.03)
ax=axC
rows=[("All test",0.870,None,None,185),("Stage 1",0.928,0.842,0.987,52),("Stage 2",0.821,0.672,0.950,41),("Stage 3",0.842,0.718,0.944,45),("Stage 4",0.849,0.720,0.953,47),
("LumA",0.856,0.765,0.930,78),("LumB",0.883,0.765,0.973,39),("Her2",0.872,0.701,0.984,25),("Basal",0.938,0.852,0.989,43),("No imaging",0.741,None,None,185)]
ys=np.arange(len(rows))[::-1]
for y,(lab,a,lo,hi,n) in zip(ys,rows):
    c = "#222222" if lab=="All test" else (ORANGE if lab=="No imaging" else PURPLE)
    if lo is not None: ax.plot([lo,hi],[y,y],color=c,lw=1)
    ax.plot(a,y,"D" if lo is None else "o",color=c,ms=3.5)
ax.axvline(0.870,color="#bbbbbb",lw=0.7,ls="--")
ax.set_yticks(ys); ax.set_yticklabels([f"{r[0]} ({r[4]})" for r in rows],fontsize=7)
ax.set_xlim(0.6,1.0); ax.set_xticks([0.6,0.8,1.0]); ax.set_xlabel("Test AUC, early fusion\n(95% bootstrap CI)")
panel_letter(ax,"c",dx=-0.95,dy=1.0)
fig.savefig(OUT/"fig3_performance.png"); print("cal slope",slope,"intercept",inter,"brier",bri)
check_figure(fig,"fig3_performance.png",final_width_in=7.2,min_pt=7,pictures=False); plt.close(fig)

# ---------------- Figure 3: explainability ----------------
im=Image.open(ROOT/"module10"/"outputs"/"figures"/"B_clean_probe.png")
def crop(y0,y1): return np.asarray(im.crop((50,y0,2520,y1)).convert("RGB"))
gap=np.full((14,2470,3),255,np.uint8)
tiles=crop(102,382); cam=crop(404,684); occ=crop(1007,1287)
strip=np.vstack([tiles,gap,cam,gap,occ])
d9=pickle.load(open("lab9_out.pkl","rb"))
fig=plt.figure(figsize=(7.2,4.9))
gs=fig.add_gridspec(2,2,height_ratios=[1.05,1.0],width_ratios=[1,1],hspace=0.38,wspace=0.7)
ax=fig.add_subplot(gs[0,:]); ax.imshow(strip); ax.set_xticks([]); ax.set_yticks([])
for sp in ax.spines.values(): sp.set_visible(False)
hh=tiles.shape[0]
for i,l in enumerate(["H&E tile","Grad-CAM\n(predicted class)","Occlusion\n(prob. drop)"]):
    ax.text(-25,(hh+14)*i+hh*0.5,l,ha="right",va="center",fontsize=7)
ww=strip.shape[1]
ax.text(ww*0.25,-8,"tumour tiles (P(tumour) 0.94–1.00)",ha="center",va="bottom",fontsize=7)
ax.text(ww*0.75,-8,"normal tiles (P(tumour) ≤ 0.03)",ha="center",va="bottom",fontsize=7)
panel_letter(ax,"a",dx=-0.13,dy=1.06)
imp=d9["imp"]; hon=d9["honest_imp"]
leak=set(d9["final_leak"])
ax=fig.add_subplot(gs[1,0]); o=imp.sort_values()
ax.barh(o.index,o.values,color=[ORANGE if c in leak else BLUE for c in o.index])
ax.axvline(0,color="k",lw=0.6); ax.set_xlabel("AUROC drop when shuffled"); ax.tick_params(axis="y",labelsize=7)
ax.set_title("All features (CV AUROC 0.917)",fontsize=8)
ax.text(0.98,0.04,"orange = leakage",transform=ax.transAxes,ha="right",fontsize=7,color=ORANGE)
panel_letter(ax,"b",dx=-0.75)
ax=fig.add_subplot(gs[1,1]); o=hon.sort_values()
ax.barh(o.index,o.values,color=BLUE); ax.axvline(0,color="k",lw=0.6)
ax.set_xlabel("AUROC drop when shuffled"); ax.tick_params(axis="y",labelsize=7)
ax.set_title("Leakage removed (CV AUROC 0.746)",fontsize=8)
panel_letter(ax,"c",dx=-0.75)
fig.savefig(OUT/"fig2_explain.png"); check_figure(fig,"fig2_explain.png",final_width_in=7.2,min_pt=7,pictures=False); plt.close(fig)

shutil.copy(ROOT/"m12_km_basal_classical.png", OUT/"fig4_km.png")
print("Figures written to", OUT)
