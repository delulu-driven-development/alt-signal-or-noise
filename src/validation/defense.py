"""Rebuild the notebook evidence panels from the current run, without exporting read IDs."""
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd

from src.shared.figures import blue, export, ink, orange, style, teal
from src.shared.inputs import root, out

S = root / "results/main_summary"
ML = root / "results/ml"
CASES = [
    ("B399", "chr2", 212652763, -1, "Recurring directional noise"),
    ("VP_4251", "chr10", 89720811, 1, "Compatible with heterozygosity"),
    ("B340", "chr3", 178916856, -1, "Somatic candidate · low confidence"),
    ("B345", "chr13", 28608335, -1, "Strong signal · origin unresolved"),
]


def save(fig, name):
    export(fig, "defense", name)


def directions():
    r = pd.read_table(S / "regions.tsv").dropna(subset=["primary_rank", "forward_median", "reverse_median"])
    f, (a,b) = plt.subplots(1,2,figsize=(12,5.4),layout="constrained")
    a.plot([0,1],[0,1],ls=":", color=ink)
    for lo, hi, color in [(3,3,blue),(4,5,teal),(6,14,orange)]:
        z = r[r.length.between(lo,hi)]
        a.scatter(z.forward_median,z.reverse_median,s=8+2*np.sqrt(z.median_depth),alpha=.55,
                  label={3:"3 bp",4:"4–5 bp",6:"6+ bp"}[lo],color=color,edgecolors="none")
    a.set(xlabel="Forward median",ylabel="Reverse median",title="Directional disagreement")
    a.legend(loc="center right")
    a.xaxis.set_major_formatter(PercentFormatter(1))
    a.yaxis.set_major_formatter(PercentFormatter(1))
    for name, xy in [("ERBB4",(.62,.08)),("PDGFRA",(.09,.89)),("STK11",(.27,.77))]:
        row = r[r.gene==name].nlargest(1,"strand_gap").iloc[0]
        a.annotate(name,(row.forward_median,row.reverse_median),xy,arrowprops=dict(arrowstyle="-",color=ink))
    e = pd.read_table(S / "rank_context.tsv").nsmallest(8,"excess_rank").iloc[::-1]
    b.barh(range(len(e)),100*e.excess,color=np.where(e.strand_gap>.2,orange,teal))
    b.set_yticks(range(len(e)),[f"{x.gene} {x.base}{x.length} · {x.start+1:,}" for x in e.itertuples()])
    b.set(title="Excess over same-length median",xlabel="Percentage points   ·   orange = strand gap >20 pp")
    b.bar_label(b.containers[0],fmt="%.1f",padding=4)
    b.set_xlim(0,54)
    save(f,"directions")


def cards(samples,v):
    align = pd.read_table(root / "results/alignment/variants_classified.tsv",low_memory=False)
    records = []
    for i,(label,chrom,start,delta,verdict) in enumerate(CASES):
        subset = v[(v.chrom==chrom)&(v.start==start)&(v.delta==delta)]
        case = subset[subset["sample"].str.split("-").str[-1].str.split("_HS").str[0].eq(label)]
        if len(case)!=1:
            raise ValueError((label,len(case)))
        row = case.iloc[0]
        peers = samples[(samples.chrom==chrom)&(samples.start==start)&(samples.depth>=30)].copy()
        peers["vaf"] = peers["sample"].map(subset.set_index("sample").vaf).fillna(0)
        peers = peers[peers["sample"]!=row["sample"]]
        bam = row.alignment_vaf
        if pd.isna(bam):
            code = ("del" if delta<0 else "ins")+str(abs(delta))
            bam = align.loc[(align["sample"]==label)&(align.chrom==chrom)&(align.pos==start)&(align.change==code),"vaf"].item()
        title = f"{row.gene} {row.base}{row.length} {delta:+}   /   {label}"
        f,(a,b) = plt.subplots(1,2,figsize=(11.5,3.35),layout="constrained",width_ratios=[1.25,1])
        f.suptitle(title+"    •    "+verdict,fontsize=15,weight="bold",color=ink)
        for y, tissue, color in [(0,"blood",teal),(1,"tumor",blue)]:
            values = peers.loc[peers.tissue==tissue,"vaf"].sort_values()
            a.scatter(values,y+np.sin(np.arange(len(values))*2.4)*.14,s=30,alpha=.58,color=color)
        a.scatter(row.vaf,int(row.tissue=="tumor"),s=125,marker="D",color=orange,edgecolor="white",zorder=4)
        a.axvline(row.bg_rate,ls=":",color=ink)
        a.set_yticks([0,1],["Blood","Tumor"])
        a.set(ylim=(-.55,1.55),xlim=(-.025,.72),xlabel="Allele fraction   ·   diamond = case, dotted = fitted background")
        a.xaxis.set_major_formatter(PercentFormatter(1))
        a.set_title(f"{int(row.alt_count):,} / {int(row.depth):,} reads   ·   background {row.bg_rate:.2%}",fontsize=12)
        values = [row.vaf,row.forward/row.forward_depth,row.reverse/row.reverse_depth,bam,
                  row.q20_vaf if row.q20_depth>=30 else np.nan]
        bars = b.barh(range(5),values,color=[ink,teal,teal,blue,orange])
        b.set_yticks(range(5),["All","Forward","Reverse","Alignment",f"Q20 (n={int(row.q20_depth):,})"])
        b.invert_yaxis()
        b.set_xlim(0,1.06)
        b.set_xticks([])
        b.bar_label(bars,labels=[f"{x:.2%}" if np.isfinite(x) else "" for x in values],padding=4)
        if not np.isfinite(values[-1]):
            b.text(.01,4,"Insufficient coverage",va="center",color=orange)
        b.set_title(f"Detection confidence   {row.signal_confidence}   /   overall   {row.confidence}",fontsize=11)
        save(f,"case_"+str(i))
        records.append([label,chrom,start,row.gene,delta,row.depth,row.alt_count,*values,row.q20_depth,row.bg_rate,row.final_class,row.confidence])
    pd.DataFrame(records,columns="label chrom start gene delta depth alternate vaf forward_vaf reverse_vaf alignment_vaf q20_vaf q20_depth background final_class confidence".split()).to_csv(S/"case_review.tsv",sep="\t",index=False,na_rep="NA")


def profile(s,v):
    s = s[(s.tissue=="tumor") & (s.depth>=100)].copy()
    h = v[(v.tissue=="tumor") & (v.depth>=100) & (v.q_value<.01) & (v.vaf>=.03)].copy()
    k = ["sample","chrom","start"]
    s["hit"] = s.set_index(k).index.isin(h.set_index(k).index)
    s["q20"] = s.q20_depth>=30
    g = s.groupby("sample")
    d = g.agg(loci=("hit","sum"),rate=("hit","mean"),depth=("depth","median"),q20=("q20","mean"))
    for col, mask in [("insertions",h.delta>0),("deletions",h.delta<0),("imbalance",h.direction_qc=="direction imbalance")]:
        d[col] = h[mask].groupby("sample").size().reindex(d.index,fill_value=0)
    d["amps"] = h.groupby("sample").amplicon.nunique().reindex(d.index,fill_value=0)
    for n in [3,4,5,6]:
        data = s[s.length.eq(n) if n<6 else s.length.ge(n)]
        d[f"rate_{n}"] = data.groupby("sample").hit.mean()
    is_case = d.index.str.endswith("-B340")
    case, rest = d[is_case].iloc[0], d[~is_case]
    pd.DataFrame({"B340":case,"other_median":rest.median(),"other_max":rest.max()}).to_csv(S/"b340_profile.tsv",sep="\t",index_label="metric")
    f,(a,b) = plt.subplots(1,2,figsize=(11,4),layout="constrained")
    a.scatter(rest.depth,rest.rate,color=teal,s=45,alpha=.65)
    a.scatter(case.depth,case.rate,color=orange,marker="D",s=90)
    a.annotate("B340",(case.depth,case.rate),xytext=(10,-6),textcoords="offset points")
    a.set(title="Outlier burden vs coverage",xlabel="Median depth at eligible loci",ylabel="Share of outlier loci")
    b.set(title="Outlier rate within each length",xlabel="Run length (bp)")
    for j,n in enumerate([3,4,5,6]):
        col = f"rate_{n}"
        b.scatter(j+.11*np.sin(np.arange(len(rest))*2.4),rest[col],s=23,color=teal,alpha=.45)
        b.scatter(j,case[col],marker="D",color=orange,s=75)
    b.set_xticks(range(4),["3","4","5","6+"])
    for ax in (a,b):
        ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=1))
    save(f,"b340")


def comparison():
    c = pd.read_table(S/"vaf_comparison.tsv")
    data = c[c.band.eq("het_like") & c.balanced].groupby("final_class").observations.sum().sort_values()
    f,(a,b) = plt.subplots(1,2,figsize=(11,3.7),layout="constrained")
    a.barh(data.index,data,color=teal)
    a.bar_label(a.containers[0],padding=4)
    a.set(title=f"{data.sum()} balanced observations",xlabel="VAF 30–70%   ·   final model labels",xlim=(0,data.max()*1.16))
    fn = pd.read_table(S/"fn_metrics.tsv")
    for col,color,label in [("review_retention",teal,"Review"),("detection_sensitivity",blue,"Detection"),("call_sensitivity",orange,"Origin assigned")]:
        b.plot(range(len(fn)),fn[col],"o-",label=label,color=color)
    b.set(title="Synthetic sensitivity",xlabel="Injected VAF")
    b.legend(loc="upper left",fontsize=9)
    b.set_xticks(range(len(fn)),[f"{x:.0%}" for x in fn.signal])
    b.yaxis.set_major_formatter(PercentFormatter(1))
    save(f,"comparison")


def budgets():
    d = pd.read_table(ML/"budget.tsv")
    f,axes = plt.subplots(1,2,figsize=(11.5,4.5),layout="constrained")
    for a,scope,title in zip(axes,["all","short"],["All lengths · 96 positives","3–5 bp · 58 positives"]):
        for m,label,color in [("length","Length","#8698a7"),("pred_hp_level","Symmetric",blue),
                             ("residual","Residual",orange),("pred_compact","Compact",teal)]:
            z = d[(d.scope==scope)&(d.model==m)&(d.budget<=200)]
            if len(z):
                a.plot(z.budget,z.hits,label=label,color=color,lw=2.4)
        a.axvline(100,ls=":",color=ink)
        a.set(title=title,xlabel="Loci reviewed",ylabel="Unstable loci recovered",xlim=(0,200),ylim=(0,None))
        a.legend(loc="lower right")
    save(f,"budget")


def boundaries():
    edges = pd.read_table(S/"clipped_runs.tsv")
    f, a = plt.subplots(figsize=(10,4.8),layout="constrained")
    for i,row in enumerate(edges.itertuples()):
        for j in range(row.full_start,row.full_end):
            a.text(j-row.full_start,i,row.base,ha="center",va="center",color="white",weight="bold",
                   bbox=dict(boxstyle="round,pad=.45",fc=teal if row.start<=j<row.end else orange,ec="none"))
        a.text(8,i,f"{row.clipped_length} / {row.full_length} bp",va="center")
    a.set_yticks(range(len(edges)),[f"{r.chrom}:{r.full_start+1}   ·   {r.amplicon}" for r in edges.itertuples()])
    a.set(xlim=(-.6,10),ylim=(len(edges)-.4,-.6),xticks=[],title="Terminal runs   /   covered bases in teal, outside the amplicon in orange")
    a.spines[["left","bottom"]].set_visible(False)
    a.tick_params(left=False)
    save(f,"boundaries")


def main():
    style()
    s = pd.read_table(out/"samples.tsv")
    v = pd.read_table(out/"classification.tsv",low_memory=False)
    boundaries()
    directions()
    cards(s,v)
    profile(s,v)
    comparison()
    budgets()


if __name__ == "__main__":
    main()
