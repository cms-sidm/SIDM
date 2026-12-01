"""PF+DSA mu-type LJs with the decay within 10 cm: why the second muon is a DSA muon.

usage: python pf_dsa_tracker.py IN_DIR > OUT_DIR/summary.txt

IN_DIR is the group-area directory vertexChi2_fit_failure_inputs/pf_dsa_tracker/, holding
- cls_all.parquet: the NanoAOD classification of the PF+DSA mu-type LJs (and a tenth of the PF+PF
  ones, as control) whose dark photon decays within 10 cm, all 180 samples of the v10 grid,
  selection base_ljDisplacementIso_cosAlpha. The PF constituent is assigned to the generated
  daughter of its charge (gA), the other daughter is gB; B_* are the flags of the best Muon entry
  other than the PF constituent within dR < 0.05 of gB (B_i < 0 or missing: none), S_* the DSA
  constituent (S_nm_P: segments shared with the PF muon, S_qB: it has gB's charge), P_drA the dR
  of the PF muon to gA;
- aod_decays.parquet: the generated decays within 10 cm of the one AODSIM sample
  (4Mu_500GeV_1p2GeV_19p0mm) with ntrk, the number of its two daughters with a generalTracks track
  assigned (same charge, dR < 0.05, 0.5 < pT/pT_gen < 2), soft (softer daughter pT), lxy, gdr
  (generated dR), absetamax and rphi_25.5 (transverse separation of the two daughters at r = 25.5
  cm, as stored);
- all_lj.parquet and test3_lj.parquet, row-aligned: per mu-type LJ with the decay within 10 cm,
  the two generated daughters (d1_*, d2_*: pT, eta, phi, charge) and the dark photon's Lxy, eta
  and phi; y = the LJ is PF+DSA, ya = its second muon has no tracker-based Muon entry (class a),
  soft, gdr, M (mediator mass).

Part C: barrel LJs (both daughters |eta| < 1) with opposite charges. The separation of the two
generated muons at a radius r is the transverse distance between their helix crossings of r
(uniform 3.8 T; NaN where r is within 0.2 cm outside the decay). "Mass dependence" of the PF+DSA
share at fixed key: per mediator mass, measured share minus the share predicted from the other
masses in the same key cell (leave-one-out), times 1e3, and its rms over the masses. The key is
the separation (or generated dR) in 100 quantile bins.
"""
import sys
import numpy as np
import pandas as pd

IN = sys.argv[1].rstrip("/") + "/"

# helix crossings of the generated muons at fixed transverse radius
BFIELD = 3.8  # T, uniform along +z
RCM = 100.0 / (0.3 * BFIELD)   # radius of curvature in cm per GeV of pt


def crossing(x0, y0, z0, pt, eta, phi, q, r, iters=8):
    R = RCM * pt
    w = -q / R
    # straight-line start
    b = x0 * np.cos(phi) + y0 * np.sin(phi)
    c = x0 ** 2 + y0 ** 2 - r ** 2
    s = -b + np.sqrt(np.maximum(b * b - c, 0))
    for _ in range(iters):
        ph = phi + w * s
        x = x0 + (np.sin(ph) - np.sin(phi)) / w
        y = y0 - (np.cos(ph) - np.cos(phi)) / w
        f = x * x + y * y - r * r
        df = 2 * (x * np.cos(ph) + y * np.sin(ph))
        s = s - f / np.where(np.abs(df) > 1e-9, df, 1e-9)
    ph = phi + w * s
    x = x0 + (np.sin(ph) - np.sin(phi)) / w
    y = y0 - (np.cos(ph) - np.cos(phi)) / w
    z = z0 + s * np.sinh(eta)
    bad = (s < 0) | (np.abs(np.hypot(x, y) - r) > 1e-3) | (r < np.hypot(x0, y0))
    return np.where(bad, np.nan, x), np.where(bad, np.nan, y), np.where(bad, np.nan, z)


print("=== A. NanoAOD classes of the second generated muon (gB) in PF+DSA LJs")
c=pd.read_parquet(IN+"cls_all.parquet",columns=["kind","M","B_i","B_isGlobal","B_isTracker","B_isStandalone","B_isPFcand","B_looseId","S_nm_P","S_qB","P_drA","S_muonMatch1","gA_pt","gB_pt"])
print("kinds",c.kind.value_counts().to_dict())
k=c.kind.astype(str).str.contains("DSA") & c.kind.astype(str).str.contains("PF")
p=c[k]; n=len(p)
has=p.B_i.notna() & (p.B_i>=0)
trk=has & ((p.B_isGlobal==1)|(p.B_isTracker==1))
a=(~has)|(has&~trk)
print(" PF+DSA",n,"; no other Muon entry near gB",int((~has).sum()),"; entry without tracker track (not global, not tracker)",int((has&~trk).sum()),"; class a",int(a.sum()),"= %.4f"%(a.sum()/n))
print(" tracker-based entry failing looseId",int((trk&(p.B_looseId!=1)).sum()),"= %.4f"%((trk&(p.B_looseId!=1)).sum()/n),"; tracker-based passing looseId",int((trk&(p.B_looseId==1)).sum()))
print(" DSA shares >=1 segment with the PF muon:",int((p.S_nm_P>=1).sum()),"= %.4f"%((p.S_nm_P>=1).mean()),"; DSA has gB charge %.4f"%(p.S_qB==1).mean(),"; PF muon within 0.01 of its daughter %.4f"%(p.P_drA<0.01).mean(),"; PF muon on the softer daughter %.4f"%(p.gA_pt<p.gB_pt).mean())
print(" class a share by M:",{int(m):round(float(a[p.M==m].mean()),3) for m in sorted(p.M.unique())})
print("=== B. AOD sample, all generated decays within 10 cm")
d=pd.read_parquet(IN+"aod_decays.parquet")
print(" decays",len(d)," tracks found:",d.ntrk.value_counts().sort_index().to_dict())
d["one"]=(d.ntrk==1).astype(int)
for lab,col,ed in [("soft pT","soft",[0,20,40,70,100,150,1e4]),("lxy","lxy",[0,1,2.9,6.8,8.5,10.01]),("gen dR","gdr",[0,0.005,0.01,0.03,1])]:
    g=d.groupby(pd.cut(d[col],ed,right=False),observed=True).one.agg(["sum","size"]); print(" one-track by",lab,":"," ".join("%s %d/%d=%.3f"%(str(i),r["sum"],r["size"],r["sum"]/r["size"]) for i,r in g.iterrows()))
print(" rphi_25.5 quantiles",d["rphi_25.5"].quantile([0.1,0.5,0.9]).round(4).to_dict()," (unit as stored)")
x=d[d.absetamax<1.2]; s=x["rphi_25.5"]
for ed in [[0,0.01,0.02,0.04,0.1,0.3,1e3]]:
    g=x.groupby(pd.cut(s,ed,right=False),observed=True).one.agg(["sum","size"]); print(" one-track by separation at r=25.5 cm (cm):"," ".join("%s %d/%d=%.3f"%(str(i),r["sum"],r["size"],r["sum"]/r["size"]) for i,r in g.iterrows()))
print("=== C. all masses: does a separation in the tracker order the rate")
cols=["d1_pt","d1_eta","d1_phi","d1_charge","d2_pt","d2_eta","d2_phi","d2_charge","gen_a_lxy","gen_a_eta","gen_a_phi"]
D=pd.read_parquet(IN+"all_lj.parquet",columns=cols)
T=pd.read_parquet(IN+"test3_lj.parquet",columns=["y","ya","soft","gdr","M"])
D=pd.concat([D,T],axis=1)
D=D[(D.d1_eta.abs()<1)&(D.d2_eta.abs()<1)&(D.d1_charge!=D.d2_charge)].reset_index(drop=True)
print(" barrel opposite-charge LJs",len(D),"PF+DSA",int(D.y.sum()),"class a",int(D.ya.sum()))
lxy=D.gen_a_lxy.values
x0,y0,z0=lxy*np.cos(D.gen_a_phi.values),lxy*np.sin(D.gen_a_phi.values),lxy*np.sinh(D.gen_a_eta.values)
m1=(D.d1_pt.values,D.d1_eta.values,D.d1_phi.values,D.d1_charge.values.astype(float)); m2=(D.d2_pt.values,D.d2_eta.values,D.d2_phi.values,D.d2_charge.values.astype(float))
D["q"]=pd.qcut(D.soft,5,labels=False); Ms=sorted(D.M.unique())
def ratio(y,key,sub):
    df=pd.DataFrame({"y":D[y].values[sub],"q":D.q.values[sub],"k":key[sub]})
    w=df.groupby("k").size(); w=w/w.sum(); t=df.groupby(["q","k"]).y.mean().unstack()
    v=[(t.loc[q].reindex(w.index)*w).sum()/w[t.loc[q].reindex(w.index).notna()].sum() for q in range(5)]
    return v[-1]/v[0]
def loo(y,key,sub):
    df=pd.DataFrame({"y":D[y].values[sub],"M":D.M.values[sub],"k":key[sub]})
    g=df.groupby(["k","M"]).y.agg(["size","sum"]).reset_index(); tot=g.groupby("k")[["size","sum"]].sum().rename(columns={"size":"N","sum":"K"}).reset_index(); g=g.merge(tot,on="k"); out=[]
    for M in Ms:
        z=g[g.M==M]; Nn=z.N-z["size"]; Kk=z.K-z["sum"]; ok=Nn>0
        out.append(1e3*(z["sum"][ok].sum()/z["size"][ok].sum()-(z["size"][ok]*(Kk[ok]/Nn[ok])).sum()/z["size"][ok].sum()))
    o=np.array(out); return np.round(o,1), float(np.sqrt((o**2).mean()))
allr=np.ones(len(D),bool)
def qb(v,nb,sub):
    key=np.full(len(D),np.nan); key[sub]=pd.qcut(v[sub],nb,labels=False,duplicates="drop"); return key
one=np.zeros(len(D))
print(" no conditioning: high/low soft-pT quintile of class a %.2f, of PF+DSA %.2f ; mass dependence of the PF+DSA share (x1e-3) %s rms %.1f"%(ratio("ya",one,allr),ratio("y",one,allr),*loo("y",one,allr)))
kd=qb(D.gdr.values,100,allr); print(" generated dR (100 bins): ratio a %.2f ; mass dep %s rms %.1f"%(ratio("ya",qb(D.gdr.values,12,allr),allr),*loo("y",kd,allr)))
kdp=kd*10+pd.qcut(D.soft,10,labels=False).values; print(" generated dR x soft-pT decile: mass dep %s rms %.1f"%loo("y",kdp,allr))
for name,r in [("BPix1",2.9),("BPix2",6.8),("BPix3",10.9),("BPix4",16.0),("TIB1",25.5),("TIB2",33.9),("TIB3",41.8),("TIB4",49.8),("TOB1",60.8),("TOB2",69.2),("TOB4",86.8),("TOB6",108.0)]:
    a1=crossing(x0,y0,z0,*m1,r); a2=crossing(x0,y0,z0,*m2,r); s=np.hypot(a1[0]-a2[0],a1[1]-a2[1]); s[r<=lxy+0.2]=np.nan; ok=np.isfinite(s)
    lo=loo("y",qb(s,100,ok),ok); la=loo("ya",qb(s,100,ok),ok)
    print(" %-6s r=%5.1f n=%7d median sep %.3f cm : ratio a %.2f (PF+DSA %.2f) ; mass dep of PF+DSA share %s rms %.1f ; of class a rms %.1f"%(name,r,ok.sum(),np.nanmedian(s),ratio("ya",qb(s,12,ok),ok),ratio("y",qb(s,12,ok),ok),lo[0],lo[1],la[1]))
