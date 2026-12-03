"""v2.5 fixed feature ablation; fit-only scaffold CV selects one model.
Run select BEFORE evaluate. Prior v2.4 files are immutable.
"""
import argparse, csv, hashlib, json, math
from pathlib import Path
from collections import Counter
import numpy as np
import joblib
from rdkit import Chem, DataStructs
from rdkit.Chem import Descriptors as D, rdMolDescriptors as R, rdPartialCharges
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.svm import SVC
from sklearn.metrics import roc_auc_score, average_precision_score
from screening_model import P,N,fp_for,thresholds,decision
import semiconductor_reference_v24 as v24
import semiconductor_multitask as mt
from semiconductor_echa import BASE
from collect import write_csv,now
from expand500 import read_csv,sha
from ghs_gap import atomic_json

LOCK={"retained_primary.csv":"05b07d9f59be7bd3b7344c161ba2c2e92b6c6899f7495d438150deb9d8dd2578",
      "reference_gate.csv":"2adfd04020b04160d1a08af8ee02f220071a5e9770b4da4860066c05daca4d09",
      "freeze_manifest.json":"4620383f796f430ef5eb9bf0a8be182d2daec6d2741426a6f27c913f9a887a30",
      "reference_predictions.csv":"a0b89bdb7c3a885922996dc334259ed8d6a17208c00961d1a81461fc6bf66d42"}
METHODS={"M0_FP":("FP",),"M1_physchem":("D",),"M2_mechanism":("H",),
         "M3_FP_physchem":("FP","D"),"M4_FP_mechanism":("FP","H"),"M5_all":("FP","D","H")}
SEEDS=(42,43,44)
# Independently authored molecular patterns; not a validated regulatory profiler.
# Source identifiers link mechanism evidence, not validated SMARTS themselves.
CITES={
 "MET":"https://pmc.ncbi.nlm.nih.gov/articles/PMC4801648/",
 "NITRO":"https://www.ncbi.nlm.nih.gov/books/NBK600860/",
 "GLYCOL":"https://pubmed.ncbi.nlm.nih.gov/22687990/",
 "MARROW":"https://www.ncbi.nlm.nih.gov/books/NBK550158/",
 "REACT":"https://pubmed.ncbi.nlm.nih.gov/23711092/",
 "MICHAEL":"https://pmc.ncbi.nlm.nih.gov/articles/PMC4106464/"}
# Name, SMARTS, mechanism, evidence scope, source
PATTERNS=[
 ("aryl_primary_amine","[c]-[NH2;X3]","metHb precursor","mechanistic_hypothesis","MET"),
 ("aryl_secondary_amine","[c]-[NH;X3;!$(N-C=O);!$(N-S(=O)=O)]-[#6]","metHb precursor","mechanistic_hypothesis","MET"),
 ("aryl_tertiary_amine","[c]-[N;H0;X3;!$(N-C=O);!$(N-S(=O)=O)]([#6])[#6]","potential metabolic precursor","mechanistic_hypothesis","MET"),
 ("aryl_nitro","[c]-[N+](=O)[O-]","metHb redox precursor","mechanistic_hypothesis","NITRO"),
 ("aryl_nitroso","[c]-[N;X2]=O","metHb redox intermediate","mechanistic_hypothesis","MET"),
 ("aryl_hydroxylamine","[c]-[NH]-[OH]","metHb redox intermediate","mechanistic_hypothesis","MET"),
 ("alkoxyethanol","[C;X4]-[O;X2]-[CH2]-[CH2]-[OH]","alkoxyacetic acid precursor","mechanistic_hypothesis","GLYCOL"),
 ("alkoxyethyl_ester","[C;X4]-[O;X2]-[CH2]-[CH2]-[O;X2]-[C;X3](=O)[#6]","potential hydrolysis precursor","mechanistic_hypothesis","GLYCOL"),
 ("alkoxyacetic_acid","[C;X4]-[O;X2]-[CH2]-[C;X3](=O)[O;H1,-]","hemolytic metabolite motif","mechanistic_hypothesis","GLYCOL"),
 ("phenol","[c]-[OH]","phenolic metabolism context","broad_context","MARROW"),
 ("catechol","[OH]-[c]1[c]([OH])[c][c][c][c]1","phenolic redox context","mechanistic_hypothesis","MARROW"),
 ("hydroquinone","[OH]-[c]1[c][c][c]([OH])[c][c]1","quinone precursor context","mechanistic_hypothesis","MARROW"),
 ("para_quinone","O=C1C=CC(=O)C=C1","quinone redox context","mechanistic_hypothesis","MARROW"),
 ("ortho_quinone","O=C1C(=O)C=CC=C1","quinone redox context","mechanistic_hypothesis","MARROW"),
 ("epoxide","[O;r3]1[C;r3][C;r3]1","electrophilic reactivity","general_reactivity_not_blood_specific","REACT"),
 ("aldehyde","[CH1;X3](=O)[#6]","electrophilic reactivity","general_reactivity_not_blood_specific","REACT"),
 ("michael_carbonyl","[C;X3](=O)-[C;X3]=[C;X3]","potential Michael acceptor","general_reactivity_not_blood_specific","MICHAEL")]
DESC=[
 ("MolWt",D.MolWt),("MolLogP",D.MolLogP),("TPSA",D.TPSA),
 ("HBD",D.NumHDonors),("HBA",D.NumHAcceptors),("RotB",D.NumRotatableBonds),
 ("HeavyAtoms",D.HeavyAtomCount),("HeteroAtoms",D.NumHeteroatoms),
 ("FractionCSP3",D.FractionCSP3),("AromaticRings",D.NumAromaticRings),
 ("AliphaticRings",D.NumAliphaticRings),("RingCount",D.RingCount),
 ("BertzCT",D.BertzCT),("BalabanJ",D.BalabanJ),
 ("Chi0v",D.Chi0v),("Chi1v",D.Chi1v),("Kappa1",D.Kappa1),
 ("Kappa2",D.Kappa2),("LabuteASA",D.LabuteASA),("MolMR",D.MolMR),
 ("FormalCharge",Chem.GetFormalCharge),
 ("HalogenCount",lambda m:sum(a.GetAtomicNum() in (9,17,35,53) for a in m.GetAtoms()))]
DN=[n for n,_ in DESC]+["GasteigerMin","GasteigerMax","GasteigerAbsMean"]
HN=[p[0] for p in PATTERNS]
RULES={"methods":METHODS,"cv":"fit-only 3-fold StratifiedGroupKFold; Murcko scaffold, acyclic component; seeds 42,43,44",
       "selection":"mean fold ROC_AUC then AP then fewer feature blocks then method ID",
       "classifier":"SVC C=1 RBF class_weight=balanced gamma=scale; no hyperparameter tuning",
       "preprocessing":"FP raw 2048; numeric blocks median imputation, constant removal, z scaling; exact duplicate columns removed per training fold; block variance matched to FP total variance for combined models; single numeric block scaled to unit total variance; no supervised feature selection",
       "test":"selected vs M0 only; v24 previously inspected, exploratory secondary evaluation",
       "AD":"same Morgan nearest-fit similarity >=0.4; validation positive precision >=.8, support >=10; never relax",
       "scope":"fixed v24 fix1 181 fit/45 validation/52 general/14 reference; no new labels or sources"}
def write(out,name,rows,fields=None):
    if fields is None:fields=list(rows[0]) if rows else []
    write_csv(out/name,fields,rows)
def jread(p):return json.loads(p.read_text(encoding="utf-8"))
def yof(rs):
    if any(r["label"] not in (P,N) for r in rs):raise ValueError("Unexpected primary label")
    return np.array([int(r["label"]==P) for r in rs])
def scores(y,s):
    if len(set(y))!=2:raise ValueError("Both classes required")
    return float(roc_auc_score(y,s)),float(average_precision_score(y,s))
def source(src,external=False):
    # Selection reads only the locked primary CSV, not the reference or previous scores.
    for n in ("retained_primary.csv","freeze_manifest.json")+(("reference_gate.csv","reference_predictions.csv") if external else ()):
        if sha(src/n)!=LOCK[n]:raise ValueError("v24 fix1 locked source mismatch: "+n)
    f=jread(src/"freeze_manifest.json")
    if f["blockers"] or f["admitted"]!=14:raise ValueError("Prior gate failed")
    rows=read_csv(src/"retained_primary.csv")
    counts=Counter((r["split"],r["label"]) for r in rows)
    expected={("fit",P):169,("fit",N):12,("validation",P):39,("validation",N):6,("general_evaluation",P):43,("general_evaluation",N):9}
    if counts!=expected:raise ValueError("Unexpected frozen class counts")
    for key in ("CAS","SMILES","component"):
        if len({r[key] for r in rows})!=len(rows):raise ValueError("Primary duplicate "+key)
    if not external:return [r for r in rows if r["split"]=="fit"]
    panel=read_csv(src/"reference_gate.csv")
    if len(panel)!=14 or any(r["status"]!="admitted_provisional" for r in panel):raise ValueError("Invalid fixed panel")
    for key in ("CAS","SMILES","component"):
        if {r[key] for r in rows}&{r[key] for r in panel}:raise ValueError("Panel overlap "+key)
    return rows,panel
def features(rs):
    queries=[Chem.MolFromSmarts(x[1]) for x in PATTERNS]
    if any(q is None for q in queries):raise ValueError("Invalid SMARTS")
    fs=[];ds=[];hs=[];fps=[]
    for r in rs:
        m=Chem.MolFromSmiles(r["SMILES"])
        f=fp_for(r["SMILES"]);arr=np.zeros(2048,dtype=np.float64)
        DataStructs.ConvertToNumpyArray(f,arr);fs.append(arr);fps.append(f)
        vals=[]
        for _,fun in DESC:
            try:v=float(fun(m));vals.append(v if np.isfinite(v) else np.nan)
            except Exception:vals.append(np.nan)
        try:
            rdPartialCharges.ComputeGasteigerCharges(m,throwOnParamFailure=True)
            q=np.array([a.GetDoubleProp("_GasteigerCharge") for a in m.GetAtoms()])
            vals.extend([float(q.min()),float(q.max()),float(np.abs(q).mean())] if np.all(np.isfinite(q)) else [np.nan]*3)
        except Exception:vals.extend([np.nan]*3)
        ds.append(vals)
        hs.append([int(m.HasSubstructMatch(q)) for q in queries])
    return {"FP":np.array(fs),"D":np.array(ds),"H":np.array(hs,dtype=float)},fps
def learn_numeric(x,names,total):
    # All learned operations are fit-fold only. Keep missingness in the audit.
    keep=np.flatnonzero(np.isfinite(x).any(axis=0));x=x[:,keep]
    med=np.nanmedian(x,axis=0);z=np.where(np.isfinite(x),x,med)
    std=z.std(axis=0);active=np.flatnonzero(std>1e-12)
    unique=[]
    for i in active:
        if not any(np.array_equal(z[:,i],z[:,j]) for j in unique):unique.append(i)
    if not unique:return {"cols":[],"med":[],"mean":[],"std":[],"scale":0.,"names":[]}
    jj=np.array(unique);z=z[:,jj]
    return {"cols":keep[jj].tolist(),"med":med[jj].tolist(),"mean":z.mean(0).tolist(),"std":z.std(0).tolist(),
            "scale":float(np.sqrt(total/len(jj))),"names":[names[i] for i in keep[jj]]}
def prep(blocks,x):
    total=float(np.var(x["FP"],axis=0).sum()) if "FP" in blocks else 1.
    if total<=0:raise ValueError("No feature variance")
    return {k:learn_numeric(x[k],DN if k=="D" else HN,total) for k in blocks if k!="FP"}
def transform(blocks,x,state):
    arr=[]
    for k in blocks:
        if k=="FP":arr.append(x[k]);continue
        p=state[k]
        if not p["cols"]:continue
        z=x[k][:,p["cols"]];z=np.where(np.isfinite(z),z,p["med"])
        arr.append((z-p["mean"])/p["std"]*p["scale"])
    if not arr:raise ValueError("No active features")
    return np.concatenate(arr,axis=1)
def sub(x,idx):return {k:v[idx] for k,v in x.items()}
def fit_model(method,x,y):
    blocks=METHODS[method];state=prep(blocks,x)
    model=SVC(C=1.,kernel="rbf",gamma="scale",class_weight="balanced").fit(transform(blocks,x,state),y)
    return {"method":method,"state":state,"model":model}
def pred(bundle,x):
    return bundle["model"].decision_function(transform(METHODS[bundle["method"]],x,bundle["state"]))
def groups(rs):
    return np.array([MurckoScaffold.MurckoScaffoldSmiles(mol=Chem.MolFromSmiles(r["SMILES"]),includeChirality=False)
                     or "acyclic:"+r["component"] for r in rs])
def profile(rs,x):
    rows=[]
    for k,names in (("D",DN),("H",HN)):
        for i,n in enumerate(names):
            a=x[k][:,i];v=a[np.isfinite(a)]
            rows.append({"block":k,"feature":n,"n":len(a),"missing":len(a)-len(v),
                         "nonzero":int(np.count_nonzero(v)),"unique_values":len(np.unique(v)),
                         "mean":float(v.mean()) if len(v) else "","std":float(v.std()) if len(v) else ""})
    return rows
def correlations(x):
    # Descriptive multicollinearity audit on fit only; no test-driven pruning.
    names=DN+HN;v=np.concatenate([x["D"],x["H"]],axis=1);out=[]
    for i in range(len(names)):
        for j in range(i+1,len(names)):
            ok=np.isfinite(v[:,i])&np.isfinite(v[:,j])
            a,b=v[ok,i],v[ok,j]
            if len(a)<3 or a.std()==0 or b.std()==0:continue
            rho=float(np.corrcoef(a,b)[0,1])
            out.append({"feature_1":names[i],"feature_2":names[j],"n_complete":len(a),
                        "pearson_r":rho,"high_abs_correlation":int(abs(rho)>=.9)})
    return out

def select(src,out):
    if out.exists() and any(out.iterdir()):raise ValueError("Use new output folder")
    rs=source(src);x,_=features(rs);y=yof(rs);g=groups(rs)
    out.mkdir(parents=True,exist_ok=True)
    folds=[];cv=[];predictions=[];preprocessing=[]
    for seed in SEEDS:
        for fold,(tr,te) in enumerate(StratifiedGroupKFold(n_splits=3,shuffle=True,random_state=seed).split(x["FP"],y,g),1):
            if set(g[tr])&set(g[te]) or len(set(y[tr]))!=2 or len(set(y[te]))!=2:raise ValueError("Invalid fold")
            folds.extend({"seed":seed,"fold":fold,"CAS":rs[i]["CAS"],"group":g[i],"label":rs[i]["label"]} for i in te)
            for method in METHODS:
                b=fit_model(method,sub(x,tr),y[tr]);s=pred(b,sub(x,te));auc,ap=scores(y[te],s)
                cv.append({"method":method,"seed":seed,"fold":fold,"train_P":int(y[tr].sum()),"train_N":int(len(tr)-y[tr].sum()),
                           "validation_P":int(y[te].sum()),"validation_N":int(len(te)-y[te].sum()),"ROC_AUC":auc,"AP":ap})
                predictions.extend({"method":method,"seed":seed,"fold":fold,"CAS":rs[i]["CAS"],"label":rs[i]["label"],"score":float(v)} for i,v in zip(te,s))
                for k,state in b["state"].items():
                    preprocessing.append({"method":method,"seed":seed,"fold":fold,"block":k,
                                          "n_active":len(state["cols"]),"active":";".join(state["names"]),"scale":state["scale"]})
    summary=[]
    for m in METHODS:
        rr=[r for r in cv if r["method"]==m]
        base={(r["seed"],r["fold"]):r["ROC_AUC"] for r in cv if r["method"]=="M0_FP"}
        summary.append({"method":m,"mean_AUC":float(np.mean([r["ROC_AUC"] for r in rr])),
                        "mean_AP":float(np.mean([r["AP"] for r in rr])),
                        "sd_AUC_descriptive":float(np.std([r["ROC_AUC"] for r in rr],ddof=1)),
                        "mean_paired_delta_AUC":float(np.mean([r["ROC_AUC"]-base[r["seed"],r["fold"]] for r in rr]))})
    summary.sort(key=lambda r:(-r["mean_AUC"],-r["mean_AP"],len(METHODS[r["method"]]),r["method"]))
    winner=summary[0]["method"]
    write(out,"cv_folds.csv",folds);write(out,"cv_metrics.csv",cv);write(out,"cv_predictions.csv",predictions)
    write(out,"cv_summary.csv",summary);write(out,"feature_coverage_fit.csv",profile(rs,x))
    write(out,"fit_feature_correlations.csv",correlations(x),["feature_1","feature_2","n_complete","pearson_r","high_abs_correlation"])
    write(out,"fold_preprocessing.csv",preprocessing,["method","seed","fold","block","n_active","active","scale"])
    write(out,"feature_dictionary.csv",
          [{"block":"D","name":n,"SMARTS":"","mechanism":"general descriptor","evidence_scope":"general","source":"https://rdkit.org/docs/GettingStartedInPython.html"} for n in DN]+
          [{"block":"H","name":n,"SMARTS":s,"mechanism":m,"evidence_scope":e,"source":CITES[c]} for n,s,m,e,c in PATTERNS])
    write(out,"fit_features.csv",[{"CAS":r["CAS"],**dict(zip(DN,x["D"][i])),**dict(zip(HN,x["H"][i]))} for i,r in enumerate(rs)])
    for m in dict.fromkeys(("M0_FP",winner)):
        joblib.dump(fit_model(m,x,y),out/(m+".joblib"),compress=3)
    atomic_json(out/"selection_manifest.json",{"rules":RULES,"winner":winner,"source":src.name,
        "source_hashes":LOCK,"code_sha":sha(Path(__file__)),"versions":mt.versions(),
        "hashes":{p.name:sha(p) for p in out.iterdir() if p.is_file()},"created_utc":now()})
    print("SELECTED",winner,summary,flush=True)
def nearest(fs,train):
    return np.array([max(DataStructs.BulkTanimotoSimilarity(f,train)) for f in fs])
def evaluate(src,out):
    m=jread(out/"selection_manifest.json")
    if m["rules"]!=json.loads(json.dumps(RULES)) or m["source"]!=src.name or m["source_hashes"]!=LOCK or m["code_sha"]!=sha(Path(__file__)) or m["versions"]!=mt.versions():raise ValueError("Selection lock changed")
    for n,h in m["hashes"].items():
        if sha(out/n)!=h:raise ValueError("Selection output changed: "+n)
    if (out/"evaluation_manifest.json").exists():raise ValueError("Already evaluated")
    rs,panel=source(src,True);fit=[r for r in rs if r["split"]=="fit"]
    val=[r for r in rs if r["split"]=="validation"];general=[r for r in rs if r["split"]=="general_evaluation"]
    fx,ff=features(fit);vx,vf=features(val);gx,gf=features(general);px,pf=features(panel)
    va,ga,pa=nearest(vf,ff),nearest(gf,ff),nearest(pf,ff)
    old={r["CAS"]:float(r["score"]) for r in read_csv(src/"reference_predictions.csv")}
    metrics=[];rank=[];preds=[];th=[];novel=[]
    for i,r in enumerate(panel):
        for j,n in enumerate(HN):
            if px["H"][i,j] and not fx["H"][:,j].any():
                novel.append({"CAS":r["CAS"],"feature":n,"fit_positive_feature_count":0,"note":"unseen motif; not learned by motif block"})
    write(out,"unseen_panel_motifs.csv",novel,["CAS","feature","fit_positive_feature_count","note"])
    for method in dict.fromkeys(("M0_FP",m["winner"])):
        b=joblib.load(out/(method+".joblib"));vs,gs,ps=pred(b,vx),pred(b,gx),pred(b,px)
        if method=="M0_FP" and max(abs(v-old[r["CAS"]]) for r,v in zip(panel,ps))>1e-5:
            raise ValueError("M0 parity failure; check fingerprint and environment")
        t=thresholds(yof(val),vs,va,.4,.8,10,False);th.append({"method":method,**t})
        def binary(stage,y,s,a):
            auc,ap=scores(y,s)
            dd=[decision(float(v),float(d),t,.4)[0] for v,d in zip(s,a)]
            metrics.append({"method":method,"stage":stage,"n":len(y),"P":int(y.sum()),"N":len(y)-int(y.sum()),
                            "ROC_AUC":auc,"AP":ap,"AD_fraction":float(np.mean(a>=.4)),"decision_coverage":float(np.mean(np.array(dd)!="U"))})
        binary("validation",yof(val),vs,va);binary("general_evaluation",yof(general),gs,ga)
        for st,field,p in (("A_NITE","test_A_NITE","P"),("B1_NTP","test_B1_NTP","P_obs")):
            ix=[i for i,r in enumerate(panel) if r[field]];binary(st,np.array([int(panel[i][field]==p) for i in ix]),ps[ix],pa[ix])
        for stage,rows,s,a in (("validation",val,vs,va),("general_evaluation",general,gs,ga),("reference",panel,ps,pa)):
            for r,v,d in zip(rows,s,a):
                label,why=decision(float(v),float(d),t,.4)
                preds.append({"method":method,"stage":stage,"CAS":r["CAS"],"SMILES":r["SMILES"],"label":r.get("label",""),
                              "test_A_NITE":r.get("test_A_NITE",""),"test_B1_NTP":r.get("test_B1_NTP",""),"test_B2_AI_SHIPS":r.get("test_B2_AI_SHIPS",""),
                              "score":float(v),"AD_similarity":float(d),"decision":label,"reason":why})
        for stage,pos in (("B2_LOEL",[bool(r["test_B2_AI_SHIPS"]) for r in panel]),
                         ("observed_not_formal_P",[r["test_A_NITE"]!="P" and (r["test_B1_NTP"]=="P_obs" or bool(r["test_B2_AI_SHIPS"])) for r in panel])):
            for k in (2,3,7):
                rank.append({"method":method,"stage":stage,"pool_n":14,"P":sum(pos),"k":k,
                             "recall_at_k":v24.rank_recall(ps,pos,k),"random_expected_recall":k/14})
    write(out,"evaluation_metrics.csv",metrics);write(out,"evaluation_predictions.csv",preds)
    write(out,"retrieval_metrics.csv",rank);write(out,"thresholds.csv",th)
    atomic_json(out/"evaluation_manifest.json",{"selection_sha":sha(out/"selection_manifest.json"),
          "hashes":{n:sha(out/n) for n in ("evaluation_metrics.csv","evaluation_predictions.csv","retrieval_metrics.csv","thresholds.csv","unseen_panel_motifs.csv")},
          "warning":"Previously inspected small reference panel; no independent external validation or model selection on panel.","created_utc":now()})
    print("EVALUATED",metrics,rank,flush=True)
def smoke(src):
    rs=source(src);x,_=features(rs);g=groups(rs);y=yof(rs)
    assert x["FP"].shape==(181,2048) and x["D"].shape==(181,25) and x["H"].shape==(181,17)
    assert np.isfinite(x["H"]).all()
    for n,s in (("aryl_primary_amine","Nc1ccccc1"),("aryl_nitro","O=[N+]([O-])c1ccccc1"),("alkoxyethanol","COCCO"),("alkoxyethyl_ester","COCCOC(C)=O"),("alkoxyacetic_acid","COCC(=O)O"),("catechol","Oc1ccccc1O"),("hydroquinone","Oc1ccc(O)cc1"),("para_quinone","O=C1C=CC(=O)C=C1"),("epoxide","C1CO1")):
        q=Chem.MolFromSmarts(PATTERNS[HN.index(n)][1]);assert Chem.MolFromSmiles(s).HasSubstructMatch(q),n
    for n,s in (("alkoxyethanol","CC(O)COC"),("aryl_secondary_amine","CC(=O)Nc1ccccc1"),("aryl_primary_amine","CCN")):
        assert not Chem.MolFromSmiles(s).HasSubstructMatch(Chem.MolFromSmarts(PATTERNS[HN.index(n)][1])),n
    for seed in SEEDS:
        for tr,te in StratifiedGroupKFold(3,shuffle=True,random_state=seed).split(x["FP"],y,g):
            assert len(set(y[tr]))==len(set(y[te]))==2 and not set(g[tr])&set(g[te])
            for method in METHODS:
                b=fit_model(method,sub(x,tr),y[tr]);assert np.isfinite(pred(b,sub(x,te))).all()
    print("V25 SMOKE OK",len(rs),"fit compounds",len(set(g)),"groups")
def main():
    a=argparse.ArgumentParser(description=__doc__);a.add_argument("command",choices=("smoke","select","evaluate"))
    a.add_argument("--source",type=Path,default=BASE/"semiconductor_reference_v24_fix1")
    a.add_argument("--run",default="semiconductor_features_v25")
    x=a.parse_args()
    if Path(x.run).name!=x.run or not x.run.startswith("semiconductor_features_v25"):a.error("Invalid run")
    out=BASE/x.run
    if x.command=="smoke":smoke(x.source)
    elif x.command=="select":select(x.source,out)
    else:evaluate(x.source,out)
if __name__=="__main__":main()
