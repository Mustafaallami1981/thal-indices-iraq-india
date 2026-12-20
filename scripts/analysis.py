import pandas as pd, numpy as np, sys, json
from sklearn.metrics import roc_auc_score
from scipy.stats import spearmanr, mannwhitneyu
rng=np.random.default_rng(42)
IQ,IN,OUT=sys.argv[1],sys.argv[2],sys.argv[3]
# ---------- load Iraq
iq=pd.read_excel(IQ).iloc[:,:12]
for c in iq.columns[1:]: iq[c]=pd.to_numeric(iq[c],errors='coerce')
iq=iq.rename(columns={'HBG':'HB','HBA2':'HbA2','HBF':'HbF','S':'HbS'})
n0=len(iq); excl={}
def drop(mask,name):
    global iq; excl[name]=int(mask.sum()); iq=iq[~mask]
drop(iq.HbA2.isna(),'missing HbA2')
drop(~(iq.MCV.between(40,130)&iq.HB.between(3,22)&iq.MCH.between(10,45)&iq.HbA2.between(0.5,10)&(iq.Age<=100)),'implausible/missing CBC')
drop(iq.HbS.notna(),'HbS variant')
drop(iq.HbF.fillna(0)>=10,'HbF>=10% (major/HPFH/deltabeta)')
iq.loc[~iq.RBC.between(2,9),'RBC']=np.nan
iq['MCHC']=iq.MCH/iq.MCV*100
iq['y']=(iq.HbA2>=3.5).astype(int)
iq['grey']=iq.HbA2.between(3.0,3.49)
print('Iraq start',n0,'excl',excl,'final',len(iq),'BTT',iq.y.sum())
# ---------- load India
ind=pd.read_csv(IN); ind['Dx']=ind.Diagnosis.str.strip()
ind=ind.rename(columns={'HB':'HB','RDWcv':'RDW'})
ind=ind[ind.Dx.isin(['Normal','Beta Thalassaemia carrier'])].copy()
ind['y']=(ind.Dx!='Normal').astype(int)
print('India normal+BTT',len(ind),'BTT',ind.y.sum())
# ---------- indices: value, cutoff, direction (BTT if value < cut)
IDX={
 'Mentzer':(lambda d:d.MCV/d.RBC,13,['RBC']),
 'Srivastava':(lambda d:d.MCH/d.RBC,3.8,['RBC']),
 'England-Fraser':(lambda d:d.MCV-d.RBC-5*d.HB-3.4,0,['RBC']),
 'Ehsani':(lambda d:d.MCV-10*d.RBC,15,['RBC']),
 'Sirdah':(lambda d:d.MCV-d.RBC-3*d.HB,27,['RBC']),
 'Shine-Lal':(lambda d:d.MCV**2*d.MCH/100,1530,[]),
 'Huber-Herklotz MCH/MCV':(lambda d:None,None,['skip']),
 'Green-King':(lambda d:d.MCV**2*d.RDW/(100*d.HB),65,['RDW']),
 'RDWI':(lambda d:d.MCV*d.RDW/d.RBC,220,['RBC','RDW']),
 'MCV alone':(lambda d:d.MCV,None,[]),
 'MCH alone':(lambda d:d.MCH,27,[]),
}
# Basrah Score approx: standardise with pooled moments reconstructed from Mahmood 2025 Table 2 (n IDA 1080, BTT 1040)
T2={'MCV':(66.26,10.488,80.302,6.927),'MCH':(19.658,4.647,27.487,2.747),'MCHC':(29.479,7.808,34.139,1.349),'RBC':(4.3,0.798,5.16,1.612),'HB':(8.472,2.501,11.876,1.549)}
def pooled(m1,s1,m2,s2,n1=1080,n2=1040):
    m=(n1*m1+n2*m2)/(n1+n2); v=(n1*(s1**2+(m1-m)**2)+n2*(s2**2+(m2-m)**2))/(n1+n2); return m,np.sqrt(v)
P={k:pooled(*v) for k,v in T2.items()}
def basrah(d,mch_sign):
    z={k:(d[k]-P[k][0])/P[k][1] for k in P}
    return 0.974+3.3823*z['MCV']+mch_sign*5.5531*z['MCH']+0.2578*z['MCHC']-0.1959*z['RBC']-4.2282*z['HB']  # >0 = IDA
def boot_auc(y,s,B=1000):
    y=np.asarray(y); s=np.asarray(s); a=[]
    for _ in range(B):
        i=rng.integers(0,len(y),len(y))
        if y[i].min()==y[i].max(): continue
        a.append(roc_auc_score(y[i],s[i]))
    return np.percentile(a,[2.5,97.5])
rows=[]
def evaluate(d,cohort,subset):
    for name,(f,cut,req) in IDX.items():
        if 'skip' in req or any(r not in d.columns for r in req): continue
        dd=d.dropna(subset=['MCV','MCH','HB']+req)
        if dd.y.nunique()<2 or len(dd)<30: continue
        v=f(dd); s=-v  # lower index => BTT
        auc=roc_auc_score(dd.y,s); lo,hi=boot_auc(dd.y,s)
        r=dict(cohort=cohort,subset=subset,index=name,n=len(dd),n_btt=int(dd.y.sum()),AUC=round(auc,3),AUC_lo=round(lo,3),AUC_hi=round(hi,3))
        if cut is not None:
            p=v<cut; y=dd.y==1
            r.update(sens=round((p&y).sum()/y.sum(),3),spec=round((~p&~y).sum()/(~y).sum(),3),youden=round((p&y).sum()/y.sum()+(~p&~y).sum()/(~y).sum()-1,3))
        rows.append(r)
    dd=d.dropna(subset=['MCV','MCH','HB','RBC','MCHC'])
    if dd.y.nunique()==2 and len(dd)>=30:
        for sg,lab in [(-1,'Basrah (eq.1, MCH -)'),(1,'Basrah (Table 6, MCH +)')]:
            b=basrah(dd,sg); s=-b; auc=roc_auc_score(dd.y,s); lo,hi=boot_auc(dd.y,s)
            p=b<=0; y=dd.y==1
            rows.append(dict(cohort=cohort,subset=subset,index=lab,n=len(dd),n_btt=int(dd.y.sum()),AUC=round(auc,3),AUC_lo=round(lo,3),AUC_hi=round(hi,3),sens=round((p&y).sum()/y.sum(),3),spec=round((~p&~y).sum()/(~y).sum(),3),youden=round((p&y).sum()/y.sum()+(~p&~y).sum()/(~y).sum()-1,3)))
evaluate(iq[iq.MCV<80],'Iraq','MCV<80')
evaluate(ind[ind.MCV<80],'India','MCV<80')
evaluate(ind,'India','all')
evaluate(iq,'Iraq','all')
res=pd.DataFrame(rows); res.to_csv(OUT+'/index_performance.csv',index=False)
pd.set_option('display.width',200); print(res.to_string())
# ---------- iron vs HbA2 (Iraq)
ir=iq.dropna(subset=['Iron'])
nb=ir[ir.y==0]; bt=ir[ir.y==1]
out={}
for lab,d in [('all',ir),('HbA2<3.5',nb),('HbA2>=3.5',bt)]:
    r,p=spearmanr(d.Iron,d.HbA2); out[lab]=dict(n=len(d),rho=round(r,3),p=float(f'{p:.2g}'))
# partial: residualise on MCV
import numpy.linalg as la
def resid(a,b): X=np.c_[np.ones(len(b)),b]; return a-X@la.lstsq(X,a,rcond=None)[0]
r,p=spearmanr(resid(nb.Iron.rank().values,nb.MCV.rank().values),resid(nb.HbA2.rank().values,nb.MCV.rank().values)); out['HbA2<3.5 partial|MCV']=dict(n=len(nb),rho=round(r,3),p=float(f'{p:.2g}'))
ir=ir.assign(band=pd.cut(ir.HbA2,[0,2.99,3.49,10],labels=['<3.0','3.0-3.49','>=3.5']))
out['iron_by_band']=ir.groupby('band',observed=True).Iron.describe()[['count','25%','50%','75%']].round(2).to_dict('index')
q=ir.Iron.quantile([1/3,2/3]).values
ir['tert']=pd.cut(ir.Iron,[-1,q[0],q[1],1e9],labels=['T1 low','T2','T3 high'])
out['grey_or_btt_by_iron_tertile']=ir.groupby('tert',observed=True).apply(lambda d:dict(n=len(d),grey=int(d.grey.sum()),btt=int(d.y.sum()),HbA2_median=float(d.HbA2.median()))).to_dict()
# microcytic + HbA2 normal (possible masked or alpha/IDA): low iron proportion
mc=ir[(ir.MCV<75)&(ir.y==0)]
out['microcytic_nonBTT_n']=len(mc); out['microcytic_nonBTT_iron_median']=float(mc.Iron.median())
json.dump(out,open(OUT+'/iron_hba2.json','w'),indent=1,default=str); print(json.dumps(out,indent=1,default=str))
json.dump(dict(iraq_start=n0,exclusions=excl,iraq_final=len(iq),iraq_btt=int(iq.y.sum()),iraq_rbc=int(iq.RBC.notna().sum()),iraq_iron=int(iq.Iron.notna().sum()),india_n=len(ind),india_btt=int(ind.y.sum()),basrah_pooled_scaler={k:[round(a,3),round(b,3)] for k,(a,b) in P.items()}),open(OUT+'/cohort_summary.json','w'),indent=1)
