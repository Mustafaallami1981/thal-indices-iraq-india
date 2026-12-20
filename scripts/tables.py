import pandas as pd, numpy as np, sys
IQ,IN,OUT=sys.argv[1:4]
iq=pd.read_excel(IQ).iloc[:,:12]
for c in iq.columns[1:]: iq[c]=pd.to_numeric(iq[c],errors='coerce')
iq=iq.rename(columns={'HBG':'HB','HBA2':'HbA2','HBF':'HbF','S':'HbS'})
iq=iq[iq.HbA2.notna()]
iq=iq[iq.MCV.between(40,130)&iq.HB.between(3,22)&iq.MCH.between(10,45)&iq.HbA2.between(0.5,10)&(iq.Age<=100)]
iq=iq[iq.HbS.isna()]; iq=iq[iq.HbF.fillna(0)<10]
iq.loc[~iq.RBC.between(2,9),'RBC']=np.nan; iq['y']=(iq.HbA2>=3.5).astype(int)
ind=pd.read_csv(IN); ind['Dx']=ind.Diagnosis.str.strip(); ind=ind[ind.Dx.isin(['Normal','Beta Thalassaemia carrier'])].copy()
ind['y']=(ind.Dx!='Normal').astype(int); ind=ind.rename(columns={'RDWcv':'RDW'})
ind['Age_y']=ind.Age.str.extract(r'(\d+)\s*Y')[0].astype(float)
iq['Age_y']=iq.Age; iq['male']=iq.Gender==1; ind['male']=ind.Gender.str.strip()=='Male'
def med(s): s=s.dropna(); return f"{s.median():.1f} ({s.quantile(.25):.1f}–{s.quantile(.75):.1f}) [n={len(s)}]" if len(s) else '—'
rows=[]
for var,lab in [('Age_y','Age, years'),('HB','Hb, g/dL'),('RBC','RBC, ×10¹²/L'),('MCV','MCV, fL'),('MCH','MCH, pg'),('RDW','RDW-CV, %'),('HbA2','HbA2, %'),('HbF','HbF, %'),('Iron','Serum iron*')]:
    r=[lab]
    for d in (iq,ind):
        for g in (0,1):
            dd=d[d.y==g]; r.append(med(dd[var]) if var in dd else '—')
    rows.append(r)
r=['Male sex, n (%)']
for d in (iq,ind):
    for g in (0,1):
        dd=d[d.y==g]; r.append(f"{dd.male.sum()} ({100*dd.male.mean():.1f})")
rows.insert(0,r)
r=['Total, n']
for d in (iq,ind):
    for g in (0,1): r.append(str((d.y==g).sum()))
rows.insert(0,r)
t1=pd.DataFrame(rows,columns=['Characteristic','Iraq non-carrier','Iraq BTT','India normal','India BTT'])
t1.to_csv(OUT+'/table1_characteristics.csv',index=False)
# Table 2 counts at cutoffs, MCV<80
IDX={'Mentzer':(lambda d:d.MCV/d.RBC,13,['RBC']),'Ehsani':(lambda d:d.MCV-10*d.RBC,15,['RBC']),'Srivastava':(lambda d:d.MCH/d.RBC,3.8,['RBC']),
'Sirdah':(lambda d:d.MCV-d.RBC-3*d.HB,27,['RBC']),'England–Fraser':(lambda d:d.MCV-d.RBC-5*d.HB-3.4,0,['RBC']),'Shine–Lal':(lambda d:d.MCV**2*d.MCH/100,1530,[]),
'MCH':(lambda d:d.MCH,27,[]),'Green–King':(lambda d:d.MCV**2*d.RDW/(100*d.HB),65,['RDW']),'RDW index':(lambda d:d.MCV*d.RDW/d.RBC,220,['RBC','RDW'])}
T2={'MCV':(66.26,10.488,80.302,6.927),'MCH':(19.658,4.647,27.487,2.747),'MCHC':(29.479,7.808,34.139,1.349),'RBC':(4.3,0.798,5.16,1.612),'HB':(8.472,2.501,11.876,1.549)}
def pooled(m1,s1,m2,s2,n1=1080,n2=1040):
    m=(n1*m1+n2*m2)/(n1+n2); v=(n1*(s1**2+(m1-m)**2)+n2*(s2**2+(m2-m)**2))/(n1+n2); return m,np.sqrt(v)
P={k:pooled(*v) for k,v in T2.items()}
for d in (iq,ind): d['MCHC']=d.MCH/d.MCV*100 if d is iq else d['MCHC']
def bas(d,s):
    z={k:(d[k]-P[k][0])/P[k][1] for k in P}; return 0.974+3.3823*z['MCV']+s*5.5531*z['MCH']+0.2578*z['MCHC']-0.1959*z['RBC']-4.2282*z['HB']
def wilson(k,n,z=1.96):
    p=k/n; den=1+z*z/n; c=(p+z*z/(2*n))/den; h=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/den; return 100*(c-h),100*(c+h)
rows=[]
for name,(f,cut,req) in list(IDX.items())+[('Basrah Score, Eq. 1 (MCH −)',(None,None,['RBC'])),('Basrah Score, Table 6 (MCH +)',(None,None,['RBC']))]:
    r=[name]
    for d in (iq[iq.MCV<80],ind[ind.MCV<80]):
        if any(q not in d.columns for q in req): r+=['—','—']; continue
        dd=d.dropna(subset=['MCV','MCH','HB']+req)
        if name.startswith('Basrah'): p=bas(dd,-1 if '−' in name else 1)<=0
        else: p=f(dd)<cut
        y=dd.y==1; tp=(p&y).sum(); tn=(~p&~y).sum()
        a,b=wilson(tp,y.sum()); c,e=wilson(tn,(~y).sum())
        r+=[f"{tp}/{y.sum()} ({100*tp/y.sum():.1f}; {a:.1f}–{b:.1f})",f"{tn}/{(~y).sum()} ({100*tn/(~y).sum():.1f}; {c:.1f}–{e:.1f})"]
    rows.append(r)
t2=pd.DataFrame(rows,columns=['Index','Iraq sensitivity','Iraq specificity','India sensitivity','India specificity'])
t2.to_csv(OUT+'/table2_cutoffs.csv',index=False)
pd.set_option('display.width',250,'display.max_colwidth',60); print(t1.to_string()); print(t2.to_string())
# Figure 2 source data
fd=iq[iq.Iron.notna()][['Iron','HbA2','MCV','y']]; fd.to_csv(OUT+'/figure2_source_data.csv',index=False)
