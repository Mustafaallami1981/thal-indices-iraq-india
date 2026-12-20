import pandas as pd, numpy as np, matplotlib, sys
matplotlib.use('Agg'); import matplotlib.pyplot as plt
R=sys.argv[1]; IQ=sys.argv[2]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#666666','axes.labelcolor':'#191919','xtick.color':'#666666','ytick.color':'#666666'})
C={'Iraq':'#257de0','India':'#f47230'}
r=pd.read_csv(R+'/index_performance.csv'); r=r[r.subset=='MCV<80']
order=['Mentzer','Ehsani','Srivastava','Sirdah','England-Fraser','Shine-Lal','MCV alone','MCH alone','Basrah (Table 6, MCH +)','Basrah (eq.1, MCH -)','RDWI','Green-King']
order=[o for o in order if o in set(r['index'])]
fig,ax=plt.subplots(figsize=(6.3,4.6),dpi=250)
for k,(coh,off) in enumerate([('Iraq',-0.17),('India',0.17)]):
    d=r[r.cohort==coh].set_index('index')
    for i,o in enumerate(order):
        if o not in d.index: continue
        y=i+off; row=d.loc[o]
        ax.plot([row.AUC_lo,row.AUC_hi],[y,y],color=C[coh],lw=2,solid_capstyle='round')
        ax.plot(row.AUC,y,'o',ms=6,color=C[coh],mec='white',mew=1.5,label=coh if i==0 else None)
ax.axvline(0.5,color='#9c9c9c',lw=1,ls='--'); ax.text(0.505,len(order)-0.4,'chance',color='#666666',fontsize=8)
lab=[o+(' (n=105, RBC subset)' if False else '') for o in order]
ax.set_yticks(range(len(order))); ax.set_yticklabels(order); ax.invert_yaxis()
ax.set_xlim(0.15,1.0); ax.set_xlabel('AUC (95% bootstrap CI), microcytic subjects (MCV < 80 fL)')
ax.grid(axis='x',color='#e6e6e6',lw=0.6); ax.set_axisbelow(True)
ax.legend(frameon=False,loc='lower left',title=None)
fig.tight_layout(); fig.savefig(R+'/Figure_1_AUC_forest.png'); fig.savefig(R+'/Figure_1.jpg',pil_kwargs={'quality':92})
# Figure 2 iron vs HbA2
iq=pd.read_excel(IQ).iloc[:,:12]
for c in iq.columns[1:]: iq[c]=pd.to_numeric(iq[c],errors='coerce')
ok=(iq.MCV.between(40,130)&iq.HBG.between(3,22)&iq.MCH.between(10,45)&iq.HBA2.between(0.5,10)&(iq.Age<=100)&iq.S.isna()&(iq.HBF.fillna(0)<10))
d=iq[ok&iq.Iron.notna()]
fig,ax=plt.subplots(figsize=(5.2,4.0),dpi=250)
ax.axhspan(3.0,3.5,color='#f2f2f2',zorder=0); ax.text(41,3.25,'borderline 3.0–3.4%',va='center',ha='right',fontsize=8,color='#666666')
ax.axhline(3.5,color='#9c9c9c',lw=1,ls='--'); ax.text(41,3.62,'carrier cut-off 3.5%',ha='right',fontsize=8,color='#666666')
ax.scatter(d.Iron,d.HBA2,s=22,color=C['Iraq'],edgecolor='white',linewidth=0.8,alpha=0.85)
ax.set_xlabel('Serum iron (value as recorded; unit not confirmed)'); ax.set_ylabel('HbA2 (%) by HPLC')
ax.set_xlim(0,42); ax.grid(color='#e6e6e6',lw=0.6); ax.set_axisbelow(True)
ax.set_title(f'Ibn Al-Baladi cohort, n = {len(d)}',fontsize=9,color='#191919',loc='left')
fig.tight_layout(); fig.savefig(R+'/Figure_2_iron_HbA2.png'); fig.savefig(R+'/Figure_2.jpg',pil_kwargs={'quality':92})
print('iron>42 excluded from view:',(d.Iron>42).sum())
