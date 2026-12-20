import pandas as pd, numpy as np, sys
df=pd.read_excel(sys.argv[1]).iloc[:,:12]
for col in df.columns[1:]: df[col]=pd.to_numeric(df[col],errors="coerce")
print(df[['Unnamed: 12']] if 'Unnamed: 12' in df else '')
print('HbA2 describe',df.HBA2.describe().round(2).to_dict())
print('HbA2 bins',pd.cut(df.HBA2,[-1,2,3,3.5,4,6,8,10,1000]).value_counts().sort_index().to_dict())
imp=( (df.Age>100)|(df.MCV>130)|(df.MCV<40)|(df.HBG>22)|(df.MCH>45)|(df.HBA>100)|(df.RBC>9)|(df.HBA2>10) )
print('implausible rows',imp.sum()); print(df[imp].head(15).to_string())
c=df[~imp]
print('RBC present',c.RBC.notna().sum(),' Iron present',c.Iron.notna().sum(),' both',(c.RBC.notna()&c.Iron.notna()).sum())
print('HbF present',c.HBF.notna().sum())
print('Iron describe',c.Iron.describe().round(2).to_dict())
print('Iron quantiles',c.Iron.quantile([.05,.25,.5,.75,.95]).to_dict())
c=c.assign(btt=c.HBA2>=3.5)
print('BTT(HbA2>=3.5) n',c.btt.sum(),'of',len(c))
ir=c[c.Iron.notna()]
print('Iron subset: btt',ir.btt.sum(),'nonbtt',(~ir.btt).sum())
print('Spearman Iron vs HbA2 (non-BTT? all):',ir[['Iron','HBA2']].corr('spearman').iloc[0,1].round(3))
for g,d in ir.groupby('btt'): print(' btt',g,'spearman',d[['Iron','HBA2']].corr('spearman').iloc[0,1].round(3),'n',len(d))
lo=ir.Iron<ir.Iron.quantile(.33)
print('HbA2 median low-iron tertile',ir[lo].HBA2.median(),' others',ir[~lo].HBA2.median())
print('borderline 3.0-3.5 n',((c.HBA2>=3)&(c.HBA2<3.5)).sum())
print('age',c.Age.describe().round(1).to_dict(),' children<15',(c.Age<15).sum())
print('MCV<80',(c.MCV<80).sum())
