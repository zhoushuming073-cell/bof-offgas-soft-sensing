from dro import *
from pathlib import Path
f=pd.read_csv(R/'dro_folds.csv');rows=[]
for h in H:
 tr=tuple(j for j in H if j!=h);s=f[(f.setting=='45')&(f.split=='mixed_LOHO')&(f.heat==h)]
 if len(s)==14:continue
 assert len(s)==0,(h,len(s))
 for g in (0,1):
  d=45
  for kind in GR:
   pars,inner=choose(tr,g,'45',kind);y=arr(h,d,g)[-1];v=pred(tr,h,d,g,kind,*pars);rows.append(dict(setting='45',split='mixed_LOHO',train=';'.join(tr),heat=h,gas=('CO2','CO')[g],model=kind,lead=d,alpha=pars[0],epsilon=pars[1],gate=pars[2],distance=dist(tr,h),inner=inner,r2=old.r2(y,v),rmse=np.sqrt(np.mean((y-v)**2))))
f=pd.concat([f,pd.DataFrame(rows)],ignore_index=True);assert len(f)==3640;assert not f.duplicated(['setting','split','train','heat','gas','model']).any();f.to_csv(R/'dro_folds_final.csv',index=False);s=f.groupby(['setting','split','gas','model']).agg(r2=('r2','mean'),rmse=('rmse','mean'),worst=('r2','min'),negative=('r2',lambda x:(x<0).sum()),n=('r2','size')).reset_index();s.to_csv(R/'dro_summary_final.csv',index=False);print('repaired rows',len(rows),'total',len(f));print(s.query("gas=='CO2' and split=='mixed_LOHO'").pivot(index='setting',columns='model',values='r2').round(4).to_string())
