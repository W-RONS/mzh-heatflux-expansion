from pathlib import Path
import json,tempfile
import numpy as np
import pandas as pd
import os
R=Path(os.environ['REPRO_RUN_DIR'])
small=json.loads((R/'data/small_strain_SC.json').read_text()); G=small['G_Pa']/1e9;K=small['K_Pa']/1e9
names=['I2bar-I1bar','(I1bar-3)^2','(J-1)^3/3','(J-1)^4/4','(J-1)*(I1bar-3)','(J-1)^2*(I1bar-3)']
def features(l):
 J=np.prod(l,axis=-1); q=l*l; I1=np.sum(q,axis=-1);I2=q[...,0]*q[...,1]+q[...,0]*q[...,2]+q[...,1]*q[...,2]
 x=I1/J**(2/3)-3;y=I2/J**(4/3)-3;d=J-1
 return np.stack([G/2*x+K/2*d*d,y-x,x*x,d**3/3,d**4/4,d*x,d*d*x],axis=-1)
def grad(l):
 out=[]
 for i in range(3):
  lc=l.astype(complex);lc[...,i]+=1e-25j;out.append(features(lc).imag/1e-25)
 return np.stack(out,axis=-2)
paths={p.stem:pd.read_csv(p) for p in (R/'data').glob('*.csv') if p.stem.startswith(('train_','validate_','refine_','check_'))}
train=[n for n in paths if n.startswith('train_')];X=[];Y=[]
for n in train:
 t=paths[n];l=t[['L1','L2','L3']].to_numpy();p=t[['P1_Pa','P2_Pa','P3_Pa']].to_numpy()/1e9;gg=grad(l)
 scale=max(np.max(np.abs(p)),.01)*np.sqrt(len(t));X.append(gg[...,1:].reshape(-1,6)/scale);Y.append((p-gg[...,0]).ravel()/scale)
X=np.concatenate(X);Y=np.concatenate(Y)
models=[]
for ix in [[],[2,3],[0,2,3,4],[0,1,2,3,4,5]]:
 c=np.zeros(6)
 if ix:c[ix]=np.linalg.lstsq(X[:,ix],Y,rcond=None)[0]
 metrics={}
 for n,t in paths.items():
  if n=='check_homogeneous_limit':continue
  l=t[['L1','L2','L3']].to_numpy();p=t[['P1_Pa','P2_Pa','P3_Pa']].to_numpy()/1e9;gg=grad(l);pred=gg[...,0]+gg[...,1:]@c
  den=max(np.max(np.abs(p)),1e-8)
  metrics[n]={'max_component_error_over_path_peak':float(np.max(np.abs(pred-p))/den),'NRMSE_over_path_peak':float(np.sqrt(np.mean((pred-p)**2))/den)}
 models.append(dict(indices=ix,coefficients_GPa=c.tolist(),metrics=metrics))
 print(ix,c,'maxtrain',max(metrics[n]['max_component_error_over_path_peak'] for n in train),'val',[(n,metrics[n]['max_component_error_over_path_peak']) for n in metrics if n.startswith('validate_')])
(R/'data/macro_surrogate_candidates.json').write_text(json.dumps(dict(basis=names,models=models),indent=2))
# Step refinement / reversibility / isotropy, independently from solver residual.
checks={}
for n in ['hydro_expand','isochoric_uniaxial','triaxial_A']:
 coarse=paths[('validate_' if n=='triaxial_A' else 'train_')+n];fine=paths['refine_'+n].iloc[::2]
 a=coarse[['P1_Pa','P2_Pa','P3_Pa']].to_numpy();b=fine[['P1_Pa','P2_Pa','P3_Pa']].to_numpy();checks['refinement_'+n]=float(np.max(np.abs(a-b))/np.max(np.abs(b)))
t=paths['check_reversible_loop'];w=t['macro_path_work_J_m3'].to_numpy();checks['loop_artificial_work_fraction']=float(abs(w[-1])/max(abs(w)))
a=paths['validate_triaxial_A'][['P1_Pa','P2_Pa','P3_Pa']].to_numpy();b=paths['validate_permuted_A'][['P2_Pa','P3_Pa','P1_Pa']].to_numpy();checks['permutation_relative_error']=float(np.max(abs(a-b))/np.max(abs(a)))
t=paths['check_small_shear'].iloc[-1];checks['small_G_relative_error']=float(abs((t.P1_Pa-t.P2_Pa)/4e-5/(G*1e9)-1))
t=paths['check_10MPa_uniaxial_preload'].iloc[-1];checks['preload_reference_SC']={k:float(t[k]) for k in ['L1','L2','L3','J','porosity','P3_Pa']}
(R/'data/independent_path_checks.json').write_text(json.dumps(checks,indent=2));print(checks)
