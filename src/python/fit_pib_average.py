from pathlib import Path
import os,json
import numpy as np
from scipy.optimize import minimize_scalar
ROOT=Path(os.environ['REPRO_ROOT']);R=Path(os.environ['REPRO_RUN_DIR']);grid=np.linspace(0,.3,601);a=np.loadtxt(R/'data/PIB_raw_merged.csv',delimiter=',',skiprows=1);loads=[];unloads=[]
def branch(e,s):
 order=np.argsort(e,kind='stable');e=e[order];s=s[order];u,ix,ct=np.unique(e,return_index=True,return_counts=True);y=np.add.reduceat(s,ix)/ct
 assert u[0]<=1e-5 and u[-1]>=.29999
 return np.interp(grid,u,y)
for k in range(1,101):
 q=a[a[:,3]==k];e=q[:,2]/25;s=q[:,1]/(4*.686)*1e6;i=int(np.argmax(e));loads.append(branch(e[:i+1],s[:i+1]));unloads.append(branch(e[i:],s[i:]))
loads=np.array(loads);unloads=np.array(unloads);center=((loads+unloads)/2).mean(0);lam=1+grid
base=lambda alpha:2/alpha*(lam**(alpha-1)-lam**(-alpha/2-1))
def evaluate(alpha):
 b=base(alpha);G=float(b@center/(b@b));return float(np.mean((G*b-center)**2))
opt=minimize_scalar(evaluate,bounds=(.5,10),method='bounded',options={'xatol':1e-10});alpha=float(opt.x);b=base(alpha);G=float(b@center/(b@b));error=float(np.sqrt(evaluate(alpha))/np.ptp(center));reference=json.loads((ROOT/'materials/PIB/PIB_average_Ogden_verified_card.json').read_text())
card=dict(reference,G_Pa=G,alpha=alpha,data_fit_NRMSE=error,native_COMSOL_verified=False,official_SC_inputs_modified='new run candidate only');(R/'inputs/PIB_average_Ogden_refitted.json').write_text(json.dumps(card,indent=2)+'\n')
p=json.loads((R/'inputs/parameters.json').read_text());p['G_Pa'][2]=G;p['alpha'][2]=alpha;(R/'inputs/parameters.json').write_text(json.dumps(p,indent=2)+'\n')
np.savetxt(R/'data/PIB_average_curves.csv',np.c_[grid,loads.mean(0),unloads.mean(0),center,G*b],delimiter=',',header='strain,mean_loading_Pa,mean_unloading_Pa,midpoint_Pa,Ogden_fit_Pa',comments='')
report={'G_Pa':G,'alpha':alpha,'NRMSE':error,'relative_G_difference_from_current':abs(G/reference['G_Pa']-1),'alpha_difference_from_current':abs(alpha-reference['alpha']),'all100_used_for_average_not_holdout':True,'zero_dissipation_is_model_assumption':True};report['reproduction_pass']=report['relative_G_difference_from_current']<1e-5 and report['alpha_difference_from_current']<1e-4;assert report['reproduction_pass'];(R/'data/PIB_average_reproduction.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report))
