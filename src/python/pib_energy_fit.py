exec((__import__('pathlib').Path(__file__).resolve().parent/'pib_energy_features.py').read_text().split('models=[]')[0])
from scipy.optimize import linprog
# Restricted operating envelope proposed after broad-domain fit failure; distinct from free eigen-expansion.
limit=.05
X=[];Y=[];maskmap={}
for n in train:
 t=paths[n];l=t[['L1','L2','L3']].to_numpy();mask=np.max(abs(np.log(l)),axis=1)<=limit+1e-10;maskmap[n]=mask;l=l[mask];p=t[['P1_Pa','P2_Pa','P3_Pa']].to_numpy()[mask]/1e9;gg=grad(l)
 scale=max(np.max(np.abs(p)),.01);X.append(gg[...,1:].reshape(-1,6)/scale);Y.append((p-gg[...,0]).ravel()/scale)
X=np.concatenate(X);Y=np.concatenate(Y);sc=np.max(abs(X),axis=0);A=X/sc
res=linprog(np.r_[np.zeros(6),1.],A_ub=np.r_[np.c_[A,-np.ones(len(Y))],np.c_[-A,-np.ones(len(Y))]],b_ub=np.r_[Y,-Y],bounds=[(None,None)]*6+[(0,None)],method='highs');c=res.x[:6]/sc
met={}
for n,t in paths.items():
 if n=='check_homogeneous_limit':continue
 l=t[['L1','L2','L3']].to_numpy();mask=np.max(abs(np.log(l)),axis=1)<=limit+1e-10;l=l[mask];p=t[['P1_Pa','P2_Pa','P3_Pa']].to_numpy()[mask]/1e9;gg=grad(l);pred=gg[...,0]+gg[...,1:]@c;den=max(np.max(np.abs(p)),1e-8)
 met[n]={'n_in_envelope':len(l),'n_full_path':len(t),'max_error_over_in_envelope_path_peak':float(np.max(abs(pred-p))/den),'NRMSE_over_in_envelope_path_peak':float(np.sqrt(np.mean((pred-p)**2))/den)}
print('OPERATING',res.fun,c,met)
(R/'data/macro_operating_envelope_fit.json').write_text(json.dumps(dict(log_mechanical_principal_stretch_limit=limit,basis=names,coefficients_GPa=c.tolist(),minimax_training_error=res.fun,metrics=met),indent=2))
