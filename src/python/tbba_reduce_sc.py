from pathlib import Path
import json,tempfile
import numpy as np
from scipy.optimize import minimize_scalar
import os
R=Path(os.environ['REPRO_RUN_DIR'])
q=json.loads((R/'inputs/TBBA_joint_candidate.json').read_text())['parameters'];a=np.genfromtxt(R/'data/TBBA_updated_SC_spectrum.csv',delimiter=',',names=True);w=a['omega_rad_s'];y=np.array([a['K_storage_Pa']+1j*a['K_loss_Pa'],a['G_storage_Pa']+1j*a['G_loss_Pa']]);dc=y[:,0].real;span=y[:,-1].real-dc
train=np.arange(len(w))[1::2];val=np.arange(len(w))[2::2]
def evaluate(lt,ids,ret=False):
 tau=np.exp(lt);z=1j*w[ids]*tau/(1+1j*w[ids]*tau);co=np.array([np.vdot(z,(yj-d)[ids]).real/np.vdot(z,z).real for yj,d in zip(y,dc)]);pred=dc[:,None]+co[:,None]*z
 return (tau,co,pred) if ret else float(np.mean(abs((pred-y[:,ids])/span[:,None])**2))
s=minimize_scalar(lambda t:evaluate(t,train),bounds=tuple(np.log([q['tau_s']/10,q['tau_s']*10])),method='bounded',options={'xatol':1e-12});tau,co,_=evaluate(s.x,train,True);zz=1j*w[val]*tau/(1+1j*w[val]*tau);pred=dc[:,None]+co[:,None]*zz;err=np.max(abs(pred-y[:,val])/span[:,None],axis=1);assert np.all(co>0) and max(err)<.01
card=dict(binder='TBBA',type='linear_unyielded_self_consistent_reference_with_nonlinear_interface_separate',K_infinity_Pa=float(dc[0]),G_infinity_Pa=float(dc[1]),K_instantaneous_Pa=float(dc[0]+co[0]),G_instantaneous_Pa=float(dc[1]+co[1]),density_kg_m3=1478.2958398112755,branches=[dict(tau_s=float(tau),K_Pa=float(co[0]),G_Pa=float(co[1]))],intrinsic_binder_bulk_relaxation=False,effective_bulk_relaxation=True,withheld_spectrum_error_over_relaxation_span=err.tolist(),physical_validation=False,full_nonlinear_composite_law=False)
(R/'inputs/TBBA_updated_linear_SC_card.json').write_text(json.dumps(card,indent=2))
meta=json.loads((R/'data/updated_SC_receipt.json').read_text());phi=meta['phi'];K=np.array(meta['phase_K_Pa']);G=np.array(meta['phase_G_instantaneous_Pa']);kc=y[0];gc=y[1];zet=gc*(9*kc+8*gc)/(6*(kc+2*gc));gb=(q['Ginf_kPa']+q['Gv_kPa']*1j*w*q['tau_s']/(1+1j*w*q['tau_s']))*1e3
kernels=[]
for j in range(4):
 kernel={}
 for key,yy in [('AK',(kc+4*gc/3)/(K[j]+4*gc/3)),('AG',(gc+zet)/((gb if j==2 else G[j])+zet))]:
  d=float(yy[0].real);ss=max(abs(yy-d))
  def obj(lt,ret=False):
   tt=np.exp(lt);z=1j*w[train]*tt/(1+1j*w[train]*tt);amp=float(np.vdot(z,(yy-d)[train]).real/np.vdot(z,z).real);return (tt,amp) if ret else float(np.mean(abs((d+amp*z-yy[train])/ss)**2))
  opt=minimize_scalar(obj,bounds=tuple(np.log([q['tau_s']/10,q['tau_s']*10])),method='bounded',options={'xatol':1e-13});tt,amp=obj(opt.x,True);error=float(np.max(abs(d+amp*1j*w[val]*tt/(1+1j*w[val]*tt)-yy[val]))/ss);assert error<.002
  kernel[key]=dict(DC=d,branch=amp,tau_s=tt,independent_error_relative_span=error)
 kernels.append(kernel)
b=dict(K_Pa=1.25e9,G_infinity_Pa=q['Ginf_kPa']*1e3,G_branch_Pa=[q['Gv_kPa']*1e3],tau_s=[q['tau_s']],yield_initial_Pa=q['Y_kPa']*1e3,isotropic_linear_hardening_Pa=q['H1_kPa']*1e3,isotropic_cubic_hardening_Pa=q['H3_kPa']*1e3,alpha_Ogden=q['alpha'],small_strain_linearization_only=True)
params=dict(phi=phi,K_Pa=K.tolist(),G_elastic_Pa=G.tolist(),binder=b,phase_kernels=kernels,whole_linear_card=card)
(R/'inputs/incremental_sc_parameters.json').write_text(json.dumps(params,indent=2));print('SC_REDUCTION',card)
