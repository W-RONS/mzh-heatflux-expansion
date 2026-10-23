from pathlib import Path
import json,tempfile,time,os
import numpy as np
from scipy.optimize import least_squares
import os
R=Path(os.environ['REPRO_RUN_DIR'])
os.environ['NUMBA_CACHE_DIR']=str(R/'work/numba')
from numba import njit
@njit(cache=False)
def spring(z,G,a):
 z=max(-10.,min(10.,z));v=2*G/a*(np.exp(a*z)-np.exp(-a*z/2));d=2*G*(np.exp(a*z)+.5*np.exp(-a*z/2));return v,d
@njit(cache=False)
def predict(lam,tt,pars):
 Gi,Gv,tau,Y,H1,H3,a=pars;n=len(lam);ss=np.zeros(n);pp=np.zeros(n);vv=np.zeros(n);lm=np.zeros(n);p=0.;v=0.;zlast=0.
 for i in range(1,n):
  dt=tt[i]-tt[i-1];zz=np.log(lam[i]);vold=v;pold=p
  # Elastic predictor / implicit multiplicative Maxwell flow.
  for _ in range(12):
   sv,dv=spring(zz-p-v,Gv,a);f=v-vold-dt*sv/(3*Gv*tau);v-=f/(1+dt*dv/(3*Gv*tau))
   if abs(f)<1e-11:break
  si,di=spring(zz-p,Gi,a);sv,dv=spring(zz-p-v,Gv,a);st=si+sv
  if st>Y+H1*p+H3*p*p*p:
   for _ in range(20):
    si,di=spring(zz-p,Gi,a);sv,dv=spring(zz-p-v,Gv,a);f1=si+sv-Y-H1*p-H3*p*p*p;f2=v-vold-dt*sv/(3*Gv*tau)
    a11=-(di+dv)-H1-3*H3*p*p;a12=-dv;a21=dt*dv/(3*Gv*tau);a22=1+a21;det=a11*a22-a12*a21
    dp=(-f1*a22+a12*f2)/det;dd=(-a11*f2+a21*f1)/det
    p=max(pold,p+dp);v+=dd
    if abs(dp)+abs(dd)<1e-10:break
   si,di=spring(zz-p,Gi,a);sv,dv=spring(zz-p-v,Gv,a);st=si+sv
  elif st<0:
   # Specimen may buckle/slacken. Solve zero load contour, not compress the solid.
   zm=p+Gv/(Gi+Gv)*v
   for _ in range(15):
    si,di=spring(zm-p,Gi,a);sv,dv=spring(zm-p-v,Gv,a);f1=si+sv;f2=v-vold-dt*sv/(3*Gv*tau)
    a11=di+dv;a12=-dv;a21=-dt*dv/(3*Gv*tau);a22=1+dt*dv/(3*Gv*tau);det=a11*a22-a12*a21
    dz=(-f1*a22+a12*f2)/det;dd=(-a11*f2+a21*f1)/det;zm+=dz;v+=dd
    if abs(dz)+abs(dd)<1e-10:break
   zz=zm;st=0.
  ss[i]=max(st,0.)/np.exp(zz);pp[i]=p;vv[i]=v;lm[i]=np.exp(zz)
 lm[0]=lam[0];return ss,pp,vv,lm

def dump(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False)+'\n')
raw=np.loadtxt(R/'inputs/TBBA_raw_merged.csv',delimiter=',',skiprows=1);idx=np.unique(np.r_[np.arange(0,len(raw),5),len(raw)-1]);a=raw[idx];t=a[:,0];e=a[:,2]/25.;obs=a[:,1]/(4*.714)*1000;cy=a[:,3].astype(int);rate=np.gradient(e,t)
# Observation channel is calibrated independently of material: one global smooth
# offset drift from low-strain unloading. It is never assigned to the solid law.
floor=(e<.01)&(rate<-.005)&(cy%5!=0);ft=t[floor];fo=obs[floor]
# Two-parameter global linear drift is identifiable over this record; the
# previous saturating nuisance hit its amplitude bound and was rejected.
b0,slope=np.linalg.lstsq(np.c_[np.ones(len(ft)),ft],fo,rcond=None)[0]
baseline=b0+slope*t

train=(cy%5!=0)&(np.arange(len(cy))%4==0);val=cy%5==0
mon=[]
for name in ['A','B','C']:
 x=np.loadtxt(R/f'inputs/monotonic_{name}.csv',delimiter=',',skiprows=1);peak=np.argmax(x[:,2]);x=x[:peak+1];ii=np.unique(np.r_[np.arange(0,len(x),20),len(x)-1]);x=x[ii];x[:,0]-=x[0,0];x[:,2]/=1000.;mon.append(x)
# Freeze datasets, heldout split, mechanics and nuisance interpretation before optimization.
plan=dict(model='finite coaxial Ogden equilibrium + multiplicative Maxwell + associated uniaxial J2 limit, linear+cubic isotropic hardening',mechanics_parameters=['Ginf_kPa','Gv_kPa','tau_s','Y_kPa','H1_kPa','H3_kPa','alpha'],calibration='cycle numbers not divisible by 5; monotonic specimens A and B, peak-before-drop only',validation='cycles divisible by 5, full history still advanced; monotonic specimen C completely withheld',single_rate_identifiability='Relaxation spectrum conditional on this model; multiple rates/holds unavailable; no claim of unique spectrum',intrinsic_bulk_modulus_Pa=1.25e9,intrinsic_bulk_relaxation=False,wrinkle='tensile coupon observation law only; not solid intrinsic compression law',nuisance_baseline={'b0_kPa':b0,'slope_kPa_per_s':slope,'model':'one global linear observation drift','calibration':'low-strain unloading in training cycles; one smooth global curve, not per-cycle offsets','interpretation':'unresolved specimen/fixture/background drift surrogate; raw measurements unchanged; not transferred to mechanics'},macro_run_authorized=False)
dump(R/'inputs/joint_fit_plan.json',plan)
# Each curve/strain band gets balanced normalized residuals. No specimen scale factors.
def residual(x):
 p=np.exp(x);s=predict(1+e,t,p)[0]+baseline;out=[(s[train]-obs[train])/.18e3/np.sqrt(train.sum())]
 for xx in mon[:2]:
  sm=predict(1+xx[:,1],xx[:,0],p)[0];er=sm-xx[:,2]
  for lo,hi,scale in [(0,.3,180),(.3,1.5,450),(1.5,20,1500)]:
   mask=(xx[:,1]>=lo)&(xx[:,1]<hi);out.append(er[mask]/scale/np.sqrt(mask.sum())*.6)
 return np.concatenate(out)
lo=np.log([1.,1.,.03,1.,.001,.001,.6]);hi=np.log([2000.,20000.,100.,1000.,1e4,1e5,4.])
starts=[[200.,2200.,.167,176.,66.,100.,2.],[200.,2200.,.5,120.,66.,1000.,1.5],[100.,1500.,1.,150.,10.,1000.,2.],[150.,2500.,.2,150.,100.,10.,2.5]]
solutions=[];tic=time.monotonic()
for j,start in enumerate(starts):
 fit=least_squares(residual,np.log(start),bounds=(lo,hi),max_nfev=180,diff_step=3e-4,ftol=1e-7,xtol=1e-7,gtol=1e-7)
 loss=float(np.sum(residual(fit.x)**2));p=np.exp(fit.x);solutions.append(dict(loss=loss,parameters=p.tolist(),nfev=fit.nfev));dump(R/'data/joint_fit_checkpoint.json',solutions);print('FIT',j,loss,p,'seconds',time.monotonic()-tic,flush=True)
p=np.array(min(solutions,key=lambda x:x['loss'])['parameters']);pred,ep,ev,lm=predict(1+e,t,p);predobs=pred+baseline
metrics={}
for name,mask in [('train',train),('heldout',val),('all100',np.ones(len(cy),bool)),('early',cy<=10),('late',cy>=81)]:
 err=predobs[mask]-obs[mask];metrics[name]=dict(RMSE_kPa=float(np.sqrt(np.mean(err*err))),NRMSE_fixed180kPa=float(np.sqrt(np.mean(err*err))/180))
for k,x in enumerate(mon):
 sm,pm,vm,lmm=predict(1+x[:,1],x[:,0],p);np.savetxt(R/f'data/monotonic_{"ABC"[k]}_fit.csv',np.c_[x,sm,pm,vm],delimiter=',',header='time_s,strain,observed_kPa,predicted_kPa,log_plastic,log_viscous',comments='');err=sm-x[:,2];metrics['mono_'+"ABC"[k]]=dict(RMSE_kPa=float(np.sqrt(np.mean(err*err))),NRMSE_peak=float(np.sqrt(np.mean(err*err))/max(x[:,2])),heldout=k==2)
np.savetxt(R/'data/cyclic_joint_fit.csv',np.c_[t,e,obs,predobs,pred,baseline,ep,ev,lm,cy],delimiter=',',header='time_s,strain,observed_kPa,predicted_observation_kPa,predicted_material_kPa,nuisance_baseline_kPa,log_plastic,log_viscous,contour_lambda,cycle',comments='')
card=dict(parameters=dict(zip(plan['mechanics_parameters'],p.tolist())),metrics=metrics,multistart=solutions,finite_3D_validation=False,SC_updated=False,native_macro_verified=False,physical_validation=False)
dump(R/'inputs/TBBA_joint_candidate.json',card);print('FINAL',json.dumps(card),flush=True)
