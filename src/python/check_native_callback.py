from pathlib import Path
import os,json,ctypes as ct
import numpy as np
ROOT=Path(os.environ['REPRO_ROOT']);R=Path(os.environ['REPRO_RUN_DIR']);lib=ct.CDLL(str(R/'models/material/libtbba_sc_thermal.dylib'));ptr=ct.POINTER(ct.c_double);ip=ct.POINTER(ct.c_int)
lib.eval.argtypes=[ptr,ptr,ptr,ip,ptr,ip,ptr,ct.c_char_p];lib.eval.restype=ct.c_int;npv=ct.c_int(3);ns=ct.c_int(98);metrics={}
for name in ['small_axial','axial_2pct']:
 a=np.genfromtxt(ROOT/f'reference/materials/{name}.csv',delimiter=',',names=True);state=np.zeros(98);errors=[];plastic=[]
 for i in range(1,len(a)):
  e=np.array([a[f'e{j}'][i] for j in range(1,7)]);e[3:]/=np.sqrt(2);stress=np.zeros(6);jac=np.zeros(36);par=np.array([a['time_s'][i],0.,1.]);err=ct.create_string_buffer(256)
  ret=lib.eval(e.ctypes.data_as(ptr),stress.ctypes.data_as(ptr),jac.ctypes.data_as(ptr),ct.byref(npv),par.ctypes.data_as(ptr),ct.byref(ns),state.ctypes.data_as(ptr),err)
  if ret:raise RuntimeError((name,i,ret,err.value))
  expected=np.array([a[f'sigma{j}'][i] for j in range(1,7)]);expected[3:]/=np.sqrt(2);errors.append(float(max(abs(stress-expected))));plastic.append(float(abs(state[31]-a['alpha'][i])))
 metrics[name]={'increments':len(a)-1,'max_stress_difference_Pa':max(errors),'max_plastic_alpha_difference':max(plastic),'pass':max(errors)<.1 and max(plastic)<1e-9};assert metrics[name]['pass']
state=np.zeros(98);maximum=0.
for time in np.linspace(0,2,21):
 lt=1+(1.3**(1/3)-1)*min(time,1.);e=np.array([.5*(lt*lt-1)]*3+[0.]*3);stress=np.zeros(6);jac=np.zeros(36);par=np.array([time,0.,lt]);err=ct.create_string_buffer(256)
 ret=lib.eval(e.ctypes.data_as(ptr),stress.ctypes.data_as(ptr),jac.ctypes.data_as(ptr),ct.byref(npv),par.ctypes.data_as(ptr),ct.byref(ns),state.ctypes.data_as(ptr),err);assert ret==0;maximum=max(maximum,float(max(abs(stress))))
metrics['free_30vol']={'max_abs_stress_Pa':maximum,'max_abs_mechanical_strain':float(max(abs(state[:6]))),'pass':bool(maximum<1 and max(abs(state[:6]))<1e-8)};assert metrics['free_30vol']['pass']
report={'pass':True,'scope':'Recompiled C callback compared with archived COMSOL GlobalEquations references and a free thermal-decomposition unit check; NOT a new native COMSOL solve','tests':metrics};(R/'data/native_callback_verification.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report))
