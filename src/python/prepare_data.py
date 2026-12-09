from pathlib import Path
import os,csv,io,json,hashlib
import numpy as np
ROOT=Path(os.environ['REPRO_ROOT']);R=Path(os.environ['REPRO_RUN_DIR'])
def parse(path,columns):
 rows=list(csv.reader(io.StringIO(path.read_bytes().decode('gb18030'))));ix=next(i for i,x in enumerate(rows) if x[:3]==['\u65f6\u95f4','\u8f7d\u8377','\u884c\u7a0b']);values=[]
 for x in rows[ix+1:]:
  if not x or not any(x) or x[0].startswith('[') or x[0] in ['\u65f6\u95f4','\u79d2']:continue
  vals=[float(z) for z in x[:columns]]
  assert len(vals)==columns and np.all(np.isfinite(vals)),path
  values.append(vals)
 return np.array(values),rows[:ix]
audit={}
for material,thick in [('PIB',.686),('TBBA',.714)]:
 sources=sorted((ROOT/'data/raw'/material).glob('*.csv'));assert len(sources)==3;parts=[parse(p,4)[0] for p in sources];arr=np.vstack(parts)
 assert np.all(np.diff(arr[:,0])>0) and np.max(abs(np.diff(arr[:,0])-.01))<1e-8
 assert np.array_equal(np.unique(arr[:,3]),np.arange(1,101))
 np.savetxt(R/'data'/f'{material}_raw_merged.csv',arr,delimiter=',',header='time_s,force_N,travel_mm,cycle',comments='')
 if material=='TBBA':np.savetxt(R/'inputs/TBBA_raw_merged.csv',arr,delimiter=',',header='time_s,force_N,travel_mm,cycle',comments='')
 audit[material]={'rows':len(arr),'cycles':100,'width_mm':4,'thickness_mm':thick,'gauge_mm':25,'duplicate_time_stamps':0,'one_continuous_specimen':True}
mono={'A':'TBBA_monotonic_A.csv','B':'TBBA_monotonic_B.csv','C':'TBBA_monotonic_C.csv'}
for label,name in mono.items():
 src=ROOT/'data/raw/TBBA/monotonic'/name;arr,meta=parse(src,3);ix=next(i for i,x in enumerate(meta) if x[:4]==['\u540d\u79f0','\u539a\u5ea6','\u5bbd\u5ea6','\u6807\u8ddd']);thick,width,gauge=map(float,meta[ix+2][1:4]);out=np.c_[arr[:,0],arr[:,2]/gauge,arr[:,1]/(thick*width)*1e6]
 np.savetxt(R/'inputs'/f'monotonic_{label}.csv',out,delimiter=',',header='time_s,strain,nominal_stress_Pa',comments='')
 audit['monotonic_'+label]={'file':name,'thickness_mm':thick,'width_mm':width,'gauge_mm':gauge,'role':'heldout' if label=='C' else 'training_prepeak'}
(R/'data/raw_processing_audit.json').write_text(json.dumps(audit,ensure_ascii=False,indent=2)+'\n');print(json.dumps(audit,ensure_ascii=False))
