from pathlib import Path
import os,json
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import FuncNorm,LinearSegmentedColormap
from matplotlib.cm import ScalarMappable
from scipy.interpolate import RegularGridInterpolator
ROOT=Path(os.environ['REPRO_ROOT']);RUN=Path(os.environ['REPRO_RUN_DIR']);OUT=RUN/'plots';OUT.mkdir(exist_ok=True)
reference=os.environ.get('REPRO_REFERENCE_FIGURES')=='1';DATA=ROOT/'reference/cycle1' if reference else RUN/'data'
pal=json.loads((ROOT/'config/color_mapping.json').read_text());fields={};receipts={}
for n in ['TBBA','PIB']:
 fields[n]=pd.read_csv(DATA/f'{n}_peak_incremental_stress.csv');receipts[n]=json.loads((DATA/f'{n}_cycle_receipt.json').read_text())
 assert receipts[n]['background_tensor_subtracted_before_mises']
 assert receipts[n]['peak_sampled_time_s']==1800, 'Renderer is fixed to the Ver1.0 peak; revise labels explicitly for another peak time'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'pdf.fonttype':42,'savefig.facecolor':'white'})
stress_knots=np.array(pal['stress_knots_kPa'],float)
palette_knots=np.array(pal['palette_positions'],float)
def forward(x):return np.interp(x,stress_knots,palette_knots)
def inverse(y):return np.interp(y,palette_knots,stress_knots)
norm=FuncNorm((forward,inverse),vmin=0,vmax=6000,clip=False)
cmap=LinearSegmentedColormap.from_list('vivid_sharp_reference',list(zip(pal['palette_control_positions'],pal['palette_hex'])),N=4096)
assert all(f.incremental_mises_Pa.max()/1e6<6000 for f in fields.values())
test=np.linspace(0,6000,12001);assert np.all(np.diff(norm(test))>0);assert np.max(abs(norm.inverse(norm(test))-test))<1e-8
R=5.;edges=np.array([0,2,2.3,4.3,4.6,6.6]);H=edges[-1]
assert np.allclose(np.diff(edges),pal['geometry_thickness_mm'])
interp={}
for n,f in fields.items():
 for k in range(1,6):
  d=f[f.layer==k].assign(r_mm=lambda x:(x.reference_r_m*1000).round(10),z_mm=lambda x:(x.reference_z_m*1000).round(10))
  table=d.pivot(index='r_mm',columns='z_mm',values='incremental_mises_Pa').sort_index().sort_index(axis=1)
  assert not table.isna().any().any()
  rr=table.index.to_numpy();zz=table.columns.to_numpy()
  fn=RegularGridInterpolator((rr,zz),table.to_numpy()/1e6,bounds_error=True)
  def value(r,z,fn=fn,rr=rr,zz=zz):
   return fn(np.c_[np.clip(r.ravel(),rr[0],rr[-1]),np.clip(z.ravel(),zz[0],zz[-1])]).reshape(r.shape)
  interp[n,k]=value
angles=np.deg2rad(np.linspace(-10,260,81))
def surf(ax,rr,tt,zz,values):
 ax.plot_surface(rr*np.cos(tt),rr*np.sin(tt),zz,facecolors=cmap(norm(values)),shade=False,linewidth=0,antialiased=False,rstride=1,cstride=1,rasterized=True)
def draw(ax,n):
 for k in range(1,6):
  lo,hi=edges[k-1:k+1];fn=interp[n,k];zs=np.linspace(lo,hi,61 if k==3 else 25)
  if k==3:zs=np.unique(np.r_[zs,np.linspace(lo,lo+.8,25),np.linspace(hi-.8,hi,25)])
  zz,tt=np.meshgrid(zs,angles,indexing='ij');rr=np.full_like(zz,R);surf(ax,rr,tt,zz,fn(rr,zz))
  for theta in angles[[0,-1]]:
   rr,zz=np.meshgrid(np.linspace(0,R,51),zs,indexing='ij');surf(ax,rr,np.full_like(rr,theta),zz,fn(rr,zz))
 for k,z in [(1,0),(5,H)]:
  rr,tt=np.meshgrid(np.linspace(0,R,51),angles,indexing='ij');zz=np.full_like(rr,z);surf(ax,rr,tt,zz,interp[n,k](rr,zz))
 for theta in angles[[0,-1]]:
  ax.plot([R*np.cos(theta)]*2,[R*np.sin(theta)]*2,[0,H],color='#263443',lw=.65,zorder=100)
  for z in edges:ax.plot([0,R*np.cos(theta)],[0,R*np.sin(theta)],[z,z],color='#263443',lw=.65,zorder=100)
 ax.plot([0,0],[0,0],[0,H],color='#263443',lw=.65,zorder=100)
 ax.set(xlim=(-R,R),ylim=(-R,R),zlim=(0,H));ax.set_box_aspect((2*R,2*R,H))
 ax.view_init(elev=23,azim=-55);ax.set_axis_off();ax.set_proj_type('ortho')
fig=plt.figure(figsize=(13.2,7.6))
gs=fig.add_gridspec(1,2,left=.015,right=.845,bottom=.18,top=.85,wspace=.01)
for col,n in enumerate(['TBBA','PIB']):
 ax=fig.add_subplot(gs[0,col],projection='3d');draw(ax,n)
 cx=.2225 if col==0 else .6375
 fig.text(cx,.84,f"{n} | Cycle 1 peak",ha='center',fontsize=14)
 fig.text(cx,.80,f"Sampled max = {receipts[n]['peak_battery_incremental_mises_Pa']/1e6:.1f} MPa",ha='center',fontsize=11)
cb=fig.colorbar(ScalarMappable(norm=norm,cmap=cmap),cax=fig.add_axes([.88,.255,.022,.50]))
cb.set_ticks(stress_knots);cb.set_ticklabels([f'{x:g}' for x in stress_knots])
cb.set_label('Incremental von Mises stress (MPa)\nShared nonlinear color scale',fontsize=11,labelpad=10);cb.ax.tick_params(labelsize=10)
fig.suptitle('Single-cycle peak stress increments | t = 1800 s',fontsize=18,y=.97)
fig.text(.46,.91,'Local 10 MPa preload tensor subtracted before von Mises evaluation',ha='center',fontsize=11)
fig.text(.46,.145,'D = 10 mm; steel / reference electrode / SSE / composite electrode / steel = 2 / 0.3 / 2 / 0.3 / 2 mm',ha='center',fontsize=10)
fig.text(.46,.105,'Reference geometry; true layer proportions; 90-degree cutaway; no deformation magnification',ha='center',fontsize=10)
fig.text(.46,.065,'Historic vivid_sharp palette and mapping nodes retained; current shared range: 0-6000 MPa',ha='center',fontsize=10)
fig.text(.46,.03,'DIAGNOSTIC RESULT | Material qualification range exceeded; interface opening requires further validation',ha='center',fontsize=9,color='#9c3d30')
stem='TBBA_PIB_cycle1_peak_cutaway_reference_palette'
fig.savefig(OUT/f'{stem}.pdf',dpi=600)
fig.savefig(OUT/f'{stem}.png',dpi=240)
plt.close(fig)

fig,ax=plt.subplots(figsize=(7.2,4.2),layout='constrained')
for name,color in [('TBBA','#9d4265'),('PIB','#28689a')]:
 tab=pd.read_csv(DATA/f'{name}_reviewed_electrode_thickness.csv');ax.plot(tab.time_s,tab.material_projected_area_delta_h_m*1e6,label=name,color=color)
ax.set(xlabel='Time (s)',ylabel='Electrode thickness increment from preload (um)',title='One heat cycle | reference projected-area average');ax.grid(alpha=.2);ax.legend();fig.savefig(OUT/'electrode_thickness.png',dpi=180);fig.savefig(OUT/'electrode_thickness.pdf');plt.close(fig)
(OUT/'figure_provenance.json').write_text(json.dumps({'input_kind':'frozen_reference' if reference else 'new_run','new_solver_run':False,'stress_definition':'VM(total Cauchy tensor - own local preload tensor)','reference_geometry':True,'material_envelope_pass':all(x.get('material_envelope_screen_pass',False) for x in receipts.values())},indent=2)+'\n')
print(json.dumps({'figure_source':'frozen_reference' if reference else 'new_run','output':str(OUT),'solver_started':False}))
