#!/usr/bin/env python3
"""Read existing COMSOL M0 fields; export reference-style vector cutaways."""
from pathlib import Path
import gc
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.cm import ScalarMappable
from matplotlib.colors import FuncNorm, LinearSegmentedColormap
import numpy as np
import pandas as pd
from pypdf import PdfReader
import argparse
HERE=Path(__file__).resolve().parent
CYCLES=[1,2,5,100]
MATERIALS=['TBBA','PIB']


def dump(path,value):
    path.write_text(json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False)+'\n')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def image_count(resources):
    if resources is None:return 0
    resources=resources.get_object();x=resources.get('/XObject')
    if x is None:return 0
    count=0
    for ref in x.get_object().values():
        obj=ref.get_object()
        if obj.get('/Subtype')=='/Image':count+=1
        elif obj.get('/Subtype')=='/Form':count+=image_count(obj.get('/Resources'))
    return count


def main():
    global OUT,RUN
    parser=argparse.ArgumentParser(description='Replot archived P0-B40 COMSOL simulation fields')
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--font',type=Path,required=True,help='Path to Times New Roman Bold font file')
    parser.add_argument('--reference',type=Path,default=HERE.parent/'reference')
    args=parser.parse_args()
    OUT=args.output.resolve()
    RUN=args.reference.resolve()
    for sub in ['inputs','data','figures','reports','work/pdf_previews']:(OUT/sub).mkdir(parents=True,exist_ok=True)
    cfg=json.loads((RUN/'inputs/model_config.json').read_text())
    status=json.loads((RUN/'status.json').read_text())
    assert status['status']=='COMPLETED_AVAILABLE_INDEPENDENT_CASES_REBASE'
    assert cfg['mesh_radial']==64 and cfg['mesh_layers']==[12,8,32,8,12]
    model_radius=cfg['radius_m']*1000.
    radius=4.8  # Display limit in the same reference coordinates.
    edges=np.r_[0.,np.cumsum(cfg['thickness_m'])]*1000.;height=float(edges[-1])
    case_edges={};case_heights={}
    for n in CYCLES:
        for mat in MATERIALS:
            g=json.loads((RUN/f"inputs/{mat}_C{n:03d}_geometry.json").read_text());case_edges[mat,n]=np.array(g["reference_z_interfaces_m"])*1000;case_heights[mat,n]=float(case_edges[mat,n][-1])
    common_height=max(case_heights.values())
    assert model_radius==5. and 0<radius<model_radius and np.allclose(np.diff(edges),[2.,.3,2.,.3,2.])
    palette=json.loads((HERE/'palette.json').read_text())
    sample_max=max(float(pd.read_csv(RUN/f'data/{mat}_C{n:03d}_peak_incremental_stress.csv').incremental_mises_Pa.max())/1e6 for mat in MATERIALS for n in CYCLES)
    reference_cap=float(palette['stress_knots_MPa'][-1])
    common_cap=reference_cap if sample_max<=reference_cap else float(50*np.ceil((sample_max+1e-6)/50))
    knots=np.asarray(palette['stress_knots_MPa'],dtype=float)
    positions=np.asarray(palette['palette_positions'])
    palette_positions=np.asarray(palette['palette_control_positions'],dtype=float)
    palette_colors=list(palette['palette_hex'])
    if common_cap>reference_cap:
        # Preserve each fixed stress-to-color anchor and append the higher
        # range in darkening reds. Every panel shares the same display map.
        knots=np.r_[knots,common_cap]
        positions=np.r_[.92*positions,1.]
        palette_positions=np.r_[.92*palette_positions,1.]
        palette_colors.append('#9d0019')
    norm=FuncNorm((lambda x:np.interp(x,knots,positions),lambda y:np.interp(y,positions,knots)),vmin=0,vmax=common_cap,clip=False)
    from matplotlib.colors import to_rgb
    from scipy.interpolate import PchipInterpolator
    original=LinearSegmentedColormap.from_list('reference',list(zip(palette_positions,palette_colors)),N=4096)
    anchor_stress=np.asarray([800,1000,1150,1480,1580,1620,1648,1662,1675,1700,1750,1820,1875,1900,1915,1930,1945,1955,1968,2000])
    anchor_rgb=np.asarray([original(float(np.interp(800,knots,positions)))[:3],*[to_rgb(c) for c in
        ['#d9cb38','#f0d637','#f4d633','#f6d12f','#f7ca2d','#f8c329','#f9ba27',
         '#fbb023','#ff9b19','#fe9220','#fa971c','#ff9c17','#ff8911','#ff7012',
         '#ff4c11','#ff2910','#ff1c0a','#ff1508','#ff0902']]])
    # Expand the warm end of the shared scale. Sample reference colors above
    # using their original positions before assigning the new display positions.
    keep=knots<=1810
    knots=np.r_[knots[keep],1865,1900,1920,1940,1960,1968,1980,2000]
    positions=np.r_[positions[keep],.665,.70,.755,.81,.875,.905,.95,1.]
    norm=FuncNorm((lambda x:np.interp(x,knots,positions),lambda y:np.interp(y,positions,knots)),
                  vmin=0,vmax=common_cap,clip=False)
    low_knots=knots<=1500
    high_knots=knots>=1810
    knots=np.r_[knots[low_knots],1600,1640,1660,1672,1700,1750,knots[high_knots]]
    positions=np.r_[positions[low_knots],.443,.476,.506,.548,.582,.598,positions[high_knots]]
    norm=FuncNorm((lambda x:np.interp(x,knots,positions),lambda y:np.interp(y,positions,knots)),
                  vmin=0,vmax=common_cap,clip=False)
    anchor_pos=np.interp(anchor_stress,knots,positions)
    smooth=PchipInterpolator(anchor_stress,anchor_rgb,axis=0)
    low=np.linspace(0,anchor_pos[0],513)[:-1]
    high=np.unique(np.r_[np.linspace(anchor_pos[0],1,2049),anchor_pos])
    draw_positions=np.r_[low,high]
    draw_colors=np.vstack([original(low)[:,:3],np.clip(smooth(np.clip(norm.inverse(high),anchor_stress[0],anchor_stress[-1])),0.,1.)])
    cmap=LinearSegmentedColormap.from_list('continuous_yellow_orange_red',list(zip(draw_positions,draw_colors)),N=16384)
    after=np.asarray(cmap(float(norm(1900.1))))
    before=np.asarray(cmap(float(norm(1899.9))))
    assert np.max(np.abs(after-before)) < .01
    test=np.linspace(0.,common_cap,12001)
    assert np.all(np.diff(norm(test))>0) and np.max(abs(norm.inverse(norm(test))-test))<1e-8
    fontfile=args.font.resolve()
    assert fontfile.is_file();font_manager.fontManager.addfont(str(fontfile))
    chinese=font_manager.FontProperties(fname=str(fontfile))
    plt.rcParams.update({'font.family':'Times New Roman','font.weight':'bold','axes.titleweight':'bold','font.size':11,'pdf.fonttype':42,'ps.fonttype':42,'savefig.facecolor':'white','axes.unicode_minus':False})
    sources=[];fields={};receipts={};interpolators={};tensor_errors={};visible_peaks={}
    from scipy.interpolate import RegularGridInterpolator
    for n in CYCLES:
        for mat in MATERIALS:
            ident=f'{mat}_C{n:03d}'
            src=RUN/f'data/{ident}_peak_incremental_stress.csv'
            recsrc=RUN/f'data/cycle/{ident}_cycle_receipt.json'
            for path in [src,recsrc]:
                dst=OUT/'inputs'/path.name;shutil.copy2(path,dst)
                assert sha(dst)==sha(path)
                sources.append(dict(source=str(path),copy=str(dst),sha256=sha(path),bytes=path.stat().st_size))
            f=pd.read_csv(src);rec=json.loads(recsrc.read_text())
            assert rec['experimental_cycle']==n and rec['material']==mat
            assert rec['field_export_time_s']==1800 and rec['background_tensor_subtracted_before_mises']
            assert rec['saved_readback_pass'] and rec['numerical_screen_pass']
            assert len(f)==4608 and set(f.layer)=={1,2,3,4,5}
            assert np.isfinite(f.select_dtypes(include=np.number)).all().all()
            rr,pp,zz,rz=[f[x].to_numpy() for x in ['delta_rr_Pa','delta_phi_Pa','delta_zz_Pa','delta_rz_Pa']]
            vm=np.sqrt(.5*((rr-pp)**2+(pp-zz)**2+(zz-rr)**2)+3*rz**2)
            err=float(np.max(abs(vm-f.incremental_mises_Pa)))
            assert err<1e-3
            peak=float(f.loc[f.layer.isin([2,3,4]),'incremental_mises_Pa'].max())
            assert abs(peak-rec['sampled_battery_mises_at_1800s_Pa'])<1e-3
            visible = (f.reference_r_m*1000 <= radius) & f.layer.isin([2,3,4])
            visible_peaks[ident]=float(f.loc[visible,'incremental_mises_Pa'].max())
            assert abs(visible_peaks[ident]-peak)<1e-3
            assert f.incremental_mises_Pa.min()>=0 and f.incremental_mises_Pa.max()/1e6<=common_cap
            fields[mat,n]=f;receipts[mat,n]=rec;tensor_errors[ident]=err
            for k in range(1,6):
                d=f[f.layer==k].assign(r_mm=lambda x:(x.reference_r_m*1000).round(10),z_mm=lambda x:(x.reference_z_m*1000).round(10))
                table=d.pivot(index='r_mm',columns='z_mm',values='incremental_mises_Pa').sort_index().sort_index(axis=1)
                assert not table.isna().any().any() and table.shape==(64,cfg['mesh_layers'][k-1])
                rs=table.index.to_numpy();zs=table.columns.to_numpy();values=table.to_numpy()/1e6
                fn=RegularGridInterpolator((rs,zs),values,bounds_error=True)
                def evaluate(r,z,fn=fn,rs=rs,zs=zs,values=values):
                    points=np.c_[np.clip(r.ravel(),rs[0],rs[-1]),np.clip(z.ravel(),zs[0],zs[-1])]
                    answer=fn(points).reshape(r.shape)
                    assert answer.min()>=values.min()-1e-8 and answer.max()<=values.max()+1e-8
                    return answer
                interpolators[mat,n,k]=evaluate
    angles=np.deg2rad(np.linspace(-10.,260.,81))
    def surface(ax,r,t,z,values):
        # Keep all cloud bodies as vector paths in PDF. No rasterization.
        ax.plot_surface(r*np.cos(t),r*np.sin(t),z,facecolors=cmap(norm(values)),shade=False,linewidth=.08,antialiased=False,rstride=1,cstride=1,rasterized=False)
    def draw(ax,mat,n):
        edges=case_edges[mat,n];height=case_heights[mat,n]
        for k in range(1,6):
            lo,hi=edges[k-1:k+1];fn=interpolators[mat,n,k]
            zs=np.linspace(lo,hi,61 if k==3 else 25)
            if k==3:zs=np.unique(np.r_[zs,np.linspace(lo,lo+.8,25),np.linspace(hi-.8,hi,25)])
            z,t=np.meshgrid(zs,angles,indexing='ij');r=np.full_like(z,radius);surface(ax,r,t,z,fn(r,z))
            for theta in angles[[0,-1]]:
                r,z=np.meshgrid(np.linspace(0,radius,51),zs,indexing='ij')
                surface(ax,r,np.full_like(r,theta),z,fn(r,z))
        for k,zv in [(1,0.),(5,height)]:
            r,t=np.meshgrid(np.linspace(0,radius,51),angles,indexing='ij');z=np.full_like(r,zv);surface(ax,r,t,z,interpolators[mat,n,k](r,z))
        for theta in angles[[0,-1]]:
            ax.plot([radius*np.cos(theta)]*2,[radius*np.sin(theta)]*2,[0,height],color='#263443',lw=.65,zorder=100)
            for zv in edges:ax.plot([0,radius*np.cos(theta)],[0,radius*np.sin(theta)],[zv,zv],color='#263443',lw=.65,zorder=100)
        ax.plot([0,0],[0,0],[0,height],color='#263443',lw=.65,zorder=100)
        ax.set(xlim=(-radius,radius),ylim=(-radius,radius),zlim=(0,common_height))
        ax.set_box_aspect((2*radius,2*radius,common_height));ax.view_init(elev=23,azim=-55);ax.set_axis_off();ax.set_proj_type('ortho')
    def colorbar(fig,rect):
        # Preserve the original stress-to-color mapping on the data. Sample
        # that same mapping at equally spaced physical stresses for the bar.
        from matplotlib.colors import Normalize
        fractions=np.linspace(0.,1.,16385)
        uniform_bar=LinearSegmentedColormap.from_list(
            'same_colors_linear_stress',cmap(norm(fractions*common_cap)),N=16385)
        check_points=np.linspace(0.,1.,1001)
        assert np.max(np.abs(uniform_bar(check_points)-cmap(norm(check_points*common_cap))))<.015
        cb=fig.colorbar(ScalarMappable(norm=Normalize(0.,1.),cmap=uniform_bar),
                        cax=fig.add_axes(rect))
        ticks=np.linspace(0.,1.,6)
        cb.set_ticks(ticks)
        cb.set_ticklabels([f'{x:g}' for x in ticks])
        cb.ax.tick_params(labelsize=11)
        for label in cb.ax.get_yticklabels(): label.set_fontproperties(font_manager.FontProperties(fname=str(fontfile),size=11,weight="bold"))
        if cb.solids is not None:cb.solids.set_rasterized(False)
    outputs=[]
    def save(fig,stem,kind,n=None):
        pdf=OUT/f'figures/{stem}.pdf';png=OUT/f'figures/{stem}.png';preview=OUT/f'work/{stem}_preview.png'
        existing=[pdf.exists(),png.exists(),preview.exists()]
        assert all(existing) or not any(existing),'Partial figure export needs explicit repair before replacement.'
        if not any(existing):
            fig.savefig(pdf,dpi=600);fig.savefig(png,dpi=600);fig.savefig(preview,dpi=160)
        plt.close(fig);gc.collect()
        doc=PdfReader(str(pdf));assert len(doc.pages)==1
        images=sum(image_count(page.get('/Resources')) for page in doc.pages)
        assert images==0,('Expected vector-only cloud PDF',pdf,images)
        # Check text on paired pages; the denser overview is verified visually
        # from its Poppler rendering rather than exhausting a PDF token parser.
        if kind!='overview':
            text=''.join(page.extract_text() or '' for page in doc.pages)
            assert 'M0' in text and 'TBBA' in text and 'PIB' in text
        # Use Poppler for a PDF preview when it is installed.
        poppler=shutil.which('pdftoppm')
        rendered=OUT/f'work/pdf_previews/{stem}'
        if poppler and not Path(str(rendered)+'.png').exists():
            subprocess.run([poppler,'-r','90','-f','1','-singlefile','-png',str(pdf),str(rendered)],check=True)
        item=dict(kind=kind,experimental_cycle=n,mesh='M0',elements_per_case=4608,time_s=1800,png=str(png),pdf=str(pdf),preview_png=str(preview),rendered_pdf_png=str(rendered)+'.png' if poppler else None,pdf_pages=1,embedded_image_xobjects=images,vector_clouds=True,png_dpi=600,pdf_bytes=pdf.stat().st_size,png_bytes=png.stat().st_size,visual_review_pending=True)
        outputs.append(item);dump(OUT/'data/export_checkpoint.json',outputs)
        print(json.dumps(item,ensure_ascii=False),flush=True)
    fig=plt.figure(figsize=(18.,10.4))
    gs=fig.add_gridspec(2,4,left=.025,right=.90,bottom=.04,top=.96,wspace=.01,hspace=.04)
    for row,mat in enumerate(MATERIALS):
        for col,n in enumerate(CYCLES):
            ax=fig.add_subplot(gs[row,col],projection='3d')
            draw(ax,mat,n)
            ax.set_title(f'{mat} | Cycle {n}',fontproperties=font_manager.FontProperties(fname=str(fontfile),size=14,weight='bold'),pad=5)
    colorbar(fig,[.9263,.206,.0154,.588])
    save(fig,'Stress_overview_R4p8mm_compact_smooth','overview')
    assert all(sha(Path(s['source']))==s['sha256']==sha(Path(s['copy'])) for s in sources)
    receipt=dict(status='EXPORTED_VECTOR_PDF_AND_600DPI_PNG_VISUAL_REVIEW_PENDING',operation='Existing COMSOL result visualization only',solver_started=False,new_solves=0,
                 mesh='M0',elements_per_case=4608,experimental_cycles=CYCLES,time_s=1800,source_run=str(RUN),
                 stress_definition='VM of componentwise Cauchy tensor increments relative to the same material first-cycle 500 kPa preload, matched by normalized layer coordinates in the same cylindrical basis',
                 maximum_tensor_formula_recheck_error_Pa=tensor_errors,geometry_radius_mm=model_radius,display_radius_mm=radius,outer_annulus_omitted_mm=model_radius-radius,visible_peak_MPa={k:v/1e6 for k,v in visible_peaks.items()},layer_thicknesses_mm_by_case={f"{mat}_C{n:03d}":np.diff(case_edges[mat,n]).tolist() for n in CYCLES for mat in MATERIALS},removed_sector_degrees=90,
                 view_elevation=23,view_azimuth=-55,orthographic_projection=True,lighting_enabled=False,reference_geometry=True,deformation_magnification=0,vector_face_seam_overlap_pt=.08,
                 yellow_orange_transition_MPa=[1580,1700],bright_orange_band_MPa=[1875,1900],bright_red_band_MPa=[1945,2000],palette_continuous=True,transition_anchor_stress_MPa=anchor_stress.tolist(),transition_anchor_rgb=anchor_rgb.tolist(),
                 shared_stress_knots_MPa=knots.tolist(),palette_positions=positions.tolist(),palette_rgb=draw_colors.tolist(),display_palette_control_positions=draw_positions.tolist(),reference_color_limit_MPa=reference_cap,actual_color_limit_MPa=common_cap,all_layer_maximum_MPa=sample_max,all_cases_share_one_scale=True,stress_values_clipped=False,colorbar_normalization="stress_MPa / 2000",colorbar_ticks=np.linspace(0.,1.,6).tolist(),colorbar_uniform_in_stress=True,colorbar_single=True,colorbar_axes_height_fraction=0.588,colorbar_scale_from_tall=0.70,scene_colors_match_colorbar=True,yellow_orange_smooth_MPa=[1580,1700],orange_red_smooth_MPa=[1875,1955],font_family="Times New Roman",font_weight="Bold",visible_text="English material/cycle labels and normalized numeric ticks only",
                 surface_reconstruction='Separate linear interpolation within each layer of existing M0 cell-center samples; nearest interior boundary extension; never cross material layers',
                 physical_validation=False,pdf_vector_check='All exported PDFs contain zero embedded image XObjects',sources=sources,outputs=outputs)
    dump(OUT/'data/export_receipt.json',receipt)
    (OUT/'reports/export_notes.txt').write_text(
        'Normalized bar: x = stress in MPa / 2000. Ticks are equally spaced. '
        'The plot and bar share the refined continuous stress-to-color mapping. '
        'Only the English cycle labels and numeric colorbar ticks are shown.\n')
    print(json.dumps(dict(status=receipt['status'],pdfs=len(outputs),pngs=len(outputs),solver_started=False),ensure_ascii=False),flush=True)


if __name__=='__main__':main()
