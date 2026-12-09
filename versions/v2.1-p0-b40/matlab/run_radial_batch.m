function run_radial_batch(mode)
r=getenv('MZH_RELEASE_RUN');assert(isfolder(r));cfg=jsondecode(fileread(fullfile(r,'inputs','batch.json')));
if nargin>0&&strcmp(mode,'starts_only'),startsOnly=true;else,startsOnly=false;end
if nargin>0&&any(strcmp(mode,{'preflight','calibration'})),cfg.cycles=1;cfg.materials={'TBBA'};end
if nargin>0&&strcmp(mode,'preflight'),startsOnly=true;end
if nargin>0&&~isempty(regexp(mode,'^(TBBA|PIB)_C[0-9]{3}$','once'))
 a=regexp(mode,'^(TBBA|PIB)_C([0-9]{3})$','tokens','once');cfg.materials={a{1}};cfg.cycles=str2double(a{2});
end
stage='independent_cycles';statusfile=fullfile(r,'status.json');
caseid=getenv('MZH_P0_MACRO_CASE');
if ~isempty(caseid)
 stage=['independent_cycles_' caseid];statusfile=fullfile(r,'data','cycle',[caseid '_status.json']);
end
cleanup=snapshot_server(r,stage); %#ok<NASGU>
import com.comsol.model.util.*
status=struct('status','RUNNING_EIGHT_INDEPENDENT_CYCLES','experimental_cycles',cfg.cycles,'macro_cycles_per_case',1,'completed_cases',{{}},'physical_validation',false);if isequal(cfg.cycles,0),status.status='RUNNING_ORIGINAL_PIB_REPRODUCTION';end;write_snapshot_json(statusfile,status);
try
 for n=cfg.cycles(:)'
  for mat=reshape(cfg.materials,1,[])
   name=mat{1};id=sprintf('%s_C%03d',name,n);status.current_case=id;status.current_label=sprintf('Cycle %d',n);write_snapshot_json(statusfile,status);
   card=jsondecode(fileread(fullfile(r,'inputs',[id '_electrode_card.json'])));assert(card.macro_replacement_ready&&card.COMSOL_native_verified&&card.COMSOL_GE_path_verified);
   receipt=fullfile(r,'data','cycle',[id '_cycle_receipt.json']);
   if isfile(receipt),rr=jsondecode(fileread(receipt));assert(rr.actual_COMSOL_cycle_complete&&rr.saved_readback_pass);status.completed_cases{end+1}=id;continue;end
   prepare_snapshot(r,cfg,id,name,n,card);
   status.current_stage='solve_independent_3600s_cycle';write_snapshot_json(statusfile,status);
   if ~startsOnly,solve_snapshot(r,id,name,n,card);end
   status.completed_cases{end+1}=id;write_snapshot_json(statusfile,status);
  end
 end
 if nargin>0&&strcmp(mode,'preflight'),verify_v2_pilot(r);verify_monitor_preflight(r);end
 status.status='EIGHT_RADIAL_BINDER_PHASE_CYCLES_COMPLETE';if startsOnly,status.status='EIGHT_RADIAL_BINDER_PHASE_STARTS_COMPLETE';end;if isequal(cfg.cycles,0),status.status='ORIGINAL_PIB_CONTROL_SOLVED_REPRODUCTION_CHECK_PENDING';end;status.current_stage='complete';write_snapshot_json(statusfile,status);
catch ME
 try,tags=cell(ModelUtil.tags);for jj=1:numel(tags),mm=ModelUtil.model(tags{jj});mphsave(mm,fullfile(r,'models','cycle',[tags{jj} '_FAILURE_CHECKPOINT.mph']));end;catch,end
 status.status='FAILED_INDEPENDENT_CYCLE_BATCH';status.error=ME.message;write_snapshot_json(statusfile,status);write_snapshot_json(fullfile(r,'logs',[stage '_failure.json']),struct('message',ME.message,'report',getReport(ME,'extended')));rethrow(ME)
end
end

function prepare_snapshot(r,cfg,id,name,n,card)
import com.comsol.model.util.*
pre=fullfile(r,'models','preload',[id '_500kPa_STATE0.mph']);ready=fullfile(r,'models','cycle',[id '_ONE_CYCLE_READY.mph']);holdreceipt=fullfile(r,'data','preload',[id '_zero_heat_hold_receipt.json']);
bg=fullfile(r,'data',[id '_preload_background.mat']);
if ~isfile(pre)
 source='Geometry rebuilt from published configuration';
 config=jsondecode(fileread(fullfile(r,'inputs','model_config.json')));
 [m,G]=create_p0_geometry(config,card,['Pre' id]);m.modelPath(fullfile(r,'models','preload'));
 card.library=fullfile(r,card.library);
 assert(double(m.component('c').mesh('mesh1').getNumElem)==4608);assert(isequal(double(m.component('c').physics('ht').selection.entities),G.domains(4)));
 for q=reshape(cell(m.result.tags),1,[]),try,m.result.remove(q{1});catch,end,end
 for q=reshape(cell(m.result.dataset.tags),1,[]),try,m.result.dataset.remove(q{1});catch,end,end
 for q=reshape(cell(m.sol.tags),1,[]),m.sol.remove(q{1});end
 for q=reshape(cell(m.study.tags),1,[]),m.study.remove(q{1});end
 geo=jsondecode(fileread(fullfile(r,'inputs',[id '_geometry.json'])));
 if abs(geo.lambda_res-1)>1e-12
  gg=m.component('c').geom('geom1');gg.feature('r4').set('size',[G.R,geo.electrode_reference_thickness_m]);gg.feature('r5').set('pos',[0,.0043+geo.electrode_reference_thickness_m]);gg.run;m.component('c').mesh('mesh1').run;
 end
 G.h(4)=geo.electrode_reference_thickness_m;G.zedge=[0,cumsum(G.h(:)')];G.H=G.zedge(end);G.electrode_feature_type='ExternalStressStrainRelation';
 assert(double(m.component('c').mesh('mesh1').getNumElem)==4608);
 measured=zeros(5,2);for j=1:5,for f=1:2,bd=G.low(j);if f==2,bd=G.high(j);end;pts=double(mphgetcoords(m,'geom1','boundary',bd));target=G.zedge(j+f-1);assert(max(abs(pts(2,:)-target))<1e-12,'Reference boundary mismatch after residual geometry mapping');measured(j,f)=mean(pts(2,:));end,end
 assert(max(abs((measured(:,2)-measured(:,1))-G.h(:)))<1e-12);
 write_snapshot_json(fullfile(r,'data','preload',[id '_geometry_receipt.json']),struct('actual_COMSOL_geometry_readback',true,'reference_layer_heights_m',measured(:,2)-measured(:,1),'lambda_res',geo.lambda_res,'radius_m',G.R,'mesh_elements',4608,'residual_applied_in_binder_material_only',true,'whole_electrode_geometry_growth',false));
 install_material(m,card,G.domains(4));apply_reference_contacts(m);audit_model_inputs(m,r);m.param.set('p0',sprintf('%.17g[Pa]',cfg.preload_Pa));
 apply_v2_thermal_inputs(m,r);m.param.set('q0',sprintf('%.17g[W/m^2]',cfg.common_q0_W_m2));
 m.param.set('z_top_ref',sprintf('%.17g[m]',G.H));m.param.set('z_lock_first',sprintf('%.17g[m]',G.H));m.component('c').variable('vars').set('p_top','p0+frame_on*k_frame*(z_top_ref+aveTop(w)-z_lock_first)');m.param.set('frame_on','0');m.param.set('w_pre','0[m]');m.param.set('preload_mode','1');m.param.set('drive_on','0');m.param.set('sc_static','1');m.component('c').physics('ht').feature('flux').set('q0','0[W/m^2]');
 m.study.create('pre');st=m.study('pre').create('stat','Stationary');st.set('geometricNonlinearity',true);st.activate('ht',false);st.mesh('geom1','mesh1');m.study('pre').createAutoSequences('all');m.sol('sol1').feature('s1').set('stol','1e-9');try,m.sol('sol1').feature('s1').feature('fc1').set('maxiter',70);catch,end
 ModelUtil.showProgress(fullfile(r,'logs',[id '_preload_progress.log']));ramps=cell(0,1);
 for p=[0.05 0.1 0.25 0.5]
  m.param.set('p0',sprintf('%.17g[MPa]',p));m.study('pre').run;x=pre_metrics(m,G);ramps{end+1}=x;write_snapshot_json(fullfile(r,'data','preload',[id '_ramp.json']),ramps);
  assert(abs(x.pressure_Pa-p*1e6)<5&&x.reaction_balance_relative_error<1e-5&&x.contact_pressure_integral_relative_error<1e-3&&min(x.layer_min_J)>0);
 end
 wp=x.mean_top_w_m;
 if n==1
  anchor=G.H+wp;write_snapshot_json(fullfile(r,'data','preload',[name '_FIRST_FIXTURE_ANCHOR.json']),struct('absolute_z_m',anchor,'first_w_m',wp,'first_reference_z_m',G.H));
 else
  aa=jsondecode(fileread(fullfile(r,'data','preload',[name '_FIRST_FIXTURE_ANCHOR.json'])));anchor=aa.absolute_z_m;
 end
 m.param.set('z_lock_first',sprintf('%.17g[m]',anchor));m.param.set('w_pre',sprintf('%.17g[m]',anchor-G.H));m.param.set('frame_on','1');m.study('pre').run;x=pre_metrics(m,G);wp=x.mean_top_w_m;
 x.fixed_first_fixture_anchor_m=anchor;x.fixed_fixture_pressure_error_Pa=abs(x.pressure_Pa-cfg.preload_Pa-1e12*(G.H+wp-anchor));
 assert(x.pressure_Pa>0&&x.fixed_fixture_pressure_error_Pa<1&&x.reaction_balance_relative_error<1e-5&&x.contact_pressure_integral_relative_error<1e-3&&min(x.layer_min_J)>0&&abs(x.state_time_s)<1e-12);
 if n==1,assert(abs(x.pressure_Pa-cfg.preload_Pa)<5);end
 B=make_background(m,G,id,name,n,x);save(bg,'B','-v7.3');
 m.label(sprintf('%s | Cycle %d | fixed first fixture binder-phase residual equilibrium t=0',name,n));mphsave(m,pre);ModelUtil.remove(['Pre' id]);
 write_snapshot_json(fullfile(r,'data','preload',[id '_preload_receipt.json']),struct('actual_COMSOL_solve',true,'id',id,'material',name,'experimental_cycle',n,'display_label',sprintf('Cycle %d',n),'source_geometry_model',source,'new_preload_background',true,'metrics',x,'model',pre,'w_pre_m',wp,'physical_validation',false));
 fprintf('SNAPSHOT_PRELOAD_COMPLETE %s\n',id);
else
 assert(isfile(bg));load(bg,'B');G=B.geometry;
end
if ~isfile(holdreceipt)
 m=mphload(pre,['Hold' id]);m.hist.disable;m.param.set('preload_mode','0');m.param.set('sc_static','0');m.param.set('drive_on','0');
 sol=create_time(m,'hold','0 .001 .01 .1 .5 1 2','dsHold',2);m.study('hold').run;
 t=gv(m,'t','dsHold');p=gv(m,'c.p_top','dsHold');w=gv(m,'c.aveTop(w)','dsHold');tm=gv(m,'c.maxEl(scmat.state.hist97)','dsHold');energy=gv(m,'c.maxEl(scmat.state.hist99)','dsHold');
 rec=struct('actual_COMSOL_solve',true,'state_time_error_s',max(abs(tm(:)-t(:))),'relative_pressure_drift',(max(p)-min(p))/max(abs(p(1)),1),'top_displacement_drift_m',max(w)-min(w),'residual_energy_drift_J_m3',max(energy)-min(energy),'initial_residual_energy_J_m3',energy(1),'solver',sol);
 assert(rec.state_time_error_s<1e-7&&rec.relative_pressure_drift<1e-6&&rec.top_displacement_drift_m<1e-10&&rec.residual_energy_drift_J_m3<1e-7);
 rec.numerical_pass=true;write_snapshot_json(holdreceipt,rec);mphsave(m,fullfile(r,'models','preload',[id '_ZERO_HEAT_2S_DIAGNOSTIC.mph']));ModelUtil.remove(['Hold' id]);
end
if ~isfile(ready)
 m=mphload(pre,['Ready' id]);m.hist.disable;apply_v2_thermal_inputs(m,r);m.param.set('q0',sprintf('%.17g[W/m^2]',cfg.common_q0_W_m2));m.param.set('preload_mode','0');m.param.set('sc_static','0');m.param.set('drive_on','1');m.param.set('qscale','1');m.param.set('Pcycle','3600[s]');m.component('c').physics('ht').feature('flux').set('q0','if(isdefined(t),drive_on*qscale*q0*sin(2*pi*t/Pcycle),0[W/m^2])');
 sol=create_time(m,'oneCycle','0 .01 .05 .1 .5 1 2 5 10 20 range(30,30,3600)','dsCycle',10);
 m.label(sprintf('%s | Cycle %d | independent 3600 s cycle READY',name,n));m.modelPath(fullfile(r,'models','cycle'));mphsave(m,ready);ModelUtil.remove(['Ready' id]);
 write_snapshot_json(fullfile(r,'data','cycle',[id '_ready_receipt.json']),struct('model',ready,'solver',sol,'id',id,'experimental_cycle',n,'display_label',sprintf('Cycle %d',n),'macro_cycles',1,'preload_recomputed',true,'hold_pass',true,'physical_validation',false));
end
end

function solve_snapshot(r,id,name,n,card)
import com.comsol.model.util.*
ready=fullfile(r,'models','cycle',[id '_ONE_CYCLE_READY.mph']);solved=fullfile(r,'models','cycle',[id '_ONE_CYCLE_SOLVED.mph']);tag=['Cycle' id];
if isfile(solved),m=mphload(solved,tag);else,m=mphload(ready,tag);end
m.hist.disable;ModelUtil.showProgress(fullfile(r,'logs',[id '_cycle_progress.log']));tick=tic;
try
 if ~isfile(solved)
  sol=char(m.result.dataset('dsCycle').getString('solution'));run_cycle_with_reports(m,sol,r,id,name);m.label(sprintf('%s | Cycle %d | independent 3600 s cycle SOLVED',name,n));m.modelPath(fullfile(r,'models','cycle'));mphsave(m,solved);
 end
 rec=extract_five_cycle(m,id,r);curves=readtable(fullfile(r,'data',[id '_cycle_curves.csv']));load(fullfile(r,'data',[id '_preload_background.mat']),'B');G=B.geometry;
 dh=projected_thickness(m,G,'dsCycle')-projected_thickness(m,G,'dset1');dh=dh(:);assert(numel(dh)==height(curves)&&abs(dh(1))<1e-10);
 dhcheck=simpson_thickness(m,G,'dsCycle')-simpson_thickness(m,G,'dset1');thickerr=max(abs(dh-dhcheck(:)));assert(thickerr<1e-10);
 curves.experimental_cycle=repmat(n,height(curves),1);curves.cycle_label=repmat({sprintf('Cycle %d',n)},height(curves),1);curves.material_projected_area_delta_h_m=dh;
 curves.state_time_s=gv(m,'c.maxEl(scmat.state.hist97)','dsCycle');curves.visc_or_binder_seq_Pa=gv(m,'c.maxEl(scmat.state.hist100)','dsCycle');curves.PIB_branch_dissipation_J_m3=gv(m,'c.maxEl(scmat.state.hist99)','dsCycle');
 writetable(curves,fullfile(r,'data','cycle',[id '_cycle_curves.csv']));
 rec.id=id;rec.material=name;rec.experimental_cycle=n;rec.display_label=sprintf('Cycle %d',n);rec.macro_cycles=1;rec.independent_case=true;rec.model=solved;rec.electrode_card=fullfile(r,'inputs',[id '_electrode_card.json']);rec.max_projected_electrode_increment_m=max(dh);rec.end_projected_electrode_increment_m=dh(end);rec.state_time_error_s=max(abs(curves.state_time_s-curves.time_s));rec.maximum_visc_or_binder_seq_Pa=max(curves.visc_or_binder_seq_Pa);rec.initial_residual_energy_J_m3=0;rec.PIB_max_branch_dissipation_J_m3=max(curves.PIB_branch_dissipation_J_m3);
 geo=jsondecode(fileread(fullfile(r,'inputs',[id '_geometry.json'])));rec.reference_electrode_thickness_m=geo.electrode_reference_thickness_m;rec.cumulative_reference_thickness_increment_m=geo.electrode_reference_thickness_m-.0003;rec.residual_proxy_stretch=geo.lambda_res;rec.preloaded_projected_electrode_thickness_m=geo.electrode_reference_thickness_m+projected_thickness(m,G,'dset1');rec.peak_actual_electrode_thickness_m=rec.preloaded_projected_electrode_thickness_m+max(dh);rec.total_peak_thickness_relative_original_reference_m=rec.peak_actual_electrode_thickness_m-.0003;
 rec.common_q0_W_m2=double(m.param.evaluate('q0'));rec.rho_e_kg_m3=double(m.param.evaluate('rho_e'));rec.branch_tag=cfg_tag(r);rec.actual_start_pressure_Pa=B.metrics.pressure_Pa;rec.fixed_first_fixture_anchor_m=B.metrics.fixed_first_fixture_anchor_m;
 rec.fixture_pressure_rule_error_Pa=max(abs(curves.pressure_increment_Pa-1e12*curves.full_delta_thickness_m));rec.projected_thickness_integration_error_m=thickerr;rec.internal_stress_metric='PIB viscoelastic branch equivalent stress, TBBA binder equivalent stress';rec.elapsed_s=toc(tick);
 tp=rec.peak_sampled_time_s;pair=m.component('c').pair('p2');op=char(pair.opName(false));d=mpheval(m,{sprintf('w-%s(w)',op),'pc2'},'dataset','dsCycle','t',tp,'selection',G.high(4),'edim',1,'pattern','gauss','smooth','none');rec.max_upper_paired_opening_m=max(max(-d.d1,0),[],'all');
 q=mphload(solved,['Read' id]);tr=gv(q,'t','dsCycle');pr=gv(q,'c.p_top','dsCycle');ModelUtil.remove(['Read' id]);rec.saved_readback_time_error_s=max(abs(tr-curves.time_s));rec.saved_readback_pressure_error_Pa=max(abs(pr-curves.pressure_Pa));rec.saved_readback_pass=rec.saved_readback_time_error_s<1e-12&&rec.saved_readback_pressure_error_Pa<1e-3;
 rec.numerical_screen_pass=rec.numerical_screen_pass&&rec.saved_readback_pass&&rec.state_time_error_s<1e-7&&rec.fixture_pressure_rule_error_Pa<1&&min(curves.PIB_branch_dissipation_J_m3)>-1e-6;
 write_snapshot_json(fullfile(r,'data','cycle',[id '_cycle_receipt.json']),rec);assert(rec.numerical_screen_pass,'Snapshot numerical consistency check failed; inspect receipt.');
 if n==1,assert(abs(rec.actual_start_pressure_Pa-500000)<5);write_snapshot_json(fullfile(r,'data',[id '_first_cycle_500kPa_baseline.json']),struct('target_preload_Pa',500000,'actual_start_pressure_Pa',rec.actual_start_pressure_Pa,'independent_new_preload',true,'old_10MPa_solution_reused',false,'pass',true));end
 fprintf('SNAPSHOT_CYCLE_COMPLETE %s Cycle %d dh=%.8gum pressure=%.8gMPa stress=%.8gMPa minJ=%.8g elapsed=%.1fs\n',id,n,max(dh)*1e6,rec.max_pressure_Pa/1e6,rec.peak_battery_incremental_mises_Pa/1e6,rec.min_J,toc(tick));
catch ME
 try,mphsave(m,fullfile(r,'models','cycle',[id '_FAILURE_CHECKPOINT.mph']));catch,end
 try,write_monitor_diagnostics(m,r,id,name,'solver_failure',ME.message,false);catch DE,write_snapshot_json(fullfile(r,'data','alerts',[id '_diagnostic_extraction_failure.json']),struct('solver_error',ME.message,'diagnostic_error',DE.message));end
 write_snapshot_json(fullfile(r,'data','cycle',[id '_failure.json']),struct('error',ME.message,'report',getReport(ME,'extended'),'complete_solved_file_exists',isfile(solved)));ModelUtil.remove(tag);rethrow(ME)
end
ModelUtil.remove(tag);
end

function install_material(m,card,domain)
s=m.component('c').physics('solid');if any(strcmp(cell(s.feature.tags),'electrode')),s.feature.remove('electrode');end
if any(strcmp(cell(m.material.tags),'scmat')),m.material.remove('scmat');end
if any(strcmp(cell(m.component('c').variable.tags),'pibScreen')),m.component('c').variable.remove('pibScreen');end
mat=m.material.create('scmat','External');mat.set('socket','com.comsol.generalStressStrain');mat.set('filenamemacarm64',card.library);mat.set('numberOfStates',{'101'});mat.set('stateName',{'hist'});mat.set('threadSafe','on');mat.set('callInit','on');mat.set('callCleanup','on');mat.set('errorMessage','on');mat.set('errorMessageSize','256');mat.propertyGroup.create('comcomsolgeneralStressStrain','General stress-strain relation');mat.propertyGroup('comcomsolgeneralStressStrain').set('par',{'if(isdefined(t),t/1[s],0)';'sc_static';'c.lambda_th'});
h=s.create('electrode','ExternalStressStrainRelation',2);h.selection.set(domain);h.set('material','scmat');h.set('geometricNonlinearity','totalLagranigan');h.set('equivalentElasticConstants','userDefined');h.set('Kequ',sprintf('%.17g[Pa]',card.K_equilibrium_Pa));h.set('Gequ',sprintf('%.17g[Pa]',card.G_equilibrium_Pa));h.label([card.material ' | ' card.display_label]);
v=m.component('c').variable('vars');v.set('binder_mechanical_strain_bound','scmat.state.hist101');v.set('binder_plastic_alpha','scmat.state.hist32');v.set('pib_log_mech','scmat.state.hist101');v.set('pib_outside','0');v.set('mechanical_J_diagnostic','solid.J/lambda_th^3');m.param.set('mon_warn_J','0.89');m.param.set('mon_volume_enabled',sprintf('%d',strcmp(card.material,'PIB')));m.param.set('sc_static','1');
end
function apply_reference_contacts(m)
s=m.component('c').physics('solid');assert(numel(cell(m.component('c').pair.tags))==2);
for q=1:2,pa=m.component('c').pair(sprintf('p%d',q));pa.srcFrame('material');pa.dstFrame('material');pa.elementwise('require');for side=1:2,f=s.feature(sprintf('contact%d_%d',q,side));f.set('forceType','ForceArea');sgn='-';if side==2,sgn='';end;f.set('forceReferenceArea',{'0';'0';sprintf('%spc%d',sgn,q)});end,end
end
function audit_model_inputs(m,r)
lib=char(m.material('scmat').getString('filenamemacarm64'));assert(startsWith(lib,r)&&isfile(lib));
for q=reshape(cell(m.func.tags),1,[])
 f=m.func(q{1});if strcmp(char(f.getType),'Interpolation'),try,p=char(f.getString('filename'));catch,p='';end;if ~isempty(p),assert(isfile(p));end,end
end
end
function sol=create_time(m,name,tlist,dataset,maxstep)
m.study.create(name);q=m.study(name).create('time','Transient');q.set('geometricNonlinearity',true);q.set('tlist',tlist);q.mesh('geom1','mesh1');old=cell(m.sol.tags);m.study(name).createAutoSequences('all');new=setdiff(cell(m.sol.tags),old,'stable');assert(numel(new)==1);sol=new{1};ss=m.sol(sol);ss.feature('v1').set('initmethod','sol');ss.feature('v1').set('initsol','sol1');ss.feature('v1').set('solnum','last');ts=ss.feature('t1');ts.set('rtol','1e-6');ts.set('maxstepconstraintbdf','const');ts.set('maxstepbdf',sprintf('%.17g',maxstep));ts.set('initialstepbdfactive','on');ts.set('initialstepbdf','1e-4');ts.set('tstepsbdf','strict');try,ts.feature('fc1').set('maxiter',35);catch,end;m.result.dataset.create(dataset,'Solution');m.result.dataset(dataset).set('solution',sol);configure_cycle_monitor(m,sol,name);
end
function x=pre_metrics(m,G)
x=struct('pressure_Pa',gv(m,'c.p_top','dset1'),'mean_top_w_m',gv(m,'c.aveTop(w)','dset1'));x.layer_min_J=zeros(1,5);x.layer_mean_w_m=zeros(5,2);
for j=1:5,x.layer_min_J(j)=gv(m,sprintf('c.minL%d(solid.J)',j),'dset1');for f=1:2,x.layer_mean_w_m(j,f)=gv(m,sprintf('c.aveW%d_%d(w)',j,f),'dset1');end,end
x.layer_thickness_change_m=x.layer_mean_w_m(:,2)-x.layer_mean_w_m(:,1);x.full_stack_change_m=x.layer_mean_w_m(5,2)-x.layer_mean_w_m(1,1);x.battery_span_change_m=x.layer_mean_w_m(4,2)-x.layer_mean_w_m(2,1);
force=x.pressure_Pa*pi*G.R^2;rf=double(mphint2(m,'reacf(w)','line','selection',G.low(1),'dataset','dset1','method','summation','intsurface','on'));x.reaction_balance_relative_error=abs(abs(rf)-force)/max(force,1);
bs=[G.high(1),G.low(2),G.high(4),G.low(5)];ep={'pc1','pc1','pc2','pc2'};ff=zeros(1,4);for j=1:4,ff(j)=double(mphint2(m,ep{j},'line','selection',bs(j),'dataset','dset1','intsurface','on'));end;x.contact_pressure_integral_relative_error=max(abs(ff-force))/max(force,1);x.state_time_s=gv(m,'c.maxEl(scmat.state.hist97)','dset1');x.residual_energy_J_m3=gv(m,'c.maxEl(scmat.state.hist99)','dset1');x.micro_seq_Pa=gv(m,'c.maxEl(scmat.state.hist100)','dset1');
end
function B=make_background(m,G,id,name,n,metrics)
B=struct('name',id,'material',name,'experimental_cycle',n,'display_label',sprintf('Cycle %d',n),'geometry',G,'metrics',metrics,'expressions',{{'R','Z','solid.sr','solid.sphi','solid.sz','solid.srz','u','w','solid.J'}},'reference','Actual start under fixed first-cycle fixture; binder-only in-plane residual eigenstrain; same material coordinates and cylindrical basis');B.layers=cell(1,5);
for j=1:5,B.layers{j}=mpheval(m,B.expressions,'dataset','dset1','solnum','end','selection',G.domains(j),'edim',2,'pattern','gauss','refine',1,'smooth','none');end
end
function d=projected_thickness(m,G,ds)
w=cell(1,2);for f=1:2,bd=G.low(4);if f==2,bd=G.high(4);end;[num,den]=mphint2(m,{'2*pi*R*w','2*pi*R'},'line','selection',bd,'dataset',ds,'intsurface','off');w{f}=double(num)./double(den);end;d=w{2}-w{1};
end
function d=simpson_thickness(m,G,ds)
w=cell(1,2);
for f=1:2
 bd=G.low(4);if f==2,bd=G.high(4);end
 x=mpheval(m,{'R','w'},'dataset',ds,'solnum','all','edim',1,'selection',bd,'pattern','lagrange','refine',2,'smooth','none');[rr,ix]=sort(x.d1(1,:));[rr,uq]=unique(rr);ix=ix(uq);h=mean(diff(rr));assert(mod(numel(rr)-1,2)==0&&max(abs(diff(rr)-h))<1e-12);ww=x.d2(:,ix);weights=2*ones(1,numel(rr));weights(2:2:end-1)=4;weights([1,end])=1;w{f}=sum(ww.*rr.*weights,2)*h/3*2/G.R^2;
end
d=w{2}-w{1};
end
function a=gv(m,e,ds),a=double(mphglobal(m,e,'dataset',ds));a=a(:);end

function apply_v2_thermal_inputs(m,r)
c=jsondecode(fileread(fullfile(r,'inputs','model_config.json')));
m.param.set('rho_e',sprintf('%.17g[kg/m^3]',c.rho_e_kg_m3));m.param.set('Cp_e',sprintf('%.17g[J/(kg*K)]',c.Cp_e_J_kg_K));
m.param.set('alpha_eff',sprintf('%.17g[1/K]',c.alpha_eff_per_K));m.param.set('T0',sprintf('%.17g[K]',c.T0_K));
d=m.component('c').material('mat4').propertyGroup('def');d.set('density',sprintf('%.17g[kg/m^3]',c.rho_e_kg_m3));d.set('heatcapacity',sprintf('%.17g[J/(kg*K)]',c.Cp_e_J_kg_K));d.set('thermalconductivity',sprintf('%.17g[W/(m*K)]',c.k_e_W_m_K));
assert(abs(double(m.param.evaluate('rho_e'))-c.rho_e_kg_m3)<1e-9);
end
function tag=cfg_tag(r)
c=jsondecode(fileread(fullfile(r,'inputs','batch.json')));tag=c.branch_tag;
end
function verify_v2_pilot(r)
import com.comsol.model.util.*
id='TBBA_C001';m=mphload(fullfile(r,'models','cycle',[id '_ONE_CYCLE_READY.mph']),'V2Pilot');
load(fullfile(r,'data',[id '_preload_background.mat']),'B');G=B.geometry;
sol=create_time(m,'v2pilot','0 .001 .01 .1 1 2 5 10','dsPilot',1);m.study('v2pilot').run;
tt=gv(m,'t','dsPilot');pp=gv(m,'c.p_top','dsPilot');tm=gv(m,'c.maxEl(scmat.state.hist97)','dsPilot');J=gv(m,'c.minEl(solid.J)','dsPilot');
rho=double(mphmean(m,'ht.rho','surface','selection',G.domains(4),'dataset','dsPilot'));
cp=double(mphmean(m,'ht.Cp','surface','selection',G.domains(4),'dataset','dsPilot'));
rf=double(mphint2(m,'reacf(w)','line','selection',G.low(1),'dataset','dsPilot','method','summation','intsurface','on'));
forceerr=max(abs(abs(rf(:))-pp*pi*G.R^2)./max(abs(pp*pi*G.R^2),1));
cfg=jsondecode(fileread(fullfile(r,'inputs','model_config.json')));
density_mass=double(mphmean(m,'ht.rho*solid.J','surface','selection',G.domains(4),'dataset','dsPilot'));
assert(max(abs(density_mass(:)-cfg.rho_e_kg_m3))<1e-7);
assert(tt(end)==10&&max(abs(tm-tt))<1e-7&&all(J>0)&&abs(pp(1)-500000)<5&&forceerr<1e-3&&abs(double(m.param.evaluate('rho_e'))-cfg.rho_e_kg_m3)<1e-8&&max(abs(cp(:)-1000))<1e-8);
file=fullfile(r,'models','pilot','TBBA_C001_10S_MACRO_PREFLIGHT.mph');mphsave(m,file);ModelUtil.remove('V2Pilot');q=mphload(file,'PilotRead');pr=gv(q,'c.p_top','dsPilot');ModelUtil.remove('PilotRead');assert(max(abs(pr-pp))<1e-3);
write_snapshot_json(fullfile(r,'data','macro_native_preflight.json'),struct('pass',true,'actual_COMSOL_macro_pilot_solve',true,'duration_s',10,'rho_e_kg_m3',cfg.rho_e_kg_m3,'current_rho_at_start_kg_m3',rho(1),'Cp_J_kgK',cp(1),'force_balance_relative_error',forceerr,'saved_readback_pass',true,'model',file,'physical_validation',false));
fprintf('V2_MACRO_10S_PREFLIGHT_PASS rho_ref=%.7g force=%.4g\n',cfg.rho_e_kg_m3,forceerr);
end
