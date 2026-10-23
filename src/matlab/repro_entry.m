function repro_entry()
r=getenv('REPRO_RUN_DIR');stage=getenv('REPRO_STAGE');root=getenv('REPRO_ROOT');cfg=jsondecode(fileread(fullfile(r,'inputs','model_config.json')));cl=repro_server(r);import com.comsol.model.util.*
if strcmp(stage,'smoke'),repro_material_smoke(r);return;end
if strcmp(stage,'sc-pib'),repro_pib_small_sc(r);run_finite_sc_paths;verify_operating_additional_paths;return;end
if strcmp(stage,'sc-tbba'),run_updated_sc_spectrum;return;end
names={'TBBA','PIB'};choice=getenv('REPRO_MATERIAL');if any(strcmp(choice,{'TBBA','PIB'})),names={choice};end
for nn=names
 name=nn{1};tag=['Repro' name];base=fullfile(r,'models',[name '_10MPa_STATE0.mph']);ready=fullfile(r,'models',[name '_five_layer_one_cycle_READY.mph']);solved=fullfile(r,'models',[name '_five_layer_one_cycle_SOLVED.mph']);
 if any(strcmp(stage,{'build','preload'}))
  [m,G]=create_five_layer_model(cfg,r,name,tag);assert(m.sol('sol1').isEmpty);assert(cast(m.component('c').mesh('mesh1').getNumElem,'double')==4608);writejson(fullfile(r,'data',[name '_geometry.json']),G);
  if strcmp(stage,'build')
   mphsave(m,fullfile(r,'models',[name '_UNSOLVED.mph']));ModelUtil.remove(tag);continue
  end
  % Ramp from a stress-free rebuild; never depend on a legacy 5 MPa solved model.
  for p=[1,5,10]
   m.param.set('p0',sprintf('%.17g[MPa]',p));m.study('pre').run;x=five_preload_metrics(m,G,name);assert(x.numerical_force_screen&&min(x.layer_min_J)>0);fprintf('PRELOAD %s %g MPa\n',name,p);
  end
  m.param.set('w_pre',sprintf('%.17g[m]',x.mean_top_w_m));m.param.set('frame_on','1');m.study('pre').run;x=five_preload_metrics(m,G,name);assert(abs(x.pressure_Pa-1e7)<1&&x.reaction_balance_relative_error<1e-6&&x.contact_pressure_integral_relative_error<1e-5);
  if strcmp(name,'TBBA'),assert(abs(x.state_time_max_s)<1e-12&&x.plastic_alpha<1e-10);end
  five_background_export(m,G,name,r);m.modelPath(fullfile(r,'models'));mphsave(m,base);writejson(fullfile(r,'data',[name '_stationary_receipt.json']),struct('stationary_pass',true,'metrics',x,'state_time_s',0,'physical_validation',false));ModelUtil.remove(tag);continue
 end
 if strcmp(stage,'cycle')
  assert(isfile(base),'Run preload first');m=mphload(base,tag);m.hist.disable;assert(~m.sol('sol1').isEmpty&&numel(cell(m.sol.tags))==1);G=jsondecode(fileread(fullfile(r,'data',[name '_geometry.json'])));
  assert(abs(double(mphglobal(m,'c.p_top','dataset','dset1'))-1e7)<1);assert(double(m.param.evaluate('frame_on'))==1);
  m.param.set('preload_mode','0');m.param.set('drive_on','1');m.param.set('qscale','1');if strcmp(name,'TBBA'),m.param.set('sc_static','0');end
  m.component('c').physics('ht').feature('flux').set('q0','if(isdefined(t),drive_on*qscale*q0*sin(2*pi*t/Pcycle),0[W/m^2])');
  before=cell(m.sol.tags);m.study.create('cycle');st=m.study('cycle').create('time','Transient');st.set('geometricNonlinearity',true);st.set('tlist',cfg.solver.saved_times);m.study('cycle').createAutoSequences('all');new=setdiff(cell(m.sol.tags),before,'stable');assert(numel(new)==1);ss=m.sol(new{1});ss.feature('v1').set('initmethod','sol');ss.feature('v1').set('initsol','sol1');ss.feature('v1').set('solnum','last');ts=ss.feature('t1');ts.set('rtol',sprintf('%.17g',cfg.solver.rtol));ts.set('maxstepconstraintbdf','const');ts.set('maxstepbdf',sprintf('%.17g',cfg.solver.max_time_step_s));ts.set('initialstepbdfactive','on');ts.set('initialstepbdf',sprintf('%.17g',cfg.solver.initial_time_step_s));ts.set('tstepsbdf','strict');
  if any(strcmp(cell(ts.feature.tags),'fc1')),ts.feature('fc1').set('maxiter',cfg.solver.fully_coupled_maxiter);end
  m.result.dataset.create('dsCycle','Solution');m.result.dataset('dsCycle').set('solution',new{1});mphsave(m,ready);ModelUtil.showProgress(fullfile(r,'logs',[name '_cycle_progress.log']));m.study('cycle').run;mphsave(m,solved);rec=extract_five_cycle(m,name,r);writejson(fullfile(r,'data',[name '_cycle_receipt.json']),rec);export_projected_thickness(m,r,name,G);ModelUtil.remove(tag);continue
 end
 if strcmp(stage,'export')
  assert(isfile(solved));m=mphload(solved,tag);G=jsondecode(fileread(fullfile(r,'data',[name '_geometry.json'])));rec=extract_five_cycle(m,name,r);writejson(fullfile(r,'data',[name '_cycle_receipt.json']),rec);export_projected_thickness(m,r,name,G);ModelUtil.remove(tag);continue
 end
 error('Unsupported stage %s',stage);
end
writejson(fullfile(r,'data',['stage_' stage '.json']),struct('stage',stage,'complete',true,'full_thermal_cycle_run',strcmp(stage,'cycle'),'physical_validation',false));
end
function export_projected_thickness(m,r,name,G)
wi=cell(1,2);wp=zeros(1,2);
for face=1:2
 bd=G.low(4);if face==2,bd=G.high(4);end
 [num,den]=mphint2(m,{'2*pi*R*w','2*pi*R'},'line','selection',bd,'dataset','dsCycle','intsurface','off');wi{face}=double(num)./double(den);
 [num,den]=mphint2(m,{'2*pi*R*w','2*pi*R'},'line','selection',bd,'dataset','dset1','intsurface','off');wp(face)=double(num)/double(den);
end
t=double(mphglobal(m,'t','dataset','dsCycle'));dh=wi{2}(:)-wi{1}(:)-(wp(2)-wp(1));writetable(table(t(:),dh,'VariableNames',{'time_s','material_projected_area_delta_h_m'}),fullfile(r,'data',[name '_reviewed_electrode_thickness.csv']));
end
