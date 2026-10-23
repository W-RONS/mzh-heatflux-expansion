function run_finite_sc_paths()
r=getenv('REPRO_RUN_DIR');import com.comsol.model.util.*
p=jsondecode(fileread(fullfile(r,'inputs','parameters.json')));small=jsondecode(fileread(fullfile(r,'data','small_strain_SC.json')));
cases={};controls={};names={};roles={};
% Every case starts from the reference material state. No old battery task is resumed.
s=linspace(0,1,61)';J=1+.30*s;cases{end+1}=J.^(1/3)*ones(1,3);names{end+1}='train_hydro_expand';controls{end+1}=zeros(61,3);roles{end+1}='train';
s=linspace(0,1,31)';J=1-.06*s;cases{end+1}=J.^(1/3)*ones(1,3);names{end+1}='train_hydro_compress';controls{end+1}=zeros(31,3);roles{end+1}='train';
s=linspace(0,1,51)';cases{end+1}=[ones(51,2) 1+.10*s];names{end+1}='train_uniaxial_free';controls{end+1}=repmat([1 1 0],51,1);roles{end+1}='train';
s=linspace(0,1,31)';cases{end+1}=[ones(31,2) 1-.06*s];names{end+1}='train_uniaxial_compress';controls{end+1}=repmat([1 1 0],31,1);roles{end+1}='train';
s=linspace(0,1,51)';g=.10*s;cases{end+1}=[exp(-g/2) exp(-g/2) exp(g)];names{end+1}='train_isochoric_uniaxial';controls{end+1}=zeros(51,3);roles{end+1}='train';
g=.10*s;cases{end+1}=[exp(g) exp(-g) ones(51,1)];names{end+1}='train_isochoric_shear';controls{end+1}=zeros(51,3);roles{end+1}='train';
s=linspace(0,1,41)';cases{end+1}=[1+.06*s 1+.06*s ones(41,1)];names{end+1}='train_biaxial_free';controls{end+1}=repmat([0 0 1],41,1);roles{end+1}='train';
for js=[.95 1.10 1.25]
 J=linspace(1,js,16)';pre=J.^(1/3)*ones(1,3);g=linspace(0,.08,41)';tail=js^(1/3)*[exp(g) exp(-g) ones(41,1)];
 cases{end+1}=[pre;tail(2:end,:)];names{end+1}=sprintf('train_coupled_J%03d',round(js*100));controls{end+1}=zeros(56,3);roles{end+1}='train';
end
s=linspace(0,1,41)';cases{end+1}=ones(41,3)+s*[.035 -.035 .08];names{end+1}='validate_triaxial_A';controls{end+1}=zeros(41,3);roles{end+1}='validate';
cases{end+1}=ones(41,3)+s*[-.04 .055 .02];names{end+1}='validate_triaxial_B';controls{end+1}=zeros(41,3);roles{end+1}='validate';
cases{end+1}=ones(41,3)+s*[.08 .035 -.035];names{end+1}='validate_permuted_A';controls{end+1}=zeros(41,3);roles{end+1}='isotropy';
s=linspace(0,1,121)';J=1+.30*s;cases{end+1}=J.^(1/3)*ones(1,3);names{end+1}='refine_hydro_expand';controls{end+1}=zeros(121,3);roles{end+1}='refine';
s=linspace(0,1,101)';g=.10*s;cases{end+1}=[exp(-g/2) exp(-g/2) exp(g)];names{end+1}='refine_isochoric_uniaxial';controls{end+1}=zeros(101,3);roles{end+1}='refine';
s=linspace(0,1,81)';cases{end+1}=ones(81,3)+s*[.035 -.035 .08];names{end+1}='refine_triaxial_A';controls{end+1}=zeros(81,3);roles{end+1}='refine';
g=[linspace(0,.08,41) linspace(.08,0,41)];g=g(:);cases{end+1}=[exp(-g/2) exp(-g/2) exp(g)];names{end+1}='check_reversible_loop';controls{end+1}=zeros(82,3);roles{end+1}='loop';
s=linspace(0,1,11)';cases{end+1}=[ones(11,3) zeros(11,2) -1e7*s];names{end+1}='check_10MPa_uniaxial_preload';controls{end+1}=ones(11,3);roles{end+1}='preload';
eps=1e-5;cases{end+1}=[1 1 1;exp(eps) exp(-eps) 1];names{end+1}='check_small_shear';controls{end+1}=zeros(2,3);roles{end+1}='small';
receipts=struct;meta=struct([]);
try
 for c=1:numel(cases)
  name=names{c};file=fullfile(r,'data',[name '_receipt.json']);meta(c).name=name;meta(c).role=roles{c};meta(c).n=size(cases{c},1);
  if isfile(file),receipts.(name)=jsondecode(fileread(file));fprintf('REUSE_COMPLETED %s\n',name);continue;end
  writejson(fullfile(r,'status.json'),struct('stage',['FINITE_SC_' name],'finished',false,'macro_cycle_run',false));
  [m,ex]=create_finite_sc_model(p,small);
  [T,met]=integrate_finite_sc(m,ex,p,small,cases{c},controls{c},name,r,any(strcmp(roles{c},{'train','preload'})));
  ModelUtil.remove('FiniteSC');receipts.(name)=met;
  writejson(fullfile(r,'data','path_solve_receipts.json'),receipts);writejson(fullfile(r,'inputs','path_catalog.json'),meta);
 end
 % Artificial homogeneous-phase limit, distinct from research phases.
 name='check_homogeneous_limit';file=fullfile(r,'data',[name '_receipt.json']);
 if ~isfile(file)
  pc=p;pc.K_Pa=ones(5,1)*2e9;pc.G_Pa=ones(5,1)*1e9;pc.alpha=ones(5,1)*3.0;sm=struct('K_Pa',2e9,'G_Pa',1e9);
  [m,ex]=create_finite_sc_model(pc,sm);s=linspace(0,1,11)';[T,met,ss]=integrate_finite_sc(m,ex,pc,sm,ones(11,3)+s*[.05 -.02 .08],zeros(11,3),name,r,false);
  met.phase_macro_deformation_max_difference=max(abs(ss.lp-ss.L),[],'all');assert(met.phase_macro_deformation_max_difference<1e-7);ModelUtil.remove('FiniteSC');receipts.(name)=met;writejson(file,met);
 end
 writejson(fullfile(r,'inputs','path_catalog.json'),meta);writejson(fullfile(r,'data','path_solve_receipts.json'),receipts);
 writejson(fullfile(r,'status.json'),struct('stage','FINITE_SC_PATHS_SOLVED_HANDOFF_PENDING','finished',false,'macro_cycle_run',false));
 fprintf('FINITE_SC_PATH_BATCH_COMPLETE\n');
catch ME
 writejson(fullfile(r,'logs','paths_failure.json'),struct('message',ME.message,'report',getReport(ME)));rethrow(ME);
end
end
function writejson(p,x),f=fopen(p,'w','n','UTF-8');assert(f>0);fprintf(f,'%s',jsonencode(x,PrettyPrint=true));fclose(f);end
function stop(pid),try,com.comsol.model.util.ModelUtil.disconnect;catch,end;system(sprintf('kill %d',pid));end
