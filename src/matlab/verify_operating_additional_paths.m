function verify_operating_additional_paths()
r=getenv('REPRO_RUN_DIR');import com.comsol.model.util.*
p=jsondecode(fileread(fullfile(r,'inputs','parameters.json')));small=jsondecode(fileread(fullfile(r,'data','small_strain_SC.json')));
ends=[.045 .01 -.04;-.03 -.02 .02;.04 .035 -.045;-.04 .01 .035];s=linspace(0,1,31)';rec=struct;
for j=1:size(ends,1)
 name=sprintf('validate_extra_%d',j);f=fullfile(r,'data',[name '_receipt.json']);if isfile(f),rec.(name)=jsondecode(fileread(f));continue;end
 [m,ex]=create_finite_sc_model(p,small);[T,met]=integrate_finite_sc(m,ex,p,small,exp(s*ends(j,:)),zeros(31,3),name,r,false);rec.(name)=met;ModelUtil.remove('FiniteSC');
end
f=fopen(fullfile(r,'data','additional_path_solve_receipts.json'),'w','n','UTF-8');fprintf(f,'%s',jsonencode(rec,PrettyPrint=true));fclose(f);fprintf('ADDITIONAL_PATHS_COMPLETE\n');
end
function stop(pid),try,com.comsol.model.util.ModelUtil.disconnect;catch,end;system(sprintf('kill %d',pid));end
