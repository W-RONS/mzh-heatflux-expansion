function [T,met,s]=integrate_finite_sc(m,ex,p,small,targets,control,name,r,saveModel)
% targets=Nx3 principal stretches; control=Nx3, 0=strain, 1=zero nominal stress.
s=struct('lp',ones(5,3),'pp',zeros(5,3),'L',ones(1,3),'P',zeros(1,3),'kgr',[small.K_Pa small.G_Pa 0]/1e9);
N=size(targets,1);rows=zeros(N,50);cols={'step','L1','L2','L3','P1_Pa','P2_Pa','P3_Pa','J','porosity','Kcomp_Pa','Gcomp_Pa','Rcomp_Pa','root_residual','F_average_error','P_average_error_Pa'};
for a=1:5,for j=1:3,cols{end+1}=sprintf('phase%d_lambda%d',a,j);end;end
for a=1:5,for j=1:3,cols{end+1}=sprintf('phase%d_P%d_Pa',a,j);end;end
cols=[cols {'macro_path_work_J_m3','min_phase_J','comparison_qT_Pa','comparison_qL_Pa','phase_average_J_minus_macro_J'}];assert(numel(cols)==50);
work=0;maxroot=0;maxf=0;maxp=0;beg=tic;
for it=1:N
 old=s;hh=[reshape(old.lp',[],1);reshape(old.pp',[],1);old.L';old.P';old.kgr'];
 tab=[(1:39)' hh];m.func('hist').set('table',arrayfun(@(x)sprintf('%.17g',x),tab,'UniformOutput',false));
 for j=1:3,m.param.set(sprintf('target%d',j),sprintf('%.17g',targets(it,j)));m.param.set(sprintf('ctrl%d',j),sprintf('%d',control(it,j)));if size(targets,2)>=6,ps=targets(it,3+j)/1e9;else,ps=0;end;m.param.set(sprintf('stress%d',j),sprintf('%.17g',ps));end
 m.study('std').run;
 vv=cell(1,numel(ex));[vv{:}]=mphglobal(m,ex);z=cellfun(@(x)real(x(end)),vv);
 s.lp=reshape(z(1:15),3,5)';s.pp=reshape(z(16:30),3,5)';s.L=z(31:33);s.P=z(34:36);s.kgr=z(37:39);
 pore=z(40);J=z(41);root=max(abs(z(42:end)));
 fe=max(abs(p.phi(:)'*s.lp-s.L));pe=max(abs(p.phi(:)'*s.pp-s.P))*1e9;
 phaseJ=prod(s.lp,2);qt=s.kgr(2)+s.kgr(3);ql=s.kgr(1)+4*s.kgr(2)/3;
 work=work+sum(.5*(s.P+old.P).*(s.L-old.L))*1e9;
 rows(it,:)=[it s.L s.P*1e9 J pore s.kgr*1e9 root fe pe reshape(s.lp',1,[]) reshape(s.pp',1,[])*1e9 work min(phaseJ) qt*1e9 ql*1e9 p.phi(:)'*phaseJ-J];
 assert(all(isfinite(z))&&root<1e-7&&fe<1e-6&&pe<1e3&&min(phaseJ)>0&&qt>0&&ql>0&&pore>0&&pore<1,'Finite SC root/closure/ellipticity failed');
 maxroot=max(maxroot,root);maxf=max(maxf,fe);maxp=max(maxp,pe);
 if mod(it,10)==0||it==N,fprintf('FINITE_SC %s step=%d/%d J=%.5f pore=%.5f root=%.2g seconds=%.1f\n',name,it,N,J,pore,root,toc(beg));end
end
T=array2table(rows,'VariableNames',cols);writetable(T,fullfile(r,'data',[name '.csv']));
met=struct('actual_COMSOL_increment_solves',N,'elapsed_seconds',toc(beg),'max_root_residual',maxroot,'max_F_average_error',maxf,'max_P_average_error_Pa',maxp,'min_phase_J',min(T.min_phase_J),'min_comparison_qT_Pa',min(T.comparison_qT_Pa),'min_comparison_qL_Pa',min(T.comparison_qL_Pa),'final_macro_path_work_J_m3',work,'porosity_range',[min(T.porosity) max(T.porosity)],'phase_mean_deformation_determinants_not_interpreted_as_true_void_volume',true,'finite_strain_isotropized_reference_sphere_approximation',true,'physical_validation',false);
if saveModel
 out=fullfile(r,'models',[name '_last_increment.mph']);assert(~isfile(out));mphsave(m,out);before=double(mphglobal(m,'c.P1'));import com.comsol.model.util.*;read=mphload(out,'ReadFinite');after=double(mphglobal(read,'c.P1'));met.readback_difference_Pa=abs(before-after)*1e9;ModelUtil.remove('ReadFinite');assert(met.readback_difference_Pa<1e-3);
end
f=fopen(fullfile(r,'data',[name '_receipt.json']),'w','n','UTF-8');fprintf(f,'%s',jsonencode(met,PrettyPrint=true));fclose(f);
end
