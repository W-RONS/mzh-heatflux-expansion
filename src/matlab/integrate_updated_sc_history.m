function [T,met,s]=integrate_updated_sc_history(p,times,targets,weights,plastic,outprefix,opts)
% Callable material-point interface. All input targets are strains / Mandel;
% stress targets currently zero. One coupled COMSOL stationary solve per step.
if nargin<7,opts=struct;end
[m,ex]=create_updated_sc_model(p);import com.comsol.model.util.*
s=struct('E',zeros(6,1),'S',zeros(6,1),'P',0,'sb',zeros(6,1),'qb',zeros(6,1),'p',zeros(6,1),'alpha',0,'phaseE',zeros(5,6),'zK',zeros(4,1),'zD',zeros(4,6),'qref',zeros(6,1));
N=numel(times);rows=zeros(N,38);rows(1,1)=times(1);maxRoot=0;maxStressClosure=0;maxStrainClosure=0;maxConstitutive=0;maxPlasticTrace=0;maxBinderPrincipal=0;maxComparisonChange=0;firstYield=NaN;beg=tic;
for it=2:N
 dt=times(it)-times(it-1);assert(dt>0);old=s;[hh,aux]=make_history(p,s,dt,targets(it,:)',weights(it,:)',plastic);
 tab=[(1:130)' hh];m.func('history').set('table',arrayfun(@(x)sprintf('%.17g',x),tab,'UniformOutput',false));
 m.study('std').run;vv=cell(1,numel(ex));[vv{:}]=mphglobal(m,ex);v=cellfun(@(x)real(x(end)),vv);
 dE=v(1:6)';dS=v(7:12)';s.E=s.E+dE;s.S=s.S+dS;s.P=s.P+v(31);s.sb=v(13:18)';s.qb=v(19:24)';s.p=s.p+v(25:30)';s.alpha=s.alpha+v(32);
 if v(32)>1e-10&&isnan(firstYield),firstYield=times(it);end
 dV=zeros(5,1);dD=zeros(5,6);for ir=1:5,jj=43+(ir-1)*7;dV(ir)=v(jj);dD(ir,:)=v(jj+1:jj+6);end
 dphase=dD;dphase(:,1:3)=dphase(:,1:3)+dV/3;s.phaseE=s.phaseE+dphase;
 EVold=sum(old.E(1:3));EVinc=sum(dE(1:3));EDold=dev(old.E);EDinc=dev(dE);
 for ir=1:4
  a=exp(-dt/p.phase_kernels(ir).AK.tau_s);h=p.phase_kernels(ir).AK.tau_s*(1-a)/dt;s.zK(ir)=a*old.zK(ir)+(1-a)*EVold+(1-h)*EVinc;
  a=exp(-dt/p.phase_kernels(ir).AG.tau_s);h=p.phase_kernels(ir).AG.tau_s*(1-a)/dt;s.zD(ir,:)=a*old.zD(ir,:)+(1-a)*EDold'+(1-h)*EDinc';
 end
 refBD=aux.aD(3)*EDinc+aux.histD(3,:)';s.qref=aux.ab*old.qref+2*(p.binder.G_branch_Pa(1)/1e9)*aux.hb*refBD;
 % Independent averaging and constitutive bookkeeping checks; root outputs are preserved.
 ps=zeros(5,6);for ir=1:5,pe=s.phaseE(ir,:)';ed=dev(pe);ps(ir,:)=2*(p.G_elastic_Pa(ir)/1e9)*ed';ps(ir,1:3)=ps(ir,1:3)+(p.K_Pa(ir)/1e9)*sum(pe(1:3));end
 ps(3,:)=s.sb';ps(3,1:3)=ps(3,1:3)+(p.K_Pa(3)/1e9)*sum(s.phaseE(3,1:3));macro=s.S;macro(1:3)=macro(1:3)+s.P;
 stressErr=max(abs(p.phi(:)'*ps-macro'))*1e9;strainErr=max(abs(p.phi(:)'*s.phaseE-s.E'));
 cb=2*(p.binder.G_infinity_Pa/1e9)*(dev(s.phaseE(3,:)')-s.p)+s.qb;consErr=max(abs(cb-s.sb))*1e9;
 principal=max(abs(eig(mandel(s.phaseE(3,:)'))));root=max(v(39:42));trp=abs(sum(s.p(1:3)));maxRoot=max(maxRoot,root);maxStressClosure=max(maxStressClosure,stressErr);maxStrainClosure=max(maxStrainClosure,strainErr);maxConstitutive=max(maxConstitutive,consErr);maxPlasticTrace=max(maxPlasticTrace,trp);maxBinderPrincipal=max(maxBinderPrincipal,principal);maxComparisonChange=max(maxComparisonChange,abs(v(36)-v(38))*1e9);
 rows(it,:)=[times(it) s.E' macro'*1e9 s.p' s.alpha sqrt(1.5*sum(s.sb.^2))*1e9 v(34:38)*1e9 v(32) strainErr stressErr principal root trp s.phaseE(3,:)];
 if isfield(opts,'snapshot_times') && any(abs(times(it)-opts.snapshot_times)<1e-10)
  snap=sprintf('%s_snapshot_%.6fs',outprefix,times(it));mphsave(m,[snap '.mph']);save([snap '.mat'],'hh','v','p','it','times');
 end
 if mod(it-1,100)==0||it==N
  fprintf('SC_STEP %s %d/%d t=%.6g alpha=%.7g root=%.3g closure=%.3gPa elapsed=%.1fs\n',outprefix,it,N,times(it),s.alpha,root,stressErr,toc(beg));
  save([outprefix '_checkpoint.mat'],'s','it','times','targets','weights','p','opts','rows');
 end
 assert(all(isfinite(v))&&root<1e-7&&stressErr<10&&strainErr<1e-7&&consErr<1&&trp<1e-7,'Incremental root or closure failed');
end
cols={'time_s'};for n={'e','sigma','p'},for j=1:6,cols{end+1}=sprintf('%s%d',n{1},j);end;end;cols=[cols {'alpha','binder_seq_Pa','binder_iso_tangent_Pa','K_comparison_Pa','G_comparison_Pa','K_unyielded_comparison_Pa','G_unyielded_comparison_Pa','delta_alpha','strain_average_error','stress_average_error_Pa','binder_max_abs_principal_strain','max_SC_root_residual','plastic_trace'}];for j=1:6,cols{end+1}=sprintf('binder_e%d',j);end
assert(numel(cols)==size(rows,2));T=array2table(rows,'VariableNames',cols);writetable(T,[outprefix '.csv']);
met=struct('actual_COMSOL_stationary_increment_solves',true,'increments',N-1,'elapsed_seconds',toc(beg),'max_SC_equation_residual',maxRoot,'max_phase_stress_average_error_Pa',maxStressClosure,'max_phase_strain_average_error',maxStrainClosure,'max_binder_constitutive_bookkeeping_error_Pa',maxConstitutive,'max_plastic_trace',maxPlasticTrace,'max_binder_principal_strain',maxBinderPrincipal,'max_change_comparison_G_from_unyielded_Pa',maxComparisonChange,'first_yield_time_s',firstYield,'final_alpha',s.alpha,'final_axial_strain',s.E(1),'peak_axial_stress_Pa',max(T.sigma1),'physical_validation',false,'updated_comparison_each_increment',true,'frozen_reference_hereditary_residual_assumption',true,'small_strain_screen_pass',maxBinderPrincipal<.05);
mphsave(m,[outprefix '.mph']);qbefore=v;ModelUtil.remove('IncrementSC');read=mphload([outprefix '.mph'],'ReadIncrement');vals=cell(1,numel(ex));[vals{:}]=mphglobal(read,ex);qafter=cellfun(@(x)real(x(end)),vals);met.saved_last_increment_readback_error=max(abs(qafter-qbefore));met.saved_readback_pass=met.saved_last_increment_readback_error<1e-10;ModelUtil.remove('ReadIncrement');met.numerical_pass=maxRoot<1e-7&&maxStressClosure<10&&maxStrainClosure<1e-7&&maxConstitutive<1&&maxPlasticTrace<1e-7&&met.saved_readback_pass;writejson([outprefix '_receipt.json'],met);assert(met.numerical_pass);save([outprefix '_final_state.mat'],'s','p','times','targets','weights','opts');
end
function [h,a]=make_history(p,s,dt,target,weights,plastic)
a=struct;ab=exp(-dt/p.binder.tau_s(1));hb=p.binder.tau_s(1)*(1-ab)/dt;galg=p.binder.G_infinity_Pa/1e9+p.binder.G_branch_Pa(1)/1e9*hb;aK=zeros(5,1);aD=zeros(5,1);histK=zeros(5,1);histD=zeros(5,6);EV=sum(s.E(1:3));ED=dev(s.E);
for ir=1:4
 q=p.phase_kernels(ir).AK;al=exp(-dt/q.tau_s);hl=q.tau_s*(1-al)/dt;aK(ir)=q.DC+q.branch*hl;histK(ir)=-q.branch*(1-al)*(EV-s.zK(ir));
 q=p.phase_kernels(ir).AG;al=exp(-dt/q.tau_s);hl=q.tau_s*(1-al)/dt;aD(ir)=q.DC+q.branch*hl;histD(ir,:)=-q.branch*(1-al)*(ED'-s.zD(ir,:));
end
f=p.phi(:);aK(5)=(1-sum(f(1:4).*aK(1:4)))/f(5);aD(5)=(1-sum(f(1:4).*aD(1:4)))/f(5);histK(5)=-sum(f(1:4).*histK(1:4))/f(5);histD(5,:)=-f(1:4)'*histD(1:4,:)/f(5);
Kr=p.K_Pa(:)/1e9;Gr=p.G_elastic_Pa(:)/1e9;Gr(3)=galg;srhist=2*Gr.*histD;srhist(3,:)=srhist(3,:)+(ab-1)*s.qref';
h=zeros(130,1);h(1)=dt;h(2)=s.alpha;h(3:8)=s.sb;h(9:14)=s.qb;h(15:20)=s.S;h(21)=s.P;h(22:27)=s.E;h(28:33)=target;h(34:39)=weights;h(40)=double(plastic);h(41:45)=aK;h(46:50)=histK;h(51:55)=aD;h(56:85)=reshape(histD',[],1);h(86:115)=reshape(srhist',[],1);h(116)=sum(f.*Kr.*aK);h(117)=sum(f.*Kr.*histK);h(118)=sum(f.*2.*Gr.*aD);h(119:124)=srhist'*f;a.aD=aD;a.histD=histD;a.ab=ab;a.hb=hb;
end
function d=dev(e),d=e;d(1:3)=d(1:3)-sum(e(1:3))/3;end
function a=mandel(e),a=[e(1) e(6)/sqrt(2) e(5)/sqrt(2);e(6)/sqrt(2) e(2) e(4)/sqrt(2);e(5)/sqrt(2) e(4)/sqrt(2) e(3)];end
function writejson(p,x),f=fopen(p,'w','n','UTF-8');assert(f>0);fprintf(f,'%s',jsonencode(x,PrettyPrint=true));fclose(f);end
