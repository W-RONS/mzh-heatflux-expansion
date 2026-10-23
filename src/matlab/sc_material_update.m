function [snew,stress_Pa,C_Pa,diag]=sc_material_update(m,ex,p,sold,dt,Enew,plastic,with_tangent)
% Nonlinear homogeneous material-point interface, SI stress and Mandel strain.
% m/ex from create_updated_sc_model(p). COMSOL supplies every root.
% The caller commits snew only after its outer equilibrium iteration converges.
if nargin<8,with_tangent=false;end
[h,aux]=sc_history_payload(p,sold,dt,Enew(:),zeros(6,1),plastic);[v,stress_Pa]=solve(m,ex,h);snew=advance(p,sold,dt,v,aux);diag=struct('SC_residual',max(v(39:42)),'comparison_K_Pa',v(35)*1e9,'comparison_G_Pa',v(36)*1e9,'binder_isotropized_algorithmic_G_Pa',v(34)*1e9,'delta_alpha',v(32));C_Pa=[];
if with_tangent
 C_Pa=zeros(6);de=1e-7;
 for j=1:6,hp=h;hm=h;hp(27+j)=hp(27+j)+de;hm(27+j)=hm(27+j)-de;[~,sp]=solve(m,ex,hp);[~,sm]=solve(m,ex,hm);C_Pa(:,j)=(sp-sm)/(2*de);end
 solve(m,ex,h); % Restore the accepted trial, not the last perturbation.
end
end
function [v,sigma]=solve(m,ex,h)
tab=[(1:130)' h];m.func('history').set('table',arrayfun(@(x)sprintf('%.17g',x),tab,'UniformOutput',false));m.study('std').run;vv=cell(1,numel(ex));[vv{:}]=mphglobal(m,ex);v=cellfun(@(x)real(x(end)),vv);sigma=h(15:20)+v(7:12)';sigma(1:3)=sigma(1:3)+h(21)+v(31);sigma=sigma*1e9;assert(max(v(39:42))<1e-7);
end
function s=advance(p,s,dt,v,aux)
old=s;dE=v(1:6)';s.E=s.E+dE;s.S=s.S+v(7:12)';s.P=s.P+v(31);s.sb=v(13:18)';s.qb=v(19:24)';s.p=s.p+v(25:30)';s.alpha=s.alpha+v(32);dV=zeros(5,1);dD=zeros(5,6);for ir=1:5,jj=43+(ir-1)*7;dV(ir)=v(jj);dD(ir,:)=v(jj+1:jj+6);end;dphase=dD;dphase(:,1:3)=dphase(:,1:3)+dV/3;s.phaseE=s.phaseE+dphase;
EVold=sum(old.E(1:3));EVinc=sum(dE(1:3));EDold=dev(old.E);EDinc=dev(dE);
for ir=1:4
 a=exp(-dt/p.phase_kernels(ir).AK.tau_s);h=p.phase_kernels(ir).AK.tau_s*(1-a)/dt;s.zK(ir)=a*old.zK(ir)+(1-a)*EVold+(1-h)*EVinc;
 a=exp(-dt/p.phase_kernels(ir).AG.tau_s);h=p.phase_kernels(ir).AG.tau_s*(1-a)/dt;s.zD(ir,:)=a*old.zD(ir,:)+(1-a)*EDold'+(1-h)*EDinc';
end
refBD=aux.aD(3)*EDinc+aux.histD(3,:)';s.qref=aux.ab*old.qref+2*(p.binder.G_branch_Pa(1)/1e9)*aux.hb*refBD;
end
function d=dev(e),d=e;d(1:3)=d(1:3)-sum(e(1:3))/3;end
