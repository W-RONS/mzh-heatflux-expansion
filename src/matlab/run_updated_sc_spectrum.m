function run_updated_sc_spectrum()
r=getenv('REPRO_RUN_DIR');import com.comsol.model.util.*
try
 x=jsondecode(fileread(fullfile(r,'inputs','TBBA_joint_candidate.json')));p=x.parameters;cfig=jsondecode(fileread(fullfile(r,'inputs','adopted_setup.json')));
 m=ModelUtil.create('SCUpdatedTBBA');m.hist.disable;c=m.component.create('c',true);v=c.variable.create('v');m.param.set('S','1e9[Pa]');m.param.set('omega','0[1/s]');m.param.set('Gb',sprintf('%.17g[Pa]',p.Ginf_kPa*1e3));m.param.set('Gv',sprintf('%.17g[Pa]',p.Gv_kPa*1e3));m.param.set('tau',sprintf('%.17g[s]',p.tau_s));m.param.set('Kb','1.25e9[Pa]');v.set('kc','S*(kr+i*ki)');v.set('gc','S*(gr+i*gi)');v.set('zeta','gc*(9*kc+8*gc)/(6*(kc+2*gc))');v.set('Gbind','Gb+Gv*i*omega*tau/(1+i*omega*tau)');
 fk={};fg={};phi=[];Ks=[];Gs=[];
 for j=1:5
  if j<5
   if iscell(cfig.components),cc=cfig.components{j};else,cc=cfig.components(j);end;f=cc.electrode_volume_fraction;
   if j==3,ks='Kb';gs='Gbind';K=1.25e9;G=(p.Ginf_kPa+p.Gv_kPa)*1e3;else,K=cc.E/(3*(1-2*cc.nu));G=cc.E/(2*(1+cc.nu));ks=sprintf('%.17g[Pa]',K);gs=sprintf('%.17g[Pa]',G);end
  else,f=.3;K=0;G=0;ks='0[Pa]';gs='0[Pa]';end
  phi(j)=f;Ks(j)=K;Gs(j)=G;fk{j}=sprintf('%.17g*((%s)-kc)/((%s)+4*gc/3)',f,ks,ks);fg{j}=sprintf('%.17g*((%s)-gc)/((%s)+zeta)',f,gs,gs);
 end
 v.set('fk',strjoin(fk,'+'));v.set('fg',strjoin(fg,'+'));q=c.physics.create('ge','GlobalEquations').feature('ge1');q.set('name',{'kr';'ki';'gr';'gi'});q.set('equation',{'real(fk)';'imag(fk)';'real(fg)';'imag(fg)'});q.set('initialValueU',{'15';'0';'10';'0'});q.set('initialValueUt',{'0';'0';'0';'0'});q.set('DependentVariableQuantity','none');q.set('CustomDependentVariableUnit','1');q.set('SourceTermQuantity','none');q.set('CustomSourceTermUnit','1');m.study.create('std');m.study('std').create('stat','Stationary');m.study('std').createAutoSequences('all');m.sol('sol1').feature('s1').set('stol','1e-12');
 w=unique([0 logspace(-5,5,61) logspace(-4.93,4.91,32)]);out=zeros(numel(w),7);
 for j=1:numel(w),m.param.set('omega',sprintf('%.17g[1/s]',w(j)));m.study('std').run;out(j,1)=w(j);ee={'real(c.kc)','imag(c.kc)','real(c.gc)','imag(c.gc)','abs(c.fk)','abs(c.fg)'};for k=1:6,z=double(mphglobal(m,ee{k}));out(j,k+1)=z(end);end;end
 assert(max(out(:,6:7),[],'all')<1e-7);T=array2table(out,'VariableNames',{'omega_rad_s','K_storage_Pa','K_loss_Pa','G_storage_Pa','G_loss_Pa','K_residual','G_residual'});writetable(T,fullfile(r,'data','TBBA_updated_SC_spectrum.csv'));mphsave(m,fullfile(r,'models','TBBA_updated_SC_spectrum.mph'));before=out(end,2);ModelUtil.remove('SCUpdatedTBBA');m=mphload(fullfile(r,'models','TBBA_updated_SC_spectrum.mph'),'ReadSC');delta=abs(double(mphglobal(m,'real(c.kc)'))-before);ModelUtil.remove('ReadSC');assert(delta<1e-3);
 meta=struct('actual_COMSOL_solve',true,'K_equilibrium_Pa',out(1,2),'G_equilibrium_Pa',out(1,4),'K_high_Pa',out(end,2),'G_high_Pa',out(end,4),'readback_difference_Pa',delta,'intrinsic_binder_bulk_relaxation',false,'effective_bulk_relaxation_retained',true,'reference_porosity',.3,'phi',phi,'phase_K_Pa',Ks,'phase_G_instantaneous_Pa',Gs,'scope','initial unyielded small-mechanical-strain linearization of joint-fit finite viscoelastoplastic binder; does not replace nonlinear plastic interface');writejson(fullfile(r,'data','updated_SC_receipt.json'),meta);fprintf('UPDATED_SC_SPECTRUM_COMPLETE %s\n',jsonencode(meta));
catch ME,writejson(fullfile(r,'logs','SC_failure.json'),struct('message',ME.message,'report',getReport(ME)));rethrow(ME);end
end
function writejson(p,x),f=fopen(p,'w','n','UTF-8');fprintf(f,'%s',jsonencode(x,PrettyPrint=true));fclose(f);end
function stop(pid),try,com.comsol.model.util.ModelUtil.disconnect;catch,end;system(sprintf('kill %d',pid));end
