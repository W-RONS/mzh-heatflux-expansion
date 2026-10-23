function repro_pib_small_sc(r)
import com.comsol.model.util.*
p=jsondecode(fileread(fullfile(r,'inputs','parameters.json')));
m=ModelUtil.create('SmallSC');m.hist.disable;c=m.component.create('c',true);v=c.variable.create('v');
m.param.set('S','1e9[Pa]');v.set('K','1e9[Pa]*kk');v.set('G','1e9[Pa]*gg');v.set('zz','G*(9*K+8*G)/(6*(K+2*G))');
tk={};tg={};
for i=1:5
 tk{i}=sprintf('%.17g*(%.17g[Pa]-K)/(%.17g[Pa]+4*G/3)',p.phi(i),p.K_Pa(i),p.K_Pa(i));
 tg{i}=sprintf('%.17g*(%.17g[Pa]-G)/(%.17g[Pa]+zz)',p.phi(i),p.G_Pa(i),p.G_Pa(i));
end
v.set('fk',strjoin(tk,'+'));v.set('fg',strjoin(tg,'+'));node=c.physics.create('ge','GlobalEquations').feature('ge1');node.set('name',{'kk';'gg'});node.set('equation',{'fk';'fg'});node.set('initialValueU',{'15';'10'});node.set('initialValueUt',{'0';'0'});node.set('DependentVariableQuantity','none');node.set('CustomDependentVariableUnit','1');node.set('SourceTermQuantity','none');node.set('CustomSourceTermUnit','1');
m.study.create('std');m.study('std').create('stat','Stationary');m.study('std').createAutoSequences('all');m.sol('sol1').feature('s1').set('stol','1e-11');m.study('std').run;
K=double(mphglobal(m,'c.K'));G=double(mphglobal(m,'c.G'));E=9*K*G/(3*K+G);nu=(3*K-2*G)/(2*(3*K+G));
met=struct('actual_COMSOL_solve',true,'K_Pa',K,'G_Pa',G,'E_Pa',E,'nu',nu,'density_kg_m3',p.density_kg_m3,'K_residual',abs(double(mphglobal(m,'c.fk'))),'G_residual',abs(double(mphglobal(m,'c.fg'))),'zero_material_relaxation_by_assumption',true);
assert(max([met.K_residual met.G_residual])<1e-7);mphsave(m,fullfile(r,'models','PIB_small_strain_elastic_SC.mph'));ModelUtil.remove('SmallSC');
read=mphload(fullfile(r,'models','PIB_small_strain_elastic_SC.mph'),'ReadSC');met.readback_difference_Pa=abs(double(mphglobal(read,'c.K'))-K);ModelUtil.remove('ReadSC');assert(met.readback_difference_Pa<1e-3);writejson(fullfile(r,'data','small_strain_SC.json'),met);disp(met);
end
