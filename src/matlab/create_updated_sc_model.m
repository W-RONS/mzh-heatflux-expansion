function [m,ex]=create_updated_sc_model(p)
% SI inputs; algebraic COMSOL equations use 1 GPa as stress scale.
import com.comsol.model.util.*
m=ModelUtil.create('IncrementSC');m.hist.disable;m.label('History-enriched incremental affine SC | current increment checkpoint');c=m.component.create('c',true);v=c.variable.create('vars');b=p.binder;S=1e9;
for j=1:5
 m.param.set(sprintf('f%d',j),sprintf('%.17g',p.phi(j)));m.param.set(sprintf('K%d',j),sprintf('%.17g',p.K_Pa(j)/S));m.param.set(sprintf('G%d',j),sprintf('%.17g',p.G_elastic_Pa(j)/S));
end
m.param.set('gbi',sprintf('%.17g',b.G_infinity_Pa/S));m.param.set('gbv',sprintf('%.17g',b.G_branch_Pa(1)/S));m.param.set('tb',sprintf('%.17g',b.tau_s(1)));
if isfield(b,'yield_initial_Pa'),Y=b.yield_initial_Pa/S;H=b.isotropic_linear_hardening_Pa/S;else,Y=1e20;H=0;end;m.param.set('Y',sprintf('%.17g',Y));m.param.set('H',sprintf('%.17g',H));m.param.set('H3',sprintf('%.17g',b.isotropic_cubic_hardening_Pa/S));m.param.set('Escale','25');
f=m.func.create('history','Interpolation');f.set('funcname','histv');tab=[(1:130)' zeros(130,1)];f.set('table',arrayfun(@(x)sprintf('%.17g',x),tab,'UniformOutput',false));f.set('argunit','1');f.set('fununit','1');f.set('interp','linear');f.set('extrap','const');
v.set('dt','histv(1)');v.set('ab','exp(-dt/tb)');v.set('hb','tb*(1-ab)/dt');v.set('ga','gbi+gbv*hb');v.set('dv','u1+u2+u3');
for j=1:6
 if j<=3,v.set(sprintf('dd%d',j),sprintf('u%d-dv/3',j));else,v.set(sprintf('dd%d',j),sprintf('u%d',j));end
 v.set(sprintf('trial%d',j),sprintf('histv(%d)+2*ga*d%d+(ab-1)*histv(%d)',2+j,j,8+j));
end
v.set('qtr',['sqrt(1.5*(' strjoin(arrayfun(@(j)sprintf('trial%d^2',j),1:6,'UniformOutput',false),'+') ')+1e-24)']);v.set('dalpha','aaInc');v.set('Htan','H+3*H3*(histv(2)+aaInc)^2');v.set('active','if(dalpha>0,1,0)');v.set('beta','3*ga*dalpha/qtr');v.set('giso','ga*(1-0.8*beta-active*0.2*3*ga/(3*ga+Htan))');
for j=1:6
 v.set(sprintf('dp%d',j),sprintf('1.5*dalpha*trial%d/qtr',j));v.set(sprintf('sb%d',j),sprintf('trial%d-2*ga*dp%d',j,j));v.set(sprintf('dsb%d',j),sprintf('sb%d-histv(%d)',j,2+j));v.set(sprintf('qb%d',j),sprintf('ab*histv(%d)+2*gbv*hb*(d%d-dp%d)',8+j,j,j));
end
v.set('zet','gg*(9*kk+8*gg)/(6*(kk+2*gg))');v.set('zref','rg*(9*rk+8*rg)/(6*(rk+2*rg))');v.set('Mb','4*gg/3');
fk={};fg={};frk={};frg={};Bk={};Bd={};hK={};
for ir=1:5
 if ir==3,gr='ga';ga='giso';else,gr=sprintf('G%d',ir);ga=gr;end
 v.set(sprintf('Gr%d',ir),gr);v.set(sprintf('arK%d',ir),sprintf('(rk+4*rg/3)/(K%d+4*rg/3)',ir));v.set(sprintf('arD%d',ir),sprintf('(rg+zref)/(%s+zref)',gr));
 v.set(sprintf('hV%d',ir),sprintf('(histv(%d)-arK%d)*dv+histv(%d)+( (K%d*(histv(%d)-arK%d)-(histv(116)-rk))*dv+K%d*histv(%d)-histv(117))/Mb',40+ir,ir,45+ir,ir,40+ir,ir,ir,45+ir));
 for j=1:6
  idH=55+(ir-1)*6+j;idS=85+(ir-1)*6+j;
  v.set(sprintf('hD%d_%d',ir,j),sprintf('(histv(%d)-arD%d)*dd%d+histv(%d)+( (2*Gr%d*(histv(%d)-arD%d)-(histv(118)-2*rg))*dd%d+histv(%d)-histv(%d))/(2*zet)',50+ir,ir,j,idH,ir,50+ir,ir,j,idS,118+j));
 end
 fk{ir}=sprintf('f%d*(K%d-kk)/(K%d+4*gg/3)',ir,ir,ir);fg{ir}=sprintf('f%d*((%s)-gg)/((%s)+zet)',ir,ga,ga);frk{ir}=sprintf('f%d*(K%d-rk)/(K%d+4*rg/3)',ir,ir,ir);frg{ir}=sprintf('f%d*((%s)-rg)/((%s)+zref)',ir,gr,gr);
 Bk{ir}=sprintf('f%d*K%d/(K%d+Mb)',ir,ir,ir);hK{ir}=sprintf('f%d*K%d/(K%d+Mb)*hV%d',ir,ir,ir,ir);if ir~=3,Bd{end+1}=sprintf('f%d*G%d/(G%d+zet)',ir,ir,ir);end
end
v.set('fk',strjoin(fk,'+'));v.set('fg',strjoin(fg,'+'));v.set('frk',strjoin(frk,'+'));v.set('frg',strjoin(frg,'+'));v.set('BK',strjoin(Bk,'+'));v.set('BD',strjoin(Bd,'+'));v.set('dPM',['Mb*(BK*dv+(' strjoin(hK,'+') '))/(1-BK)']);
for j=1:6
 tt={};for ir=[1 2 4 5],tt{end+1}=sprintf('f%d*G%d/(G%d+zet)*hD%d_%d',ir,ir,ir,ir,j);end
 v.set(sprintf('dSM%d',j),sprintf('(2*zet*BD*dd%d+2*zet*(%s)+f3*dsb%d)/(1-BD)',j,strjoin(tt,'+'),j));
 if j<=3,v.set(sprintf('sigma%d',j),sprintf('histv(21)+dPM+histv(%d)+dSM%d',14+j,j));else,v.set(sprintf('sigma%d',j),sprintf('histv(%d)+dSM%d',14+j,j));end
end
for ir=1:5
 v.set(sprintf('dV%d',ir),sprintf('(Mb*(dv+hV%d)+dPM)/(K%d+Mb)',ir,ir));
 for j=1:6
  if ir==3,v.set(sprintf('dD%d_%d',ir,j),sprintf('d%d',j));else,v.set(sprintf('dD%d_%d',ir,j),sprintf('(zet*(dd%d+hD%d_%d)+dSM%d/2)/(G%d+zet)',j,ir,j,j,ir));end
 end
end
names={};eqs={};
for j=1:6,names{end+1}=sprintf('d%d',j);eqs{end+1}=sprintf('d%d-dd%d-hD3_%d+(dsb%d-dSM%d)/(2*zet)',j,j,j,j,j);end
for j=1:6,names{end+1}=sprintf('u%d',j);eqs{end+1}=sprintf('(1-histv(%d))*(u%d+histv(%d)-histv(%d))+histv(%d)*(sigma%d-histv(%d))/Escale',33+j,j,21+j,27+j,33+j,j,124+j);end
names=[names {'kk','gg','rk','rg','aaInc'}];eqs=[eqs {'fk','fg','frk','frg','aaInc-histv(40)*max((qtr-Y-H*(histv(2)+aaInc)-H3*(histv(2)+aaInc)^3)/(3*ga),0)'}];q=c.physics.create('ge','GlobalEquations').feature('ge1');q.set('name',names');q.set('equation',eqs');ini=[repmat({'0'},12,1);{'15';'10';'15';'10';'0'}];q.set('initialValueU',ini);q.set('initialValueUt',repmat({'0'},17,1));q.set('DependentVariableQuantity','none');q.set('CustomDependentVariableUnit','1');q.set('SourceTermQuantity','none');q.set('CustomSourceTermUnit','1');m.study.create('std');m.study('std').create('stat','Stationary');m.study('std').createAutoSequences('all');m.sol('sol1').feature('s1').set('stol','1e-11');
ex={};for nm={'u','dSM','sb','qb','dp'},n=nm{1};for j=1:6,ex{end+1}=sprintf('c.%s%d',n,j);end;end
ex=[ex {'c.dPM','c.dalpha','c.qtr','c.giso','c.kk','c.gg','c.rk','c.rg','abs(c.fk)','abs(c.fg)','abs(c.frk)','abs(c.frg)'}];
for ir=1:5,ex{end+1}=sprintf('c.dV%d',ir);for j=1:6,ex{end+1}=sprintf('c.dD%d_%d',ir,j);end;end
end
