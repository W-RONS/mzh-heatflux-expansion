function [m,G]=create_five_layer_model(cfg,r,name,tag)
import com.comsol.model.util.*
m=ModelUtil.create(tag);m.hist.disable;c=m.component.create('c',true);
g=c.geom.create('geom1',2);g.axisymmetric(true);g.lengthUnit('m');
R=cfg.radius_m;hh=cfg.thickness_m(:)';zz=[0,cumsum(hh)];H=zz(end);tol=1e-10;
for k=1:5
 ta=sprintf('r%d',k);g.create(ta,'Rectangle');g.feature(ta).set('size',[R,hh(k)]);g.feature(ta).set('pos',[0,zz(k)]);
end
g.create('battery','Union');g.feature('battery').selection('input').set({'r2','r3','r4'});g.feature('battery').set('intbnd',true);
g.feature('fin').set('action','assembly');g.feature('fin').set('createpairs',false);g.run;
s=c.physics.create('solid','SolidMechanics','geom1');s.prop('StructuralTransientBehavior').set('StructuralTransientBehavior','Quasistatic');
dom=zeros(1,5);lo=dom;hi=dom;outer=dom;vert=cell(1,5);
tbba=jsondecode(fileread(fullfile(r,'inputs','TBBA_updated_linear_SC_card.json')));
pib=jsondecode(fileread(fullfile(r,'inputs','PIB_electrode_macro_card.json')));
KE=tbba.K_infinity_Pa;GE=tbba.G_infinity_Pa;EE=9*KE*GE/(3*KE+GE);nuE=(3*KE-2*GE)/(2*(3*KE+GE));
if strcmp(name,'PIB'),EE=pib.E_Pa;nuE=pib.nu;end
for k=1:5
 dom(k)=one(mphselectbox(m,'geom1',[-tol,R+tol;zz(k)-tol,zz(k+1)+tol],'domain'));
 adj=mphgetadj(m,'geom1','boundary','domain',dom(k));
 lo(k)=one(intersect(adj,mphselectbox(m,'geom1',[-tol,R+tol;zz(k)-tol,zz(k)+tol],'boundary')));
 hi(k)=one(intersect(adj,mphselectbox(m,'geom1',[-tol,R+tol;zz(k+1)-tol,zz(k+1)+tol],'boundary')));
 outer(k)=one(intersect(adj,mphselectbox(m,'geom1',[R-tol,R+tol;zz(k)-tol,zz(k+1)+tol],'boundary')));
 ax=one(intersect(adj,mphselectbox(m,'geom1',[-tol,tol;zz(k)-tol,zz(k+1)+tol],'boundary')));vert{k}=[ax,outer(k)];
 mat=c.material.create(sprintf('mat%d',k),'Common');mat.selection.set(dom(k));mat.label(cfg.layer_names_bottom_to_top{k});p=mat.propertyGroup('def');
 E=cfg.other_layers_E_Pa;nu=cfg.other_layers_nu;
 if ismember(k,[1,5]),p.set('youngsmodulus','206[GPa]');p.set('poissonsratio','0.3');
 else
  if k==4,E=EE;nu=nuE;end
  p.set('youngsmodulus',sprintf('%.17g[Pa]',E));p.set('poissonsratio',sprintf('%.17g',nu));rho=cfg.other_layers_density_kg_m3;if k==4,rho=cfg.rho_e_kg_m3;end;p.set('density',sprintf('%.17g[kg/m^3]',rho));
 end
 p.set('thermalexpansioncoefficient','0[1/K]');
 if k==4,p.set('heatcapacity',sprintf('%.17g[J/(kg*K)]',cfg.Cp_e_J_kg_K));p.set('thermalconductivity',sprintf('%.17g[W/(m*K)]',cfg.k_e_W_m_K));p.set('thermalexpansioncoefficient','alpha_eff');end
end
assert(hi(2)==lo(3)&&hi(3)==lo(4)&&hi(1)~=lo(2)&&hi(4)~=lo(5));
setp(m,'R_disk',R,'m');setp(m,'H',H,'m');setp(m,'Le',hh(4),'m');setp(m,'p0',cfg.p0_Pa,'Pa');setp(m,'k_frame',cfg.k_frame_Pa_m,'Pa/m');setp(m,'k_wall',cfg.k_wall_Pa_m,'Pa/m');setp(m,'k_contact',cfg.k_contact_Pa_m,'Pa/m');setp(m,'alpha_eff',cfg.alpha_eff_per_K,'1/K');setp(m,'T0',cfg.T0_K,'K');setp(m,'rho_e',cfg.rho_e_kg_m3,'kg/m^3');setp(m,'Cp_e',cfg.Cp_e_J_kg_K,'J/(kg*K)');setp(m,'Pcycle',cfg.period_s,'s');
m.param.set('eps_free_max',sprintf('%.17g',cfg.eps_free_target));m.param.set('q0','eps_free_max/alpha_eff*rho_e*Cp_e*Le*pi/Pcycle');
m.param.set('drive_on','0');m.param.set('qscale','1');m.param.set('frame_on','0');m.param.set('w_pre','0[m]');m.param.set('preload_mode','1');
c.cpl.create('aveTop','Average');c.cpl('aveTop').selection.geom('geom1',1);c.cpl('aveTop').selection.set(hi(5));c.cpl('aveTop').set('axisym',true);
for k=1:5
 for face=1:2
  ta=sprintf('aveW%d_%d',k,face);c.cpl.create(ta,'Average');c.cpl(ta).selection.geom('geom1',1);b=lo(k);if face==2,b=hi(k);end;c.cpl(ta).selection.set(b);c.cpl(ta).set('axisym',true);
 end
 for pp={{'maxL','Maximum'},{'minL','Minimum'}}
  p=pp{1};ta=sprintf('%s%d',p{1},k);c.cpl.create(ta,p{2});c.cpl(ta).selection.geom('geom1',2);c.cpl(ta).selection.set(dom(k));
 end
end
for pp={{'maxEl','Maximum'},{'minEl','Minimum'}}
 p=pp{1};c.cpl.create(p{1},p{2});c.cpl(p{1}).selection.geom('geom1',2);c.cpl(p{1}).selection.set(dom(4));
end
v=c.variable.create('vars');v.set('p_top','p0+frame_on*k_frame*(aveTop(w)-w_pre)');
v.set('eps_free','if(preload_mode>0.5,0,alpha_eff*(T-T0))');v.set('lambda_th','1+eps_free');v.set('free_volume_ratio','lambda_th^3');
h=c.physics.create('ht','HeatTransfer','geom1');h.selection.set(dom(4));h.feature('init1').set('Tinit','T0');h.create('flux','HeatFluxBoundary',1);h.feature('flux').selection.set(lo(4));h.feature('flux').set('q0','if(isdefined(t),drive_on*qscale*q0*sin(2*pi*t/Pcycle),0[W/m^2])');
h.create('preAnchor','TemperatureBoundary',1);h.feature('preAnchor').selection.set(hi(4));h.feature('preAnchor').set('T0','T0');h.feature('preAnchor').active(false);
if strcmp(name,'TBBA')
 configure_sc_external_thermal(m,r,s,dom(4),'electrode',2);m.param.set('sc_static','1');
 v.set('binder_mechanical_strain_bound','scmat.state.hist98');v.set('binder_plastic_alpha','scmat.state.hist32');
else
 apply_pib_electrode_macro_material(m,'c','solid','electrode',dom(4),2,pib);
 th=s.feature('electrode').create('thermal','ThermalExpansion',2);
 th.set('alpha_mat','userdef');th.set('alpha','alpha_eff');th.set('minput_strainreferencetemperature_src','userdef');th.set('minput_strainreferencetemperature','T0');th.set('minput_temperature_src','userdef');th.set('minput_temperature','if(preload_mode>0.5,T0,T)');
 add_macro_material_screen(m,dom(4));
end
s.create('bottom','Roller',1);s.feature('bottom').selection.set(lo(1));
s.create('topload','BoundaryLoad',1);s.feature('topload').selection.set(hi(5));s.feature('topload').set('forceType','ForceArea');s.feature('topload').set('forceReferenceArea',{'0';'0';'-p_top'});
s.create('wall','BoundaryLoad',1);s.feature('wall').selection.set(outer);s.feature('wall').set('forceType','ForceArea');s.feature('wall').set('forceReferenceArea',{'-k_wall*max(u,0[m])';'0';'0'});
% Same reference-model axial compression-only penalty-contact approximation.
for q=1:2
 lower=1;upper=2;if q==2,lower=4;upper=5;end
 ta=sprintf('p%d',q);pa=c.pair.create(ta,'Identity','geom1');pa.source.set(hi(lower));pa.destination.set(lo(upper));sd=char(pa.opName(true));ds=char(pa.opName(false));
 for which=1:2
  vt=sprintf('p%dside%d',q,which);cv=c.variable.create(vt);cv.selection.geom('geom1',1);
  if which==1,b=hi(lower);expr=sprintf('k_contact*max(w-%s(w),0[m])',ds);else,b=lo(upper);expr=sprintf('k_contact*max(%s(w)-w,0[m])',sd);end
  cv.selection.set(b);cv.set(sprintf('pc%d',q),expr);
  lt=sprintf('contact%d_%d',q,which);s.create(lt,'BoundaryLoad',1);s.feature(lt).selection.set(b);s.feature(lt).set('forceType','FollowerPressure');s.feature(lt).set('pressure',sprintf('pc%d',q));
 end
end
s.feature('dcont1').set('pairDisconnect',true);
for k=1:5
 ta=sprintf('initial%d',k);s.create(ta,'init',2);s.feature(ta).selection.set(dom(k));iv=cell(s.feature(ta).getStringArray('u'));iv=cellfun(@char,iv,'UniformOutput',false);for j=1:numel(iv),iv{j}='0';end
 offset=0;if k>=2,offset=1e-8;end;if k==5,offset=2e-8;end;iv{end}=sprintf('-20[um]*z/(%.17g[m])-%.17g[m]',H,offset);s.feature(ta).set('u',iv);
end
me=c.mesh.create('mesh1');me.create('map1','Map');me.feature('map1').selection.geom('geom1',2);me.feature('map1').selection.set(dom);
me.feature('map1').create('dr','Distribution');me.feature('map1').feature('dr').selection.geom('geom1',1);me.feature('map1').feature('dr').selection.set(unique([lo,hi]));me.feature('map1').feature('dr').set('numelem',cfg.mesh_radial);
for k=1:5
 ta=sprintf('dz%d',k);me.feature('map1').create(ta,'Distribution');me.feature('map1').feature(ta).selection.geom('geom1',1);me.feature('map1').feature(ta).selection.set(vert{k});me.feature('map1').feature(ta).set('numelem',cfg.mesh_layers(k));
end
me.run;
m.study.create('pre');q=m.study('pre').create('stat','Stationary');q.set('geometricNonlinearity',true);q.activate('ht',false);
m.study('pre').createAutoSequences('all');m.sol('sol1').feature('s1').set('stol','1e-9');
if any(strcmp(cell(m.sol('sol1').feature('s1').feature.tags),'fc1')),m.sol('sol1').feature('s1').feature('fc1').set('maxiter',70);end
G=struct('R',R,'H',H,'h',hh,'zedge',zz,'domains',dom,'low',lo,'high',hi,'outer',outer,'layer_names_bottom_to_top',{cfg.layer_names_bottom_to_top},'electrode_feature_type',char(s.feature('electrode').getType),'steel_contact_pairs',{{'p1','p2'}},'mesh_radial',cfg.mesh_radial,'mesh_layers',cfg.mesh_layers);
apply_reference_contact_forces(m);
end
function x=one(x),assert(numel(x)==1,'Geometric selection not unique');end
function setp(m,n,x,u),m.param.set(n,sprintf('%.17g[%s]',x,u));end
