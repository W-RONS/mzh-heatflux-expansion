function rec=extract_five_cycle(m,name,r)
load(fullfile(r,'data',[name '_preload_background.mat']),'B');G=B.geometry;base=B.metrics;ds='dsCycle';
t=g(m,'t',ds);nt=numel(t);assert(t(1)==0&&abs(t(end)-3600)<1e-6);
wm=zeros(nt,5,2);J=zeros(nt,5);
for j=1:5
 for face=1:2,wm(:,j,face)=g(m,sprintf('c.aveW%d_%d(w)',j,face),ds);end
 J(:,j)=g(m,sprintf('c.minL%d(solid.J)',j),ds);
end
dh=(wm(:,:,2)-wm(:,:,1))-base.layer_thickness_change_m(:)';
full=wm(:,5,2)-wm(:,1,1)-base.full_stack_change_m;
battery=wm(:,4,2)-wm(:,2,1)-base.battery_span_change_m;
gap=full-sum(dh,2);pressure=g(m,'c.p_top',ds);Tmin=g(m,'c.minEl(T)',ds);Tmax=g(m,'c.maxEl(T)',ds);
freev=g(m,'c.maxEl((1+eps_free)^3-1)',ds);Jmin=min(J,[],2);
if true % Both snapshot materials use the verified external SC interface.
 scope=g(m,'c.maxEl(scmat.state.hist101)',ds);outside=false(size(scope));plastic=g(m,'c.maxEl(scmat.state.hist32)',ds);
else
 scope=g(m,'c.maxEl(pib_log_mech)',ds);outside=g(m,'c.maxEl(pib_outside)',ds)>0;plastic=zeros(nt,1);
end
pk=zeros(nt,5);D=cell(1,5);X=cell(1,5);VM=cell(1,5);coorderr=0;
for j=1:5
 d=mpheval(m,B.expressions,'dataset',ds,'solnum','all','edim',2,'selection',G.domains(j),'pattern','gauss','refine',1,'smooth','none');b=B.layers{j};
 for k=1:9,key=sprintf('d%d',k);if size(d.(key),1)==1,d.(key)=repmat(d.(key),nt,1);end;end
 coorderr=max([coorderr,max(abs(d.d1-b.d1(1,:)),[],'all'),max(abs(d.d2-b.d2(1,:)),[],'all')]);assert(coorderr<1e-12);
 x=zeros(nt,numel(b.d1),4);for k=1:4,key=sprintf('d%d',k+2);x(:,:,k)=d.(key)-b.(key)(1,:);end
 vm=sqrt(.5*((x(:,:,1)-x(:,:,2)).^2+(x(:,:,2)-x(:,:,3)).^2+(x(:,:,3)-x(:,:,1)).^2)+3*x(:,:,4).^2);
 assert(all(isfinite(vm),'all'));pk(:,j)=max(vm,[],2);D{j}=d;X{j}=x;VM{j}=vm;
end
batteryPeak=max(pk(:,2:4),[],2);allPeak=max(pk,[],2);[peak,kp]=max(batteryPeak);
rf=double(mphint2(m,'reacf(w)','line','selection',G.low(1),'dataset',ds,'method','summation','intsurface','on'));
forceerr=max(abs(abs(rf(:))-pressure*pi*G.R^2)./max(abs(pressure*pi*G.R^2),1));
contacterr=0;bs=[G.high(1),G.low(2),G.high(4),G.low(5)];expr={'pc1','pc1','pc2','pc2'};
ci=zeros(nt,4);for j=1:4
 cc=double(mphint2(m,expr{j},'line','selection',bs(j),'dataset',ds,'intsurface','on'));ci(:,j)=cc(:);
end
contacterr=max(abs(ci(:,1)-ci(:,2))./max(abs(ci(:,1)),1));contacterr=max(contacterr,max(abs(ci(:,3)-ci(:,4))./max(abs(ci(:,3)),1)));
curve=table(t,full,battery,gap,dh(:,1),dh(:,2),dh(:,3),dh(:,4),dh(:,5),pressure,pressure-base.pressure_Pa,Tmin,Tmax,freev,batteryPeak,allPeak,pk(:,1),pk(:,2),pk(:,3),pk(:,4),pk(:,5),Jmin,scope,plastic,outside,...
 'VariableNames',{'time_s','full_delta_thickness_m','battery_delta_thickness_m','contact_gap_delta_m','lower_steel_delta_m','reference_electrode_delta_m','electrolyte_delta_m','composite_electrode_delta_m','upper_steel_delta_m','pressure_Pa','pressure_increment_Pa','T_min_K','T_max_K','max_free_volume_growth','battery_max_incremental_mises_Pa','all_layers_max_incremental_mises_Pa','lower_steel_max_incremental_mises_Pa','reference_max_incremental_mises_Pa','electrolyte_max_incremental_mises_Pa','composite_max_incremental_mises_Pa','upper_steel_max_incremental_mises_Pa','min_J','mechanical_scope','plastic_alpha','outside_material_envelope'});
writetable(curve,fullfile(r,'data',[name '_cycle_curves.csv']));
rows=[];
for j=1:5
 b=B.layers{j};d=D{j};x=X{j};vm=VM{j};n=numel(b.d1);
 rows=[rows;b.d1(1,:)',b.d2(1,:)',repmat(j,n,1),x(kp,:,1)',x(kp,:,2)',x(kp,:,3)',x(kp,:,4)',vm(kp,:)',d.d7(kp,:)',d.d8(kp,:)',d.d9(kp,:)'];
end
writetable(array2table(rows,'VariableNames',{'reference_r_m','reference_z_m','layer','delta_rr_Pa','delta_phi_Pa','delta_zz_Pa','delta_rz_Pa','incremental_mises_Pa','u_m','w_m','J'}),fullfile(r,'data',[name '_peak_incremental_stress.csv']));
rec=struct('actual_COMSOL_cycle_complete',true,'period_s',t(end),'n_saved_times',nt,'peak_sampled_time_s',t(kp),'peak_battery_incremental_mises_Pa',peak,'peak_all_layers_incremental_mises_Pa',max(allPeak),...
 'max_full_thickness_increment_m',max(full),'max_battery_thickness_increment_m',max(battery),'end_full_thickness_increment_m',full(end),'min_J',min(J,[],'all'),...
 'max_free_volume_growth',max(freev),'max_pressure_Pa',max(pressure),'min_pressure_Pa',min(pressure),'force_balance_relative_error',forceerr,'contact_pair_force_relative_error',contacterr,...
 'initial_incremental_mises_Pa',allPeak(1),'initial_thickness_increment_m',full(1),'material_point_mapping_max_error_m',coorderr,'outside_material_envelope',any(outside),...
 'mechanical_scope_max',max(scope),'max_plastic_alpha',max(plastic),'background_tensor_subtracted_before_mises',true,'peak_scope','battery three layers 2-4; fields include both steel poles at the same time','peak_time_resolution_s',30,...
 'physical_validation',false,'driven_mesh_convergence_checked',false,'time_step_convergence_checked',false);
rec.numerical_screen_pass=rec.min_J>0&&all(isfinite(table2array(curve)),'all')&&abs(full(1))<1e-10&&allPeak(1)<1e3&&forceerr<1e-3&&contacterr<1e-5;
rec.material_envelope_screen_pass=[];rec.material_envelope_check_applied=false;rec.strain_and_fit_error_policy='Report only; no 0.05 strain or 3 percent fit-error gate';rec.free_volume_target_check_pass=abs(max(freev)-.3)<.003;
end
function a=g(m,e,ds),a=double(mphglobal(m,e,'dataset',ds));a=a(:);end
