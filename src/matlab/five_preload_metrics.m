function x=five_preload_metrics(m,G,name)
ds='dset1';x=struct;
x.pressure_Pa=v(m,'c.p_top',ds);x.frame_on=double(m.param.evaluate('frame_on'));x.preload_mode=double(m.param.evaluate('preload_mode'));
x.drive_on=double(m.param.evaluate('drive_on'));x.mean_top_w_m=v(m,'c.aveTop(w)',ds);
x.layer_mean_w_m=zeros(5,2);x.layer_mean_sigma_z_Pa=zeros(1,5);x.layer_min_J=zeros(1,5);x.layer_max_mises_Pa=zeros(1,5);
for j=1:5
 for face=1:2,x.layer_mean_w_m(j,face)=v(m,sprintf('c.aveW%d_%d(w)',j,face),ds);end
 x.layer_min_J(j)=v(m,sprintf('c.minL%d(solid.J)',j),ds);x.layer_max_mises_Pa(j)=v(m,sprintf('c.maxL%d(solid.mises)',j),ds);
 % Integration used only for reporting mean stress.
 a=double(mphint2(m,'1','surface','selection',G.domains(j),'dataset',ds,'intvolume','on'));
 x.layer_mean_sigma_z_Pa(j)=double(mphint2(m,'solid.sz','surface','selection',G.domains(j),'dataset',ds,'intvolume','on'))/a;
end
x.layer_thickness_change_m=x.layer_mean_w_m(:,2)-x.layer_mean_w_m(:,1);
x.full_stack_change_m=x.layer_mean_w_m(5,2)-x.layer_mean_w_m(1,1);
x.battery_span_change_m=x.layer_mean_w_m(4,2)-x.layer_mean_w_m(2,1);
x.contact_gap_sum_change_m=x.full_stack_change_m-sum(x.layer_thickness_change_m);
x.mean_contact_closure_m=[x.layer_mean_w_m(1,2)-x.layer_mean_w_m(2,1),x.layer_mean_w_m(4,2)-x.layer_mean_w_m(5,1)];
x.contact_thickness_identity_error_m=abs(x.contact_gap_sum_change_m+sum(x.mean_contact_closure_m));
x.applied_reference_force_N=x.pressure_Pa*pi*G.R^2;
x.bottom_reaction_N=double(mphint2(m,'reacf(w)','line','selection',G.low(1),'dataset',ds,'method','summation','intsurface','on'));
x.reaction_balance_relative_error=abs(abs(x.bottom_reaction_N)-x.applied_reference_force_N)/max(x.applied_reference_force_N,1);
bs=[G.high(1),G.low(2),G.high(4),G.low(5)];pr={'pc1','pc1','pc2','pc2'};x.contact_pressure_integrals_N=zeros(1,4);
for j=1:4,x.contact_pressure_integrals_N(j)=double(mphint2(m,pr{j},'line','selection',bs(j),'dataset',ds,'intsurface','on'));end
x.contact_pressure_integral_relative_error=max(abs(x.contact_pressure_integrals_N-x.applied_reference_force_N))/max(x.applied_reference_force_N,1);
x.max_free_linear_strain=v(m,'c.maxEl(abs(eps_free))',ds);
if strcmp(name,'TBBA')
 x.binder_strain_bound=v(m,'c.maxEl(scmat.state.hist98)',ds);x.plastic_alpha=v(m,'c.maxEl(scmat.state.hist32)',ds);
 x.state_time_max_s=v(m,'c.maxEl(scmat.state.hist97)',ds);x.state_time_min_s=v(m,'c.minEl(scmat.state.hist97)',ds);
else
 x.binder_strain_bound=NaN;x.plastic_alpha=0;x.elastic_scope=v(m,'c.maxEl(pib_log_mech)',ds);x.elastic_outside=v(m,'c.maxEl(pib_outside)',ds);
end
try,x.max_temperature_deviation_K=v(m,'c.maxEl(abs(T-T0))',ds);x.temperature_from_inactive_heat_initial_values_verified=true;
catch ME,x.temperature_from_inactive_heat_initial_values_verified=false;x.temperature_evaluation_note=ME.message;end
x.numerical_force_screen=x.reaction_balance_relative_error<1e-5&&x.contact_pressure_integral_relative_error<1e-3;
end
function a=v(m,e,ds),a=double(mphglobal(m,e,'dataset',ds));a=a(end);end
