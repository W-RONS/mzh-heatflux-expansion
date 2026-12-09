function rec=write_monitor_diagnostics(m,r,id,name,stage,msg,synthetic)
if nargin<7,synthetic=false;end
q=load(fullfile(r,'data',[id '_preload_background.mat']),'B');G=q.B.geometry;ds='dsCycle';
t=double(mphglobal(m,'t','dataset',ds));t=t(:);
jm=double(mphglobal(m,'c.minEl(c.mechanical_J_diagnostic)','dataset',ds));jm=jm(:);
[num,den,act,free]=mphint2(m,{'2*pi*R*mechanical_J_diagnostic','2*pi*R','2*pi*R*solid.J','2*pi*R*lambda_th^3'},'surface','selection',G.domains(4),'dataset',ds,'intvolume','off','intsurface','off');
den=double(den(:));num=double(num(:));act=double(act(:));free=double(free(:));vref=pi*G.R^2*G.h(4);assert(max(abs(den-vref))<vref*1e-6);
meanjm=num./den;wholejm=act./free;d=mpheval(m,{'R','Z','mechanical_J_diagnostic','solid.J','lambda_th','scmat.state.hist1','scmat.state.hist2','scmat.state.hist3','scmat.state.hist4','scmat.state.hist5','scmat.state.hist6'},'dataset',ds,'solnum','all','selection',G.domains(4),'edim',2,'pattern','gauss','refine',1,'smooth','none');
nt=numel(t);np=size(d.d3,2);stateerr=0;rr=zeros(nt,1);zz=rr;gaussmin=rr;
for it=1:nt
 [gaussmin(it),ip]=min(d.d3(it,:));rr(it)=d.d1(1,ip);zz(it)=d.d2(1,ip);
 for j=1:6,key=sprintf('d%d',j+5);ee(:,j)=d.(key)(it,:)';end %#ok<AGROW>
 if strcmp(name,'TBBA'),ee(:,4:6)=ee(:,4:6)/sqrt(2);end
 a=1+2*ee(:,1);b=1+2*ee(:,2);c=1+2*ee(:,3);x=2*ee(:,4);y=2*ee(:,5);z=2*ee(:,6);
 determinant=a.*b.*c+2*x.*y.*z-a.*x.^2-b.*y.^2-c.*z.^2;
 assert(all(determinant>0));stateerr=max(stateerr,max(abs(sqrt(determinant)-d.d3(it,:)')));
end
tab=table(t,jm,1-jm,gaussmin,rr,zz,meanjm,1-meanjm,wholejm,1-wholejm,act,free,...
 'VariableNames',{'time_s','minimum_local_mechanical_J','maximum_local_mechanical_volume_reduction','gauss_minimum_mechanical_J','gauss_minimum_r_m','gauss_minimum_z_m','reference_volume_mean_mechanical_J','reference_volume_mean_mechanical_reduction','whole_layer_actual_to_free_volume_ratio','whole_layer_mechanical_volume_reduction','actual_layer_volume_m3','free_layer_volume_m3'});
if synthetic,out=fullfile(r,'data','pilot');else,out=fullfile(r,'data','alerts');end
if ~isfolder(out),mkdir(out);end
writetable(tab,fullfile(out,[id '_volume_curves.csv']));
[localMax,ix]=max(1-jm);
rec=struct('case',id,'material',name,'stage',stage,'synthetic_preflight_test',synthetic,'solver_warning_message',msg,...
 'last_saved_time_s',t(end),'maximum_local_mechanical_volume_reduction',localMax,'maximum_compression_saved_time_s',t(ix),...
 'maximum_whole_layer_mechanical_volume_reduction',max(1-wholejm),'maximum_reference_volume_mean_reduction',max(1-meanjm),...
 'local_threshold',0.11,'local_threshold_seen_in_saved_outputs',localMax>=.11,...
 'last_available_state_may_precede_native_stop_crossing',~strcmp(stage,'cycle_complete'),...
 'state_tensor_vs_total_over_thermal_J_max_difference',stateerr,'all_saved_Jm_positive',all(jm>0),...
 'all_values_finite',all(isfinite(table2array(tab)),'all'),'saved_times',nt,'gauss_points',np,...
 'SC_comparison_moduli_not_available_in_macro_surrogate',true,'physical_failure_declared',false);
write_snapshot_json(fullfile(out,[id '_' stage '_report.json']),rec);
if ~synthetic
 f=fopen(fullfile(r,'reports','automatic_warning_report.md'),'a','n','UTF-8');assert(f>0);cl=onCleanup(@() fclose(f)); %#ok<NASGU>
 fprintf(f,'\n## %s | %s\n\nLast available time %.9g s. Maximum local mechanical volume reduction %.6f%%. Maximum layer-average mechanical volume reduction %.6f%%.\n\n',id,stage,t(end),100*localMax,100*max(1-wholejm));
 if ~isempty(msg),fprintf(f,'Solver message: %s\n\n',msg);end
 fprintf(f,'The 11%% warning threshold is a diagnostic monitor. The last saved output can precede a warning triggered at an internal solver step.\n');
end
end
