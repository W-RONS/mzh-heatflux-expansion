function verify_monitor_preflight(r)
import com.comsol.model.util.*
id='TBBA_C001';file=fullfile(r,'models','cycle',[id '_ONE_CYCLE_READY.mph']);m=mphload(file,'MonitorPilot');m.hist.disable;
sol=char(m.result.dataset('dsCycle').getString('solution'));ts=m.sol(sol).feature('t1');
m.study('oneCycle').feature('time').set('tlist','range(0,0.5,10)');ts.set('tlist','range(0,0.5,10)');ts.set('maxstepbdf','.5');
s=ts.feature('monStop');s.set('stopcondarr',{'t>=5[s]';'0'});s.set('stopcondActive',{'on';'off'});s.set('stopconddesc',{'MON_PREFLIGHT_STOP: synthetic time trigger, not a compression warning';'disabled'});
s.set('stopcondwarn',true);
fprintf('STOP_OUTPUT_ALLOWED\n');disp(cell(s.getAllowedPropertyValues('storestopcondsol')));
fprintf('MONITOR_STOP_PROPERTIES\n');disp(cell(s.properties));
run_cycle_with_reports(m,sol,r,id,'TBBA',10,true);
t=double(mphglobal(m,'t','dataset','dsCycle'));p=double(mphglobal(m,'c.p_top','dataset','dsCycle'));h=double(mphglobal(m,'c.maxEl(scmat.state.hist97)','dataset','dsCycle'));
assert(t(1)==0&&abs(t(end)-10)<1e-12&&max(abs(t-h))<1e-7);
mphsave(m,fullfile(r,'models','pilot','MONITOR_STOP_CONTINUE_10S.mph'));ModelUtil.remove('MonitorPilot');
q=mphload(file,'MonitorControl');sol=char(q.result.dataset('dsCycle').getString('solution'));ts=q.sol(sol).feature('t1');q.study('oneCycle').feature('time').set('tlist','range(0,0.5,10)');ts.set('tlist','range(0,0.5,10)');ts.set('maxstepbdf','.5');ts.feature('monStop').set('stopcondActive',{'off';'off'});q.sol(sol).runAll;
pc=double(mphglobal(q,'c.p_top','dataset','dsCycle'));tc=double(mphglobal(q,'t','dataset','dsCycle'));
pe=max(abs(p(:)-pc(:)))/max(max(abs(pc)),1);assert(numel(t)==numel(tc)&&max(abs(t(:)-tc(:)))<1e-12&&pe<1e-5);
ModelUtil.remove('MonitorControl');
rec=struct('pass',true,'native_stop_trigger_and_same_solver_continue_tested',true,'synthetic_trigger_is_not_material_warning',true,'all_states_absolute_time_preserved',true,'relative_pressure_difference_to_uninterrupted_control',pe,'physical_validation',false);
write_snapshot_json(fullfile(r,'data','monitor_preflight.json'),rec);fprintf('MONITOR_STOP_REPORT_CONTINUE_PREFLIGHT_PASS %.6g\n',pe);
end
