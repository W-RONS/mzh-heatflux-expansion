function run_cycle_with_reports(m,sol,r,id,name,endTime,synthetic)
if nargin<6,endTime=3600;end;if nargin<7,synthetic=false;end
active=[true,true];events=0;
m.sol(sol).feature('t1').feature('monStop').set('stopcondwarn',true);
m.sol(sol).feature('t1').feature('monStop').set('storestopcondsol','stepbefore_stepafter');
m.sol(sol).runAll;
while true
 tt=double(mphglobal(m,'t','dataset','dsCycle'));
 if tt(end)>=endTime-1e-9,break;end
 msg=solver_diagnostic_message(m,sol);fired=false(1,2);
 if active(1)&&(contains(msg,'MON_VOLUME_11')||contains(msg,'MON_PREFLIGHT_STOP')),fired(1)=true;end
 if active(2)&&contains(msg,'MON_TINY_STEP'),fired(2)=true;end
 if ~any(fired),error('Unexpected incomplete transient at %.9g s; native warning: %s',tt(end),msg);end
 events=events+1;assert(events<=2);
 stage=sprintf('native_warning_%02d',events);rec=write_monitor_diagnostics(m,r,id,name,stage,msg,synthetic);
 if synthetic,dir=fullfile(r,'models','pilot');else,dir=fullfile(r,'models','alerts');end
 mphsave(m,fullfile(dir,[id '_' stage '_CHECKPOINT.mph']));
 rec.fired_conditions=fired;rec.action='Report saved, current state retained, fired warning disabled, continue same solver sequence';
 if synthetic,out=fullfile(r,'data','pilot');else,out=fullfile(r,'data','alerts');end
 write_snapshot_json(fullfile(out,[id '_' stage '_action.json']),rec);
 for j=find(fired),m.sol(sol).feature('t1').feature('monStop').setIndex('stopcondActive','off',j-1);active(j)=false;end
 fprintf('AUTO_WARNING_REPORTED %s native_last_saved_t=%.9g fired=%s; continuing same solver\n',id,tt(end),mat2str(fired));
 m.sol(sol).continueRun;
end
rec=write_monitor_diagnostics(m,r,id,name,'cycle_complete',solver_diagnostic_message(m,sol),synthetic);
assert(rec.all_values_finite&&rec.all_saved_Jm_positive);
if ~synthetic&&strcmp(name,'PIB')&&rec.maximum_local_mechanical_volume_reduction>=.11
 write_snapshot_json(fullfile(r,'data','alerts',[id '_PIB_11_PERCENT_WARNING.json']),rec);
end
end
