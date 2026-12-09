function configure_cycle_monitor(m,sol,name)
if ~strcmp(name,'oneCycle'),return;end
ts=m.sol(sol).feature('t1');s=ts.create('monStop','StopCondition');
s.set('stopcondarr',{'(mon_volume_enabled>0.5)&&(c.minEl(c.mechanical_J_diagnostic)<=mon_warn_J)';'(t>10[s])&&(timestep<1e-6[s])'});
s.set('stopcondActive',{'on';'on'});s.set('stopcondterminateon',{'true';'true'});
s.set('stopcondwarn',true);
s.set('storestopcondsol','stepbefore_stepafter');
s.set('stopconddesc',{'MON_VOLUME_11: PIB local mechanical volume reduction reached 11 percent';'MON_TINY_STEP: internal time step below 1e-6 s after t=10 s'});
end
