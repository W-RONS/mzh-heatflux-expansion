function add_macro_material_screen(m,domains)
% Elastic-principal-log-stretch check from native elastic C invariants.
% Clamps below only guard roundoff in eigenvalue evaluation; they never alter the solved constitutive response.
c=m.component('c');v=c.variable.create('pibScreen');v.selection.geom('geom1',2);v.selection.set(domains);
v.set('pib_cq','solid.I1Cel/3');v.set('pib_cs','sqrt(max(solid.I1Cel^2/9-solid.I2Cel/3,0))');
v.set('pib_ctheta','acos(min(1,max(-1,(solid.I3Cel-pib_cq*solid.I2Cel+2*pib_cq^3)/(2*max(pib_cs,1e-12)^3))))/3');
v.set('pib_cmax','pib_cq+2*pib_cs*cos(pib_ctheta)');v.set('pib_cmin','pib_cq+2*pib_cs*cos(pib_ctheta+2*pi/3)');
v.set('pib_log_mech','max(abs(log(max(pib_cmax,1e-20))),abs(log(max(pib_cmin,1e-20))))/2');
v.set('pib_outside','if(pib_log_mech>0.05||solid.Jel<0.94||solid.Jel>1.16,1,0)');
end
