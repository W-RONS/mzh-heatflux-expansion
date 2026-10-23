function h=configure_sc_external_thermal(m,r,s,domain,tag,dim)
p=jsondecode(fileread(fullfile(r,'inputs','TBBA_updated_linear_SC_card.json')));lib=fullfile(r,'models','material','libtbba_sc_thermal.dylib');assert(isfile(lib),'Run build-library first');
mat=m.material.create('scmat','External');mat.set('socket','com.comsol.generalStressStrain');mat.set('filenamemacarm64',lib);mat.set('numberOfStates',{'98'});mat.set('stateName',{'hist'});mat.set('threadSafe','on');mat.set('callInit','on');mat.set('callCleanup','on');mat.set('errorMessage','on');mat.set('errorMessageSize','256');
mat.propertyGroup.create('comcomsolgeneralStressStrain','General stress-strain relation');mat.propertyGroup('comcomsolgeneralStressStrain').set('par',{'if(isdefined(t),t/1[s],0)';'sc_static';'c.lambda_th'});
h=s.create(tag,'ExternalStressStrainRelation',dim);h.selection.set(domain);h.set('material','scmat');h.set('geometricNonlinearity','totalLagranigan');h.set('equivalentElasticConstants','userDefined');h.set('Kequ',sprintf('%.17g[Pa]',p.K_infinity_Pa));h.set('Gequ',sprintf('%.17g[Pa]',p.G_infinity_Pa));m.param.set('sc_static','0');
end
