function h=apply_pib_electrode_macro_material(m,comp,solid,tag,domains,dim,card)
% Isotropic finite-strain elastic mechanical energy; expansion belongs in a separate subfeature.
% User-defined Ws must use native elastic invariants so COMSOL differentiates them correctly.
s=m.component(comp).physics(solid);
if any(strcmp(cell(s.feature.tags),tag)),s.feature.remove(tag);end
h=s.create(tag,'HyperelasticModel',dim);h.selection.set(domains);
h.set('MaterialModel','userDefined');h.set('Compressibility_UserDef','Compressible');
h.set('Ws',card.COMSOL_Ws);h.set('Eequ',sprintf('%.17g[Pa]',card.E_Pa));h.set('Gequ',sprintf('%.17g[Pa]',card.G_Pa));
end
