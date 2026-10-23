function apply_reference_contact_forces(m)
% Axial reference-configuration penalty potential:
% Pi_c=0.5*k*max(w_lower-w_upper,0)^2 integrated over reference area.
% Its variations give exactly equal-and-opposite axial tractions.
% This retains the original axial/normal-small-slope contact approximation,
% not a new claim of geometrically exact finite-sliding surface contact.
s=m.component('c').physics('solid');
for q=1:2
 pa=m.component('c').pair(sprintf('p%d',q));pa.srcFrame('material');pa.dstFrame('material');pa.elementwise('require');
end
for q=1:2
 for side=1:2
  f=s.feature(sprintf('contact%d_%d',q,side));f.set('forceType','ForceArea');
  sign='-';if side==2,sign='';end
  f.set('forceReferenceArea',{'0';'0';sprintf('%spc%d',sign,q)});
 end
end
end
