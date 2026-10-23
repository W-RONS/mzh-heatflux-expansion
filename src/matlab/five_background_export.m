function B=five_background_export(m,G,name,r)
B=struct('name',name,'stress_basis','Cauchy tensor in fixed cylindrical r/phi/z basis','reference','stationary 10 MPa preload; state time zero','expressions',{{'R','Z','solid.sr','solid.sphi','solid.sz','solid.srz','u','w','solid.J'}});
rows=[];B.layers=cell(1,5);
for j=1:5
 d=mpheval(m,B.expressions,'dataset','dset1','solnum','end','selection',G.domains(j),'edim',2,'pattern','gauss','refine',1,'smooth','none');B.layers{j}=d;
 n=numel(d.d1);vm=sqrt(.5*((d.d3-d.d4).^2+(d.d4-d.d5).^2+(d.d5-d.d3).^2)+3*d.d6.^2);
 rows=[rows;d.d1(:),d.d2(:),repmat(j,n,1),d.d3(:),d.d4(:),d.d5(:),d.d6(:),vm(:),d.d7(:),d.d8(:),d.d9(:)];
end
assert(all(isfinite(rows),'all'));B.metrics=five_preload_metrics(m,G,name);B.geometry=G;
writetable(array2table(rows,'VariableNames',{'reference_r_m','reference_z_m','layer','sigma_rr_pre_Pa','sigma_phi_pre_Pa','sigma_zz_pre_Pa','sigma_rz_pre_Pa','mises_pre_Pa','u_pre_m','w_pre_m','J_pre'}),fullfile(r,'data',[name '_preload_background.csv']));
tablelayers=table((1:5)',G.h(:),B.metrics.layer_thickness_change_m(:),G.h(:)+B.metrics.layer_thickness_change_m(:),B.metrics.layer_mean_sigma_z_Pa(:),B.metrics.layer_max_mises_Pa(:),...
 'VariableNames',{'layer_bottom_to_top','initial_thickness_m','preload_thickness_change_m','preloaded_thickness_m','mean_sigma_z_Pa','max_mises_Pa'});
writetable(tablelayers,fullfile(r,'data',[name '_preload_layers.csv']));save(fullfile(r,'data',[name '_preload_background.mat']),'B','-v7.3');
end
