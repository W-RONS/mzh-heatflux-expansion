function rebase_length_fields()
r=getenv('MZH_RELEASE_RUN');assert(isfolder(r));p=fullfile(r,'postprocess','first_preload');cfg=jsondecode(fileread(fullfile(r,'inputs','batch.json')));allrec=cell(0,1);
for mat=reshape(cfg.materials,1,[])
 name=mat{1};if ~isfile(fullfile(r,'data',[name '_C001_preload_background.mat'])),continue;end;q=load(fullfile(r,'data',[name '_C001_preload_background.mat']),'B');B1=q.B;firstH=first_reference_thickness(r,name,B1);
 for n=cfg.cycles(:)'
  id=sprintf('%s_C%03d',name,n);if ~isfile(fullfile(r,'postprocess','first_preload','data','cycle',[id '_cycle_receipt.json'])),continue;end;q=load(fullfile(r,'data',[id '_preload_background.mat']),'B');B=q.B;source=readtable(fullfile(r,'data','cycle',[id '_cycle_curves.csv']));curvefile=fullfile(p,'data','cycle',[id '_cycle_curves.csv']);curve=readtable(curvefile);recfile=fullfile(p,'data','cycle',[id '_cycle_receipt.json']);rec=jsondecode(fileread(recfile));own=jsondecode(fileread(fullfile(r,'data','cycle',[id '_cycle_receipt.json'])));
  offsets=B.geometry.h(:)+B.metrics.layer_thickness_change_m(:)-B1.geometry.h(:)-B1.metrics.layer_thickness_change_m(:);keys={'lower_steel_delta_m','reference_electrode_delta_m','electrolyte_delta_m','composite_electrode_delta_m','upper_steel_delta_m'};
  for j=1:5,curve.(keys{j})=source.(keys{j})+offsets(j);end
  fullOffset=B.geometry.H+B.metrics.full_stack_change_m-B1.geometry.H-B1.metrics.full_stack_change_m;batteryOffset=sum(B.geometry.h(2:4))+B.metrics.battery_span_change_m-sum(B1.geometry.h(2:4))-B1.metrics.battery_span_change_m;
  curve.own_preload_full_delta_thickness_m=source.full_delta_thickness_m;curve.full_delta_thickness_m=source.full_delta_thickness_m+fullOffset;curve.battery_delta_thickness_m=source.battery_delta_thickness_m+batteryOffset;curve.contact_gap_delta_m=source.contact_gap_delta_m+fullOffset-sum(offsets);
  hOffset=own.preloaded_projected_electrode_thickness_m-firstH;curve.material_projected_area_delta_h_m=source.material_projected_area_delta_h_m+hOffset;curve.own_preload_projected_delta_h_m=source.material_projected_area_delta_h_m;curve.first_preload_thickness_offset_m=repmat(hOffset,height(curve),1);curve.pressure_increment_Pa=source.pressure_Pa-B1.metrics.pressure_Pa;
  assert(max(abs(curve.full_delta_thickness_m-(curve.lower_steel_delta_m+curve.reference_electrode_delta_m+curve.electrolyte_delta_m+curve.composite_electrode_delta_m+curve.upper_steel_delta_m+curve.contact_gap_delta_m)))<1e-12);
  rec.initial_thickness_increment_m=fullOffset;rec.max_full_thickness_increment_m=max(curve.full_delta_thickness_m);rec.max_battery_thickness_increment_m=max(curve.battery_delta_thickness_m);rec.end_full_thickness_increment_m=curve.full_delta_thickness_m(end);rec.maximum_pressure_increment_change_Pa=max(abs(curve.pressure_increment_Pa-source.pressure_increment_Pa));rec.absolute_pressure_changed=false;rec.physics_changed=false;
  if isfield(rec,'first_circle_unmodified_error_Pa'),rec=rmfield(rec,'first_circle_unmodified_error_Pa');end
  if n==1,rec.first_case_stress_invariance_error_Pa=max(abs(curve.battery_max_incremental_mises_Pa-source.battery_max_incremental_mises_Pa));assert(rec.first_case_stress_invariance_error_Pa<1e-3&&max(abs(curve.material_projected_area_delta_h_m-source.material_projected_area_delta_h_m))<1e-12);end
  rec.first_preload_thickness_offset_m=hOffset;rec.max_projected_electrode_increment_m=max(curve.material_projected_area_delta_h_m);rec.end_projected_electrode_increment_m=curve.material_projected_area_delta_h_m(end);writetable(curve,curvefile);write_snapshot_json(recfile,rec);allrec{end+1}=rec;
 end
end
write_snapshot_json(fullfile(p,'data','rebase_receipts.json'),allrec);
end
