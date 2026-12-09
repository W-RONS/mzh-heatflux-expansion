function h=first_reference_thickness(r,name,B1)
receipt=fullfile(r,'data','cycle',[name '_C001_cycle_receipt.json']);
if isfile(receipt),q=jsondecode(fileread(receipt));h=q.preloaded_projected_electrode_thickness_m;return;end
import com.comsol.model.util.*
G=B1.geometry;m=mphload(fullfile(r,'models','preload',[name '_C001_500kPa_STATE0.mph']),'FirstThickness');w=zeros(1,2);
for f=1:2,bd=G.low(4);if f==2,bd=G.high(4);end;[num,den]=mphint2(m,{'2*pi*R*w','2*pi*R'},'line','selection',bd,'dataset','dset1','intsurface','off');w(f)=double(num)/double(den);end
h=G.h(4)+w(2)-w(1);ModelUtil.remove('FirstThickness');
end
