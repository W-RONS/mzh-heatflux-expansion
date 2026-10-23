function [h,a]=sc_history_payload(p,s,dt,target,weights,plastic)
a=struct;ab=exp(-dt/p.binder.tau_s(1));hb=p.binder.tau_s(1)*(1-ab)/dt;galg=p.binder.G_infinity_Pa/1e9+p.binder.G_branch_Pa(1)/1e9*hb;aK=zeros(5,1);aD=zeros(5,1);histK=zeros(5,1);histD=zeros(5,6);EV=sum(s.E(1:3));ED=dev(s.E);
for ir=1:4
 q=p.phase_kernels(ir).AK;al=exp(-dt/q.tau_s);hl=q.tau_s*(1-al)/dt;aK(ir)=q.DC+q.branch*hl;histK(ir)=-q.branch*(1-al)*(EV-s.zK(ir));
 q=p.phase_kernels(ir).AG;al=exp(-dt/q.tau_s);hl=q.tau_s*(1-al)/dt;aD(ir)=q.DC+q.branch*hl;histD(ir,:)=-q.branch*(1-al)*(ED'-s.zD(ir,:));
end
f=p.phi(:);if f(5)>0,aK(5)=(1-sum(f(1:4).*aK(1:4)))/f(5);aD(5)=(1-sum(f(1:4).*aD(1:4)))/f(5);histK(5)=-sum(f(1:4).*histK(1:4))/f(5);histD(5,:)=-f(1:4)'*histD(1:4,:)/f(5);else,aK(5)=1;aD(5)=1;histK(5)=0;histD(5,:)=0;end;
Kr=p.K_Pa(:)/1e9;Gr=p.G_elastic_Pa(:)/1e9;Gr(3)=galg;srhist=2*Gr.*histD;srhist(3,:)=srhist(3,:)+(ab-1)*s.qref';
h=zeros(130,1);h(1)=dt;h(2)=s.alpha;h(3:8)=s.sb;h(9:14)=s.qb;h(15:20)=s.S;h(21)=s.P;h(22:27)=s.E;h(28:33)=target;h(34:39)=weights;h(40)=double(plastic);h(41:45)=aK;h(46:50)=histK;h(51:55)=aD;h(56:85)=reshape(histD',[],1);h(86:115)=reshape(srhist',[],1);h(116)=sum(f.*Kr.*aK);h(117)=sum(f.*Kr.*histK);h(118)=sum(f.*2.*Gr.*aD);h(119:124)=srhist'*f;a.aD=aD;a.histD=histD;a.ab=ab;a.hb=hb;
end
function d=dev(e),d=e;d(1:3)=d(1:3)-sum(e(1:3))/3;end
