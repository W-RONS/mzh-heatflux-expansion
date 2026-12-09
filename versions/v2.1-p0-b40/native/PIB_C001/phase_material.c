/* New-composition invariant-polynomial equilibrium surrogate in mechanical C.
 * 12-coefficient surrogate adds six higher-order energy terms, retaining small-strain K/G.
 * Positive Green-strain Maxwell branch energies supply the measured small-
 * strain SC spectrum; the equilibrium backbone is never replaced by StVK.
 * Material-frame E and internal strains give an objective, dissipative
 * finite-deformation phenomenology. Branch shape at large strain is assumed.
 * COMSOL generalStressStrain socket: tensor Voigt GL -> second Piola.
 */
#include <math.h>
#include <string.h>
#include <stdio.h>
#include "phase_parameters.h"
#define EXPORT __attribute__((visibility("default")))
#define NS 101
#define SQ2 1.4142135623730950488
static double max2(double a,double b){return a>b?a:b;}
static double hf(double x){return fabs(x)<1e-6?1-x/2+x*x/6:-expm1(-x)/x;}
static double dev(const double *a,double *b){double t=a[0]+a[1]+a[2];for(int i=0;i<6;i++)b[i]=a[i]-(i<3?t/3:0);return t;}
static double scope(double c[3][3]){
 double q=(c[0][0]+c[1][1]+c[2][2])/3,p2=0;
 for(int i=0;i<3;i++)for(int j=0;j<3;j++){double b=c[i][j]-(i==j?q:0);p2+=b*b;}
 double p=sqrt(p2/6);if(p<1e-14)return fabs(log(q))/2;
 double b[3][3];for(int i=0;i<3;i++)for(int j=0;j<3;j++)b[i][j]=(c[i][j]-(i==j?q:0))/p;
 double det=b[0][0]*(b[1][1]*b[2][2]-b[1][2]*b[2][1])-b[0][1]*(b[1][0]*b[2][2]-b[1][2]*b[2][0])+b[0][2]*(b[1][0]*b[2][1]-b[1][1]*b[2][0]);
 double rr=fmax(-1,fmin(1,det/2)),ph=acos(rr)/3,lo=q+2*p*cos(ph+2.09439510239319549),hi=q+2*p*cos(ph);
 if(lo<=0)return INFINITY;return max2(fabs(log(lo))/2,fabs(log(hi))/2);
}
static int equilibrium(const double *e,double *s,double *bound){
 double c[3][3]={{1+2*e[0],2*e[5],2*e[4]},{2*e[5],1+2*e[1],2*e[3]},{2*e[4],2*e[3],1+2*e[2]}},ci[3][3];
 double dt=c[0][0]*(c[1][1]*c[2][2]-c[1][2]*c[2][1])-c[0][1]*(c[1][0]*c[2][2]-c[1][2]*c[2][0])+c[0][2]*(c[1][0]*c[2][1]-c[1][1]*c[2][0]);
 if(!(dt>0)||c[0][0]<=0||c[0][0]*c[1][1]-c[0][1]*c[1][0]<=0)return 1;
 ci[0][0]=(c[1][1]*c[2][2]-c[1][2]*c[2][1])/dt;ci[0][1]=ci[1][0]=(c[0][2]*c[1][2]-c[0][1]*c[2][2])/dt;ci[0][2]=ci[2][0]=(c[0][1]*c[1][2]-c[0][2]*c[1][1])/dt;
 ci[1][1]=(c[0][0]*c[2][2]-c[0][2]*c[0][2])/dt;ci[1][2]=ci[2][1]=(c[0][1]*c[0][2]-c[0][0]*c[1][2])/dt;ci[2][2]=(c[0][0]*c[1][1]-c[0][1]*c[0][1])/dt;
 double J=sqrt(dt),i1=c[0][0]+c[1][1]+c[2][2],i2=c[0][0]*c[1][1]+c[0][0]*c[2][2]+c[1][1]*c[2][2]-c[0][1]*c[0][1]-c[0][2]*c[0][2]-c[1][2]*c[1][2];
 double jm=pow(J,-2.0/3),x=i1*jm-3,y=i2*jm*jm-3,d=J-1;
 double A=G0/2-BC[0]+2*BC[1]*x+BC[4]*d+BC[5]*d*d+3*BC[6]*x*x-BC[8]*d+BC[9]*(y-2*x)-BC[10]*d*d+BC[11]*d*d*d;
 double B=K0*d+BC[2]*d*d+BC[3]*d*d*d+BC[4]*x+2*BC[5]*d*x+BC[7]*d*d*d*d+BC[8]*(y-x)+2*BC[10]*d*(y-x)+3*BC[11]*d*d*x;
 double Wy=BC[0]+BC[8]*d+BC[9]*x+BC[10]*d*d;
 int ii[6]={0,1,2,1,0,0},jj[6]={0,1,2,2,2,1};
 for(int a=0;a<6;a++){int i=ii[a],j=jj[a];double I=i==j?1:0;s[a]=2*A*jm*(I-i1*ci[i][j]/3)+2*Wy*jm*jm*(i1*I-c[i][j]-2*i2*ci[i][j]/3)+B*J*ci[i][j];}
 *bound=scope(c);return !isfinite(*bound);
}
static double diss(double q0,double q1,double rate,double tau,double dt){
 double z=dt/tau,a=exp(-z),u=q0-rate;double val=rate*rate*dt+2*rate*u*tau*(-expm1(-z))+u*u*tau*(-expm1(-2*z))/2;
 return fmax(0,val);
}
static int update(const double *el,const double *par,const double *old,double *out,double *stress){
 memcpy(out,old,NS*sizeof(double));double lt=par[2],it2=1/(lt*lt),E[6],ed[6],ep[6],dep[6],de[6],sb[6],bound;
 if(!(lt>0))return 2;for(int j=0;j<6;j++)E[j]=(el[j]+(j<3?.5:0))*it2-(j<3?.5:0);
 if(equilibrium(E,sb,&bound))return 3;
 for(int j=0;j<6;j++)sb[j]+=RES_S0_PA[j]; /* SC-condensed binder residual eigenstress, potential linear in mechanical Green strain. */
 for(int j=0;j<6;j++){ep[j]=old[j];de[j]=(E[j]-ep[j])*(j<3?1:SQ2);}
 double dV=dev(de,dep),dt=fmax(par[0]-old[96],1e-12),qv=0,qd[6]={0},energy=0;
 if(par[1]<.5){
  double ag=exp(-dt/TG),ak=exp(-dt/TK),hg=hf(dt/TG),hk=hf(dt/TK);
  for(int j=0;j<6;j++){qd[j]=ag*old[6+j]+2*GB*hg*dep[j];if(GB>0)energy+=diss(old[6+j],qd[j],2*GB*TG*dep[j]/dt,TG,dt)/(2*GB*TG);}
  qv=ak*old[12]+KB*hk*dV;if(KB>0)energy+=diss(old[12],qv,KB*TK*dV/dt,TK,dt)/(KB*TK);
 }
 /* COMSOL native hyperelastic Ws is measured in the thermally relaxed
    intermediate volume: Psi_total = Jtheta*Ws(Cmechanical). Therefore
    S_total = Jtheta/lambda_theta^2*S_mechanical. The Jtheta factor is
    essential; without it fixed mechanical Cauchy stress falls as 1/Jtheta. */
 double jtheta=lt*lt*lt;
 double qn=0;for(int j=0;j<6;j++){out[j]=E[j];out[6+j]=qd[j];stress[j]=(sb[j]+qd[j]/(j<3?1:SQ2)+(j<3?qv:0))*it2*jtheta;qn+=1.5*qd[j]*qd[j];}
 out[12]=qv;out[96]=par[0];out[97]=bound;out[98]=old[98]+energy*jtheta;out[99]=sqrt(qn);out[100]=bound;return 0;
}
EXPORT int init(int*nargs,int*npar,int*sizes,int*errsize,int*nstrings,char*err){if(*nargs!=1||*npar!=3||sizes[0]!=NS)return 1;if(err&&*errsize>0)err[0]=0;return 0;}
EXPORT int eval(double*el,double*S,double*Jac,int*npar,double*par,int*ns,double*state,char*err){
 if(*npar!=3||*ns!=NS)return 1;double old[NS],next[NS];memcpy(old,state,sizeof(old));int code=update(el,par,old,next,S);if(code){if(err)snprintf(err,250,"PIB finite equilibrium/Maxwell invalid C, code %d",code);return code;}
 if(Jac)for(int j=0;j<6;j++){double p[6],m[6],sp[6],sm[6],tmp[NS],eps=1e-7;memcpy(p,el,sizeof(p));memcpy(m,el,sizeof(m));p[j]+=eps;m[j]-=eps;if(update(p,par,old,tmp,sp)||update(m,par,old,tmp,sm))return 4;for(int i=0;i<6;i++)Jac[i*6+j]=(sp[i]-sm[i])/(2*eps);}
 memcpy(state,next,sizeof(next));return 0;
}
EXPORT int cleanup(char*err){return 0;}
