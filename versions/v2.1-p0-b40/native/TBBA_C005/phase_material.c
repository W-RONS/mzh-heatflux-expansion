/* Full history-enriched, cubic-hardening incremental SC constitutive update.
 * Exact port of the verified MATLAB/COMSOL GlobalEquations formulation.
 * Native socket: general stress-strain (tensor Voigt); stress 2PK / GL input.
 * This is a small-mechanical-strain material with a StVK-like objective extension,
 * NOT a validated full finite-strain micromechanical theory. Thermal F is removed
 * explicitly by this callback using Ftheta=lambda_theta*I and the chain rule.
 * States are always copied from the last converged step; no global mutable data.
 */
#include <math.h>
#include <string.h>
#include <stdio.h>
#include "phase_parameters.h"
#define NS 101
#define SQ2 1.4142135623730950488
#define EXPORT __attribute__((visibility("default")))
typedef struct {double E[6],S[6],P,sb[6],qb[6],p[6],alpha,phaseE[5][6],zK[4],zD[4][6],qref[6],time,maxphase,residualEnergy,microSeq,microStrain;} State;
_Static_assert(sizeof(State)==NS*sizeof(double),"State layout");
typedef struct {double dt,du[6],dd[6],dv,aK[5],aD[5],hK[5],hD[5][6],sr[5][6],sumK,sumhK,sumG,sums[6],ab,hb,ga,rk,rg;} Hist;
typedef struct {double da,sb[6],qb[6],dp[6],dS[6],dP,dV[5],dD[5][6],k,g,giso;} Result;
static double mx(double a,double b){return a>b?a:b;}
static double dev(const double*x,double*d){double t=x[0]+x[1]+x[2];for(int j=0;j<6;j++)d[j]=x[j]-(j<3?t/3:0);return t;}
static double hfun(double x){return fabs(x)<1e-7?1-x/2+x*x/6:-expm1(-x)/x;}
static double zeta(double k,double g){return g*(9*k+8*g)/(6*(k+2*g));}
static int linear(int n,double a[8][8],double*b,double*x){
 for(int k=0;k<n;k++){int p=k;for(int i=k+1;i<n;i++)if(fabs(a[i][k])>fabs(a[p][k]))p=i;if(fabs(a[p][k])<1e-18)return 1;
 if(p!=k){for(int j=k;j<n;j++){double t=a[k][j];a[k][j]=a[p][j];a[p][j]=t;}double t=b[k];b[k]=b[p];b[p]=t;}
 for(int i=k+1;i<n;i++){double f=a[i][k]/a[k][k];for(int j=k;j<n;j++)a[i][j]-=f*a[k][j];b[i]-=f*b[k];}}
 for(int i=n-1;i>=0;i--){double v=b[i];for(int j=i+1;j<n;j++)v-=a[i][j]*x[j];x[i]=v/a[i][i];}return 0;
}
static void scres(double k,double g,double gb,double*f){double z=zeta(k,g);f[0]=f[1]=0;for(int r=0;r<5;r++){double gr=r==2?gb:GR[r];f[0]+=PHI[r]*(KR[r]-k)/(KR[r]+4*g/3);f[1]+=PHI[r]*(gr-g)/(gr+z);}}
static int solve_ref(double gb,double*k,double*g){*k=15;*g=10;for(int it=0;it<20;it++){double f[2],fp[2],fm[2],a[8][8]={{0}},rhs[8],dx[8]={0};scres(*k,*g,gb,f);if(mx(fabs(f[0]),fabs(f[1]))<2e-14)return 0;
 for(int j=0;j<2;j++){double kp=*k,gp=*g,km=*k,gm=*g,eps=1e-4;if(j==0){kp+=eps;km-=eps;}else{gp+=eps;gm-=eps;}scres(kp,gp,gb,fp);scres(km,gm,gb,fm);for(int i=0;i<2;i++)a[i][j]=(fp[i]-fm[i])/(2*eps);}rhs[0]=-f[0];rhs[1]=-f[1];if(linear(2,a,rhs,dx))return 1;*k+=dx[0];*g+=dx[1];if(*k<=0||*g<=0)return 2;}return 3;}
static int history(const State*s,double dt,const double*E,Hist*h){memset(h,0,sizeof(*h));h->dt=dt;for(int j=0;j<6;j++)h->du[j]=E[j]-s->E[j];h->dv=dev(h->du,h->dd);double ed[6],ev=dev(s->E,ed);
 double xr=dt/B[2];h->ab=exp(-xr);h->hb=hfun(xr);h->ga=B[0]+B[1]*h->hb;
 for(int r=0;r<4;r++){double x=dt/AK_tau_s[r],al=exp(-x),hl=hfun(x);h->aK[r]=AK_DC[r]+AK_branch[r]*hl;h->hK[r]=-AK_branch[r]*(1-al)*(ev-s->zK[r]);x=dt/AG_tau_s[r];al=exp(-x);hl=hfun(x);h->aD[r]=AG_DC[r]+AG_branch[r]*hl;for(int j=0;j<6;j++)h->hD[r][j]=-AG_branch[r]*(1-al)*(ed[j]-s->zD[r][j]);}
 double k_defect=1,d_defect=1,hk_defect=0,hd_defect[6]={0};
 for(int r=0;r<4;r++){
  k_defect-=PHI[r]*h->aK[r]; d_defect-=PHI[r]*h->aD[r];
  hk_defect-=PHI[r]*h->hK[r];
  for(int j=0;j<6;j++)hd_defect[j]-=PHI[r]*h->hD[r][j];
 }
 if(PHI[4]>0){
  h->aK[4]=k_defect/PHI[4]; h->aD[4]=d_defect/PHI[4];
  h->hK[4]=hk_defect/PHI[4];
  for(int j=0;j<6;j++)h->hD[4][j]=hd_defect[j]/PHI[4];
 }else{
  /* Sum of active phase fractions is one. Remove their common averaging defect. */
  for(int r=0;r<4;r++){
   h->aK[r]+=k_defect; h->aD[r]+=d_defect; h->hK[r]+=hk_defect;
   for(int j=0;j<6;j++)h->hD[r][j]+=hd_defect[j];
  }
 }
 for(int r=0;r<5;r++){double gr=r==2?h->ga:GR[r];h->sumK+=PHI[r]*KR[r]*h->aK[r];h->sumhK+=PHI[r]*KR[r]*h->hK[r];h->sumG+=PHI[r]*2*gr*h->aD[r];for(int j=0;j<6;j++){h->sr[r][j]=2*gr*h->hD[r][j]+(r==2?(h->ab-1)*s->qref[j]:0);h->sums[j]+=PHI[r]*h->sr[r][j];}}
 return solve_ref(h->ga,&h->rk,&h->rg);
}
static void residual(const State*s,const Hist*h,const double*x,double*f,Result*out){Result z={0};double tr[6],qn=1e-24;for(int j=0;j<6;j++){tr[j]=s->sb[j]+2*h->ga*x[j]+(h->ab-1)*s->qb[j];qn+=1.5*tr[j]*tr[j];}qn=sqrt(qn);double excess=qn-B[3]-B[4]*s->alpha-B[5]*s->alpha*s->alpha*s->alpha;
 if(excess>0){z.da=excess/(3*h->ga+B[4]+3*B[5]*s->alpha*s->alpha);for(int it=0;it<20;it++){double a=s->alpha+z.da;double ff=qn-3*h->ga*z.da-B[3]-B[4]*a-B[5]*a*a*a;double d=ff/(3*h->ga+B[4]+3*B[5]*a*a);z.da=mx(0,z.da+d);if(fabs(d)<1e-14)break;}}
 double a=s->alpha+z.da,Ht=B[4]+3*B[5]*a*a,beta=3*h->ga*z.da/qn;z.giso=h->ga*(1-.8*beta-(z.da>0?.2*3*h->ga/(3*h->ga+Ht):0));z.k=x[6];z.g=x[7];double ze=zeta(z.k,z.g),zr=zeta(h->rk,h->rg),mb=4*z.g/3,hV[5],hD[5][6],BK=0,BD=0,sumh=0;
 for(int j=0;j<6;j++){z.dp[j]=1.5*z.da*tr[j]/qn;z.sb[j]=tr[j]-2*h->ga*z.dp[j];z.qb[j]=h->ab*s->qb[j]+2*B[1]*h->hb*(x[j]-z.dp[j]);}
 for(int r=0;r<5;r++){double gr=r==2?h->ga:GR[r],ak=(h->rk+4*h->rg/3)/(KR[r]+4*h->rg/3),ad=(h->rg+zr)/(gr+zr);
 hV[r]=(h->aK[r]-ak)*h->dv+h->hK[r]+((KR[r]*(h->aK[r]-ak)-(h->sumK-h->rk))*h->dv+KR[r]*h->hK[r]-h->sumhK)/mb;
 for(int j=0;j<6;j++)hD[r][j]=(h->aD[r]-ad)*h->dd[j]+h->hD[r][j]+((2*gr*(h->aD[r]-ad)-(h->sumG-2*h->rg))*h->dd[j]+h->sr[r][j]-h->sums[j])/(2*ze);
 BK+=PHI[r]*KR[r]/(KR[r]+mb);sumh+=PHI[r]*KR[r]/(KR[r]+mb)*hV[r];if(r!=2)BD+=PHI[r]*GR[r]/(GR[r]+ze);}
 z.dP=mb*(BK*h->dv+sumh)/(1-BK);
 for(int j=0;j<6;j++){double sum=0;for(int r=0;r<5;r++)if(r!=2)sum+=PHI[r]*GR[r]/(GR[r]+ze)*hD[r][j];z.dS[j]=(2*ze*BD*h->dd[j]+2*ze*sum+PHI[2]*(z.sb[j]-s->sb[j]))/(1-BD);f[j]=x[j]-h->dd[j]-hD[2][j]+(z.sb[j]-s->sb[j]-z.dS[j])/(2*ze);}
 scres(z.k,z.g,z.giso,f+6);
 for(int r=0;r<5;r++){z.dV[r]=(mb*(h->dv+hV[r])+z.dP)/(KR[r]+mb);for(int j=0;j<6;j++)z.dD[r][j]=r==2?x[j]:(ze*(h->dd[j]+hD[r][j])+z.dS[j]/2)/(GR[r]+ze);}
 if(out)*out=z;
}
static double norm8(double*f){double x=0;for(int j=0;j<8;j++)x=mx(x,fabs(f[j]));return x;}
static int integrate(const State*old,double dt,const double*E,State*next,Result*result){Hist h;if(history(old,dt,E,&h))return 4;double x[8];for(int j=0;j<6;j++)x[j]=h.aD[2]*h.dd[j]+h.hD[2][j];x[6]=h.rk;x[7]=h.rg;Result z;int ok=0;
 for(int it=0;it<25;it++){double f[8],A[8][8],rhs[8],dx[8]={0};residual(old,&h,x,f,&z);double n=norm8(f);if(n<3e-13){ok=1;break;}
 for(int j=0;j<8;j++){double xp[8],xm[8],fp[8],fm[8],eps=j<6?1e-7:1e-4;memcpy(xp,x,sizeof(x));memcpy(xm,x,sizeof(x));xp[j]+=eps;xm[j]-=eps;residual(old,&h,xp,fp,0);residual(old,&h,xm,fm,0);for(int i=0;i<8;i++)A[i][j]=(fp[i]-fm[i])/(2*eps);}for(int j=0;j<8;j++)rhs[j]=-f[j];if(linear(8,A,rhs,dx))return 5;
 double fac=1;int accepted=0;for(int ls=0;ls<12;ls++){double xp[8],fp[8];for(int j=0;j<8;j++)xp[j]=x[j]+fac*dx[j];if(xp[6]>0&&xp[7]>0){residual(old,&h,xp,fp,0);if(norm8(fp)<n){memcpy(x,xp,sizeof(x));accepted=1;break;}}fac*=.5;}if(!accepted)return 6;
 }
 if(!ok)return 7;*next=*old;next->alpha+=z.da;for(int j=0;j<6;j++){next->E[j]=E[j];next->S[j]+=z.dS[j];next->sb[j]=z.sb[j];next->qb[j]=z.qb[j];next->p[j]+=z.dp[j];}next->P+=z.dP;
 for(int r=0;r<5;r++)for(int j=0;j<6;j++)next->phaseE[r][j]+=z.dD[r][j]+(j<3?z.dV[r]/3:0);
 double edold[6],edinc[6],evold=dev(old->E,edold),evinc=dev(h.du,edinc);for(int r=0;r<4;r++){double a=exp(-dt/AK_tau_s[r]),hl=hfun(dt/AK_tau_s[r]);next->zK[r]=a*old->zK[r]+(1-a)*evold+(1-hl)*evinc;a=exp(-dt/AG_tau_s[r]);hl=hfun(dt/AG_tau_s[r]);for(int j=0;j<6;j++)next->zD[r][j]=a*old->zD[r][j]+(1-a)*edold[j]+(1-hl)*edinc[j];}
 for(int j=0;j<6;j++)next->qref[j]=h.ab*old->qref[j]+2*B[1]*h.hb*(h.aD[2]*edinc[j]+h.hD[2][j]);
 double bb=0;for(int i=0;i<3;i++){double row=fabs(next->phaseE[2][i]-RES_HB[i]);if(i==0)row+=(fabs(next->phaseE[2][4])+fabs(next->phaseE[2][5]))/SQ2;if(i==1)row+=(fabs(next->phaseE[2][3])+fabs(next->phaseE[2][5]))/SQ2;if(i==2)row+=(fabs(next->phaseE[2][3])+fabs(next->phaseE[2][4]))/SQ2;bb=mx(bb,row);}next->maxphase=bb;next->residualEnergy=0;next->microSeq=0;for(int j=0;j<6;j++)next->microSeq+=1.5*z.sb[j]*z.sb[j];next->microSeq=sqrt(next->microSeq)*1e9;next->microStrain=bb;if(result)*result=z;return 0;
}
static void stress(const State*s,double*sig){for(int j=0;j<6;j++)sig[j]=(s->S[j]+(j<3?s->P:0))*1e9/(j<3?1:SQ2);}
EXPORT int init(int*nStateArgs,int*nPar,int*sizes,int*errSize,int*nStrings,char*err){
 if(*nPar!=3||*nStateArgs!=1||sizes[0]!=NS){
  if(err&&*errSize>0)snprintf(err,(*errSize<250?*errSize:250),"SC init expects 3 parameters and one 98-state array; got npar=%d arrays=%d firstSize=%d",*nPar,*nStateArgs,*nStateArgs>0?sizes[0]:-1);
  return 1;
 }
 if(err&&*errSize>0)err[0]=0;return 0;
}
EXPORT int eval(double*el,double*Sl,double*Jac,int*nPar,double*par,int*nStates,double*states,char*err){
 if(*nPar!=3)return 1;if(*nStates!=NS)return 2;State old,next;memcpy(&old,states,sizeof(old));int fresh=old.time==0;for(int j=0;j<6;j++)fresh=fresh&&old.E[j]==0&&old.S[j]==0&&old.sb[j]==0;if(fresh){old.P=RES_P0;for(int j=0;j<6;j++){old.S[j]=RES_S0[j];old.sb[j]=RES_SB0[j];for(int r=0;r<5;r++)old.phaseE[r][j]=RES_PHASE0[r][j];}}double E[6];double lt=par[2];if(!(lt>0)||!isfinite(lt))return 130;double it2=1/(lt*lt);for(int j=0;j<6;j++)E[j]=((el[j]+(j<3?.5:0))*it2-(j<3?.5:0))*(j<3?1:SQ2);
 double dt=par[1]>.5?1e30*B[2]:mx(par[0]-old.time,1e-9*B[2]);int status=integrate(&old,dt,E,&next,0);if(status){if(err)snprintf(err,250,"TBBA incremental SC root failed, code %d",status);return 100+status;}next.time=par[0];stress(&next,Sl);double jtheta=lt*lt*lt;for(int j=0;j<6;j++)Sl[j]*=it2*jtheta;
 if(Jac)for(int j=0;j<6;j++){State sp,sm;double ep[6],em[6],ps[6],ms[6],eps=1e-7;memcpy(ep,E,sizeof(E));memcpy(em,E,sizeof(E));ep[j]+=eps*(j<3?1:SQ2);em[j]-=eps*(j<3?1:SQ2);int p=integrate(&old,dt,ep,&sp,0),m=integrate(&old,dt,em,&sm,0);if(p||m)return 120;stress(&sp,ps);stress(&sm,ms);for(int i=0;i<6;i++)Jac[i*6+j]=(ps[i]-ms[i])/(2*eps)*it2*it2*jtheta;}
 memcpy(states,&next,sizeof(next));return 0;
}
EXPORT int cleanup(char*err){return 0;}
