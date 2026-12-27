/* Implementation D: (n,5)-arc in PG(2,11), 5-secant at infinity.  Directions of S fixed first as in B/C.
   With the r outside directions open, every node is refuted at once:
     - degrees j >= r-1 determine b_{D,j} for each open direction (signature lookup, caps filter);
     - degree r-2: the r forms span an r-1 dimensional space, so (b_{D,r-2})_D = p + t k (t in F_11);
       candidates are bucketed by t;
     - degree r-3: (b_{D,r-3})_D = p' + s k1 + u k2; each candidate fixes a line of cells (s,u);
     - degrees 1..r-4: the remaining linear conditions are matched by splitting the open directions into two
       halves (meet in the middle);
     - every full choice that survives is checked exactly (values 4 or 15, resp. LO or HI).
   usage: arcsD d1 ... (directions of S)   env NARC, NPART/PART/PARTS, CTRL/FULL */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <signal.h>
#include <unistd.h>
#include <time.h>
#define Q 11
typedef unsigned char u8;
static int dirs[12], inK[12], slope_[12]; /* slope 11 = vertical */
static int LO=4,HI=15,RR=5; static char*CTRL=0;
static long nodes[13], nsol=0; static int BND=1; static int COUNTONLY=0; static long st_cellok=0; static long st_t=0,st_cell=0,st_combo=0,st_exact=0; static int NKD=0; static int PROP=3; static long cnodes[13]; static int PART=0,NPART=1; static long cnt1=0;
static int binom[12][12], pw[Q][Q];
static int VDM_INV[Q][Q]; /* coefficients: b_j = sum_c VDM_INV[j][c] e(c) */
static int md(int a){ a%=Q; return a<0?a+Q:a; }
static int inv(int a){ static const int I[Q]={0,1,6,4,3,9,2,8,7,5,10}; return I[((a%Q)+Q)%Q]; }
/* form l_D^j as coefficient vector over x^a y^(j-a), a=0..j */
static void form(int D,int j,int*out){ for(int a=0;a<=j;a++) out[a]=0;
  if(slope_[D]==11){ out[j]=1; return; }
  int s=slope_[D]; for(int a=0;a<=j;a++) out[a]=md(binom[j][a]*pw[md(-s)][a]); }
/* functionals: for level L (open set = dirs[L+1..11]) and each j, rows annihilating span{l_D^j} */
static int nfun[13]; static int fj[13][80], fr[13][80][Q];
static void buildfun(int L){
  int m=11-L; nfun[L]=0;
  for(int j=1;j<=10;j++){ if(m>=j+1) continue;
    /* matrix with rows = forms of open directions (m x (j+1)); compute nullspace of it (vectors w with M w = 0) -> functionals */
    int M[12][Q]; int r=0; for(int t=L+1;t<12;t++){ form(dirs[t],j,M[r]); r++; }
    int n=j+1, piv[Q], rank=0;
    for(int c=0;c<n&&rank<r;c++){ int p=-1; for(int i=rank;i<r;i++) if(M[i][c]){p=i;break;} if(p<0) continue;
      for(int k=0;k<n;k++){int t=M[p][k];M[p][k]=M[rank][k];M[rank][k]=t;}
      int iv=inv(M[rank][c]); for(int k=0;k<n;k++) M[rank][k]=M[rank][k]*iv%Q;
      for(int i=0;i<r;i++) if(i!=rank&&M[i][c]){int f=M[i][c]; for(int k=0;k<n;k++) M[i][k]=md(M[i][k]-f*M[rank][k]);}
      piv[rank++]=c; }
    int isp[Q]={0}; for(int i=0;i<rank;i++) isp[piv[i]]=1;
    for(int f=0;f<n;f++){ if(isp[f]) continue; int w[Q]={0}; w[f]=1; for(int i=0;i<rank;i++) w[piv[i]]=md(-M[i][f]);
      fj[L][nfun[L]]=j; memcpy(fr[L][nfun[L]],w,sizeof w); nfun[L]++; }
  }
}
/* key of a single direction pattern at level L (its own contribution) */
static void dkey(int L,int D,const u8*e,u8*key){ int b[Q]; for(int j=0;j<Q;j++){ int s=0; for(int c=0;c<Q;c++) s+=VDM_INV[j][c]*e[c]; b[j]=s%Q; }
  for(int f=0;f<nfun[L];f++){ int j=fj[L][f]; int F[Q]; form(D,j,F); int s=0; for(int a=0;a<=j;a++) s+=fr[L][f][a]*F[a]; key[f]=s*b[j]%Q; } }
/* hash tables */
typedef struct { int n; u8 (*p)[Q]; int nb; int *head,*next; u8*key; int kl; } Lev;
static Lev lev[12];
static uint64_t hkey(const u8*k,int kl){ uint64_t h=1469598103934665603ULL; for(int i=0;i<kl;i++){ h^=k[i]; h*=1099511628211ULL; } return h; }
static u8 (*buf)[Q]; static int nbuf,capb;
static void push(const u8*v){ if(nbuf==capb){capb=capb?2*capb:4096; buf=realloc(buf,(size_t)capb*Q);} memcpy(buf[nbuf++],v,Q); }
static void gen(u8*v,int k,int rem,int mx){ if(k==Q){ if(!rem) push(v); return; } for(int x=mx<rem?mx:rem;x>=0;x--){ v[k]=x; gen(v,k+1,rem-x,mx);} }
static int *krank[12]; static int FLAG=0, curT1=0; static int nktypes=0;
static u8 (*ktypes)[Q]; static int *ktsize; static int *ktorder_rank;
static void kcanon(const u8*v,u8*best){ int first=1; for(int lam=1;lam<Q;lam++) for(int b=0;b<Q;b++){ u8 w[Q]; for(int c=0;c<Q;c++) w[md(lam*c+b)]=v[c]; if(first||memcmp(w,best,Q)<0){memcpy(best,w,Q);first=0;} } }
static int cmpQ_(const void*a,const void*b){ return memcmp(a,b,Q); }
static int *kt_ord;
static int kord_cmp(const void*a,const void*b){ int x=*(const int*)a,y=*(const int*)b; if(ktsize[x]!=ktsize[y]) return ktsize[x]-ktsize[y]; return memcmp(ktypes[x],ktypes[y],Q); }
static void ktypes_init(void){ /* all K vectors: entries <= min(LO,RR-1), sum LO */
  nbuf=0; u8 v[Q]; gen(v,0,LO,LO<RR-1?LO:RR-1); int n=nbuf; u8 (*all)[Q]=malloc((size_t)n*Q); memcpy(all,buf,(size_t)n*Q);
  ktypes=malloc((size_t)n*Q); nktypes=0; u8 (*cn)[Q]=malloc((size_t)n*Q);
  for(int j=0;j<n;j++){ kcanon(all[j],cn[j]); if(!memcmp(cn[j],all[j],Q)) memcpy(ktypes[nktypes++],all[j],Q); }
  qsort(ktypes,nktypes,Q,cmpQ_); ktsize=calloc(nktypes,sizeof(int));
  for(int j=0;j<n;j++){ int lo=0,hi=nktypes; while(lo<hi){int mid=(lo+hi)/2; if(memcmp(ktypes[mid],cn[j],Q)<0) lo=mid+1; else hi=mid;} ktsize[lo]++; }
  kt_ord=malloc(sizeof(int)*nktypes); for(int t=0;t<nktypes;t++) kt_ord[t]=t; qsort(kt_ord,nktypes,sizeof(int),kord_cmp);
  ktorder_rank=malloc(sizeof(int)*nktypes); for(int x=0;x<nktypes;x++) ktorder_rank[kt_ord[x]]=x;
  free(all); free(cn); nbuf=0; }
static int ktype_rank(const u8*v){ u8 c[Q]; kcanon(v,c); int lo=0,hi=nktypes; while(lo<hi){int mid=(lo+hi)/2; if(memcmp(ktypes[mid],c,Q)<0) lo=mid+1; else hi=mid;} return ktorder_rank[lo]; }

static int ktype_rank(const u8*v);
static void mklev(int L){
  int D=dirs[L]; nbuf=0; u8 v[Q];
  int isfull=0; if(getenv("FULL")){ char buf_[256]; strncpy(buf_,getenv("FULL"),255); buf_[255]=0; for(char*t=strtok(buf_,","); t; t=strtok(NULL,",")) if(atoi(t)==D) isfull=1; }
  if(CTRL&&!isfull){ FILE*f=fopen(CTRL,"r"); int r_,n_; if(fscanf(f,"%d %d",&r_,&n_)!=2) exit(1); for(int t=0;t<12;t++){ int DD,cnt; if(fscanf(f,"%d %d",&DD,&cnt)!=2) exit(1); for(int u=0;u<cnt;u++){ char s_[32]; if(fscanf(f,"%31s",s_)!=1) exit(1); if(DD==D){ for(int c=0;c<Q;c++) v[c]=s_[c]-'0'; push(v);} } } fclose(f); }
  else if(inK[D]) gen(v,0,LO,LO<RR-1?LO:RR-1); else gen(v,0,HI,RR);
  if(L<=1){ int m=0; for(int j=0;j<nbuf;j++){ int keep=1;
      for(int lam=1;lam<Q&&keep;lam++){ if(L==1&&lam>1) break; for(int b=0;b<Q;b++){ u8 w[Q]; for(int c=0;c<Q;c++) w[md(lam*c+b)]=buf[j][c]; if(memcmp(w,buf[j],Q)<0){keep=0;break;} } }
      if(keep) memcpy(buf[m++],buf[j],Q); } nbuf=m; }
  Lev*lv=&lev[L]; lv->n=nbuf; lv->p=malloc((size_t)nbuf*Q); memcpy(lv->p,buf,(size_t)nbuf*Q);
  krank[L]=malloc(sizeof(int)*(nbuf+1)); for(int j=0;j<nbuf;j++) krank[L][j]=FLAG?ktype_rank(buf[j]):0;
  lv->kl=nfun[L]; lv->key=malloc((size_t)nbuf*(lv->kl+1));
  lv->nb=1; while(lv->nb<2*nbuf) lv->nb<<=1; lv->head=malloc(sizeof(int)*lv->nb); lv->next=malloc(sizeof(int)*nbuf);
  for(int i=0;i<lv->nb;i++) lv->head[i]=-1;
  for(int j=0;j<nbuf;j++){ u8*k=lv->key+(size_t)j*(lv->kl+1); dkey(L,D,lv->p[j],k); uint64_t h=hkey(k,lv->kl)&(lv->nb-1); lv->next[j]=lv->head[h]; lv->head[h]=j; }
}
/* state: point values (x*11+y) and running sum of degree-j forms of the fixed directions */
static int ci[12][121];
static void csp(int*R,int r,const int*val,int (*S)[Q]);
static void refute(int*R,int r,const int*val,int (*S)[Q]);
static void rec(int d,const int*val,int (*S)[Q]){
  nodes[d]++;
  if(d==NKD){ if(COUNTONLY) return; int R[12],r=0; for(int t=NKD;t<12;t++) R[r++]=dirs[t]; refute(R,r,val,S); return; }
  if(d==12){ for(int i=0;i<121;i++) if(val[i]!=LO&&val[i]!=HI) return; nsol++;
    printf("SOLUTION:"); for(int i=0;i<121;i++) if(val[i]==LO) printf(" %d",i); printf("\n"); fflush(stdout); return; }
  Lev*lv=&lev[d]; int D=dirs[d];
  u8 want[80]; for(int f=0;f<lv->kl;f++){ int j=fj[d][f]; int s=0; for(int a=0;a<=j;a++) s+=fr[d][f][a]*S[j][a]; want[f]=md(-s); }
  uint64_t h=hkey(want,lv->kl)&(lv->nb-1);
  int nv[121]; int S2[Q][Q];
  for(int j=lv->head[h];j>=0;j=lv->next[j]){
    if(FLAG&&d<NKD){ int rk=krank[d][j]; if(d==0?rk!=curT1:rk>curT1) continue; }
    if(memcmp(lv->key+(size_t)j*(lv->kl+1),want,lv->kl)) continue;
    const u8*e=lv->p[j]; int bad=0;
    for(int i=0;i<121;i++){ nv[i]=val[i]+e[ci[D][i]]; if(nv[i]>HI){bad=1;break;} }
    if(bad) continue;
    if(d==1){ long id=cnt1++; if(id%NPART!=PART) continue; }
    /* update form sums */
    int b[Q]; for(int jj=0;jj<Q;jj++){ int s=0; for(int c=0;c<Q;c++) s+=VDM_INV[jj][c]*e[c]; b[jj]=s%Q; }
    for(int jj=1;jj<=10;jj++){ int F[Q]; form(D,jj,F); for(int a=0;a<=jj;a++) S2[jj][a]=(S[jj][a]+b[jj]*F[a])%Q; }
    rec(d+1,nv,S2);
  }
}

/* ---------------- constraint part ---------------- */
typedef struct { int n; u8 (*p)[Q]; u8 (*b)[Q]; uint64_t *sk[13]; int *si[13]; } PL;
static PL *pl_[12]; static PL fullpl; static int FT[12][Q][Q];
static int jlo(int r){ return r-1>1?r-1:1; }
static uint64_t sigof(const u8*b,int r){ uint64_t k=0; for(int j=9;j>=jlo(r);j--) k=k*Q+b[j]; return k; }
static uint64_t *SKB; static int sortcmp(const void*a,const void*b){ uint64_t x=SKB[*(const int*)a], y=SKB[*(const int*)b]; return x<y?-1:x>y; }
static void plbuild(PL*pl,int rmax){
  pl->b=malloc((size_t)pl->n*Q);
  for(int j=0;j<pl->n;j++) for(int jj=0;jj<Q;jj++){ int s=0; for(int c=0;c<Q;c++) s+=VDM_INV[jj][c]*pl->p[j][c]; pl->b[j][jj]=s%Q; }
  uint64_t*tmp=malloc(sizeof(uint64_t)*pl->n);
  for(int r=1;r<=rmax;r++){ for(int j=0;j<pl->n;j++) tmp[j]=sigof(pl->b[j],r);
    int*ix=malloc(sizeof(int)*pl->n); for(int j=0;j<pl->n;j++) ix[j]=j; SKB=tmp; qsort(ix,pl->n,sizeof(int),sortcmp);
    pl->si[r]=ix; pl->sk[r]=malloc(sizeof(uint64_t)*pl->n); for(int j=0;j<pl->n;j++) pl->sk[r][j]=tmp[ix[j]]; }
  free(tmp);
}
static void csp_init(void){
  for(int D=0;D<12;D++) for(int j=0;j<Q;j++){ int F[Q]; form(D,j,F); for(int a=0;a<=j;a++) FT[D][j][a]=F[a]; }
  int rmax=12-NKD;
  for(int t=NKD;t<12;t++){ int D=dirs[t];
    int isfull=0; if(getenv("FULL")){ char buf_[256]; strncpy(buf_,getenv("FULL"),255); buf_[255]=0; for(char*tk=strtok(buf_,","); tk; tk=strtok(NULL,",")) if(atoi(tk)==D) isfull=1; }
    if(CTRL&&!isfull){ PL*pl=calloc(1,sizeof(PL)); nbuf=0; u8 v[Q];
      FILE*f=fopen(CTRL,"r"); int r_,n_; if(fscanf(f,"%d %d",&r_,&n_)!=2) exit(1); for(int u=0;u<12;u++){ int DD,cnt; if(fscanf(f,"%d %d",&DD,&cnt)!=2) exit(1); for(int w=0;w<cnt;w++){ char s_[32]; if(fscanf(f,"%31s",s_)!=1) exit(1); if(DD==D){ for(int c=0;c<Q;c++) v[c]=s_[c]-'0'; push(v);} } } fclose(f);
      pl->n=nbuf; pl->p=malloc((size_t)nbuf*Q); memcpy(pl->p,buf,(size_t)nbuf*Q); plbuild(pl,rmax); pl_[D]=pl; }
    else { if(!fullpl.p){ nbuf=0; u8 v[Q]; gen(v,0,HI,RR); fullpl.n=nbuf; fullpl.p=malloc((size_t)nbuf*Q); memcpy(fullpl.p,buf,(size_t)nbuf*Q); plbuild(&fullpl,rmax); fprintf(stderr,"outside vectors: %d\n",fullpl.n); }
      pl_[D]=&fullpl; }
  }
}
/* solve sum_{t<r} x_t * FT[R[t]][j] = T over F_11 (j+1 equations); return 0 if inconsistent */
static int solve(int*R,int r,int j,const int*T,int*x){
  int A[Q][13]; int n=j+1;
  for(int a=0;a<n;a++){ for(int t=0;t<r;t++) A[a][t]=FT[R[t]][j][a]; A[a][r]=T[a]; }
  int row=0, pc[12];
  for(int c=0;c<r;c++){ int p=-1; for(int a=row;a<n;a++) if(A[a][c]){p=a;break;} if(p<0) return -1; /* cannot happen: forms independent */
    if(p!=row) for(int k=0;k<=r;k++){int tt=A[p][k];A[p][k]=A[row][k];A[row][k]=tt;}
    int iv=inv(A[row][c]); for(int k=0;k<=r;k++) A[row][k]=A[row][k]*iv%Q;
    for(int a=0;a<n;a++) if(a!=row&&A[a][c]){ int f=A[a][c]; for(int k=0;k<=r;k++) A[a][k]=md(A[a][k]-f*A[row][k]); }
    pc[row++]=c; }
  for(int a=row;a<n;a++) if(A[a][r]) return 0;
  for(int t=0;t<r;t++) x[pc[t]]=A[t][r];
  return 1;
}
static void csp(int*R,int r,const int*val,int (*S)[Q]){
  cnodes[r]++;
  if(r==0){ for(int i=0;i<121;i++) if(val[i]!=LO&&val[i]!=HI) return; nsol++;
    printf("SOLUTION:"); for(int i=0;i<121;i++) if(val[i]==LO) printf(" %d",i); printf("\n"); fflush(stdout); return; }
  /* points that must still rise to HI */
  for(int i=0;i<121;i++) if(val[i]>LO&&HI-val[i]>RR*r) return;
  int bsig[12][Q];
  for(int j=jlo(r);j<=9;j++){ int T[Q],x[12]; for(int a=0;a<=j;a++) T[a]=md(-S[j][a]);
    int ok=solve(R,r,j,T,x); if(ok<=0) return; for(int t=0;t<r;t++) bsig[t][j]=x[t]; }
  static __thread int cand[13][12][4096]; int nc[12]; int best=-1;
  for(int t=0;t<r;t++){ int D=R[t]; PL*pl=pl_[D]; uint64_t key=0; for(int j=9;j>=jlo(r);j--) key=key*Q+bsig[t][j];
    int cap[Q]; for(int c=0;c<Q;c++) cap[c]=RR;
    for(int i=0;i<121;i++){ int cc=ci[D][i], m=HI-val[i]; if(m<cap[cc]) cap[cc]=m; }
    uint64_t*sk=pl->sk[r]; int lo=0,hi=pl->n; while(lo<hi){ int mid=(lo+hi)/2; if(sk[mid]<key) lo=mid+1; else hi=mid; }
    int n=0;
    for(int j=lo;j<pl->n&&sk[j]==key;j++){ const u8*e=pl->p[pl->si[r][j]]; int ok=1; for(int c=0;c<Q;c++) if(e[c]>cap[c]){ok=0;break;}
      if(ok){ if(n>=4096){ fprintf(stderr,"candidate overflow\n"); exit(2);} cand[r][t][n++]=pl->si[r][j]; } }
    nc[t]=n; if(!n) return; if(best<0||n<nc[best]) best=t; }
  /* bounds propagation on the point sums */
  if(PROP){ int it=0, changed=1;
    while(changed&&it<PROP){ changed=0; it++;
      int mn[12][Q],mx[12][Q];
      for(int t=0;t<r;t++){ PL*pl=pl_[R[t]]; for(int c=0;c<Q;c++){mn[t][c]=99;mx[t][c]=-1;}
        for(int k=0;k<nc[t];k++){ const u8*e=pl->p[cand[r][t][k]]; for(int c=0;c<Q;c++){ if(e[c]<mn[t][c]) mn[t][c]=e[c]; if(e[c]>mx[t][c]) mx[t][c]=e[c]; } } }
      int need[121],low[121],smin[121],smax[121];
      for(int i=0;i<121;i++){ int a=0,b2=0; for(int t=0;t<r;t++){ int c=ci[R[t]][i]; a+=mn[t][c]; b2+=mx[t][c]; } smin[i]=a; smax[i]=b2;
        int toLO=LO-val[i], toHI=HI-val[i]; int canLO=(toLO>=0&&a<=toLO&&b2>=toLO), canHI=(a<=toHI&&b2>=toHI);
        if(!canLO&&!canHI) return;
        need[i]=canHI?toHI:toLO; low[i]=canLO?toLO:toHI; }
      for(int t=0;t<r;t++){ int D2=R[t]; PL*pl=pl_[D2]; int U[Q],L[Q]; for(int c=0;c<Q;c++){U[c]=99;L[c]=-99;}
        for(int i=0;i<121;i++){ int c=ci[D2][i]; int u=need[i]-smin[i]+mn[t][c]; int l=low[i]-smax[i]+mx[t][c]; if(u<U[c]) U[c]=u; if(l>L[c]) L[c]=l; }
        int n=0; for(int k=0;k<nc[t];k++){ const u8*e=pl->p[cand[r][t][k]]; int ok=1; for(int c=0;c<Q;c++) if(e[c]>U[c]||e[c]<L[c]){ok=0;break;} if(ok) cand[r][t][n++]=cand[r][t][k]; }
        if(n!=nc[t]){ changed=1; nc[t]=n; if(!n) return; } }
    }
    best=0; for(int t=1;t<r;t++) if(nc[t]<nc[best]) best=t; }
  int D=R[best]; PL*pl=pl_[D]; int R2[12],r2=0; for(int t=0;t<r;t++) if(t!=best) R2[r2++]=R[t];
  int nv[121]; int S2[Q][Q];
  for(int k=0;k<nc[best];k++){ int id=cand[r][best][k]; const u8*e=pl->p[id]; const u8*b=pl->b[id];
    for(int i=0;i<121;i++) nv[i]=val[i]+e[ci[D][i]];
    for(int jj=1;jj<=10;jj++) for(int a=0;a<=jj;a++) S2[jj][a]=(S[jj][a]+b[jj]*FT[D][jj][a])%Q;
    csp(R2,r2,nv,S2); }
}


/* general solve: rows = degree-j forms of R (as columns), target T; returns 0 if inconsistent.
   x gets a particular solution (free variables 0); kernel basis vectors in K (nk of them). */
static int gsolve(int*R,int r,int j,const int*T,int*x,int K[][12],int*nk){
  int A[Q][13]; int n=j+1;
  for(int a=0;a<n;a++){ for(int t=0;t<r;t++) A[a][t]=FT[R[t]][j][a]; A[a][r]=T[a]; }
  int row=0, pc[12], isp[12]={0};
  for(int c=0;c<r&&row<n;c++){ int p=-1; for(int a=row;a<n;a++) if(A[a][c]){p=a;break;} if(p<0) continue;
    if(p!=row) for(int k=0;k<=r;k++){int tt=A[p][k];A[p][k]=A[row][k];A[row][k]=tt;}
    int iv=inv(A[row][c]); for(int k=0;k<=r;k++) A[row][k]=A[row][k]*iv%Q;
    for(int a=0;a<n;a++) if(a!=row&&A[a][c]){ int f=A[a][c]; for(int k=0;k<=r;k++) A[a][k]=md(A[a][k]-f*A[row][k]); }
    pc[row++]=c; isp[c]=1; }
  for(int a=row;a<n;a++) if(A[a][r]) return 0;
  for(int t=0;t<r;t++) x[t]=0; for(int i=0;i<row;i++) x[pc[i]]=A[i][r];
  if(K){ *nk=0; for(int f=0;f<r;f++){ if(isp[f]) continue; for(int t=0;t<r;t++) K[*nk][t]=0; K[*nk][f]=1; for(int i=0;i<row;i++) K[*nk][pc[i]]=md(-A[i][f]); (*nk)++; } }
  return 1;
}
#define MAXC 8192
#include <math.h>
static const uint64_t ONES=0x041041041041041ULL; /* lsb of each 6-bit lane, 10 lanes */
static const uint64_t ADD21=0x041041041041041ULL*21;
static void refute(int*R,int r,const int*val,int (*S)[Q]){
  cnodes[r]++;
  for(int i=0;i<121;i++) if(val[i]>LO&&HI-val[i]>RR*r) return;
  /* 1. high degrees */
  int bsig[12][Q];
  for(int j=jlo(r);j<=9;j++){ int T[Q],x[12]; for(int a=0;a<=j;a++) T[a]=md(-S[j][a]); if(solve(R,r,j,T,x)<=0) return; for(int t=0;t<r;t++) bsig[t][j]=x[t]; }
  static int cand[12][MAXC]; int nc[12];
  for(int t=0;t<r;t++){ int D=R[t]; PL*pl=pl_[D]; uint64_t key=0; for(int j=9;j>=jlo(r);j--) key=key*Q+bsig[t][j];
    int cap[Q]; for(int c=0;c<Q;c++) cap[c]=RR;
    for(int i=0;i<121;i++){ int cc=ci[D][i], m=HI-val[i]; if(m<cap[cc]) cap[cc]=m; }
    uint64_t*sk=pl->sk[r]; int lo=0,hi=pl->n; while(lo<hi){ int mid=(lo+hi)/2; if(sk[mid]<key) lo=mid+1; else hi=mid; }
    int n=0; for(int j=lo;j<pl->n&&sk[j]==key;j++){ const u8*e=pl->p[pl->si[r][j]]; int ok=1; for(int c=0;c<Q;c++) if(e[c]>cap[c]){ok=0;break;} if(ok){ if(n>=MAXC){fprintf(stderr,"overflow\n");exit(2);} cand[t][n++]=pl->si[r][j]; } }
    nc[t]=n; if(!n) return; }
  /* 2. degree r-2: one parameter t */
  int j1=r-2, j2=r-3;
  int T1[Q],p1[12],K1[12][12],nk1; for(int a=0;a<=j1;a++) T1[a]=md(-S[j1][a]);
  if(!gsolve(R,r,j1,T1,p1,K1,&nk1)) return;
  if(nk1!=1){ fprintf(stderr,"unexpected kernel %d\n",nk1); exit(3); }
  int T2[Q],p2[12],K2[12][12],nk2; for(int a=0;a<=j2;a++) T2[a]=md(-S[j2][a]);
  if(!gsolve(R,r,j2,T2,p2,K2,&nk2)) return;
  if(nk2!=2){ fprintf(stderr,"unexpected kernel2 %d\n",nk2); exit(3); }
  static int bt[12][Q][MAXC]; static int nbt[12][Q];
  static uint64_t cvp[12][MAXC], cvn[12][MAXC]; int jm=r-4; int dim=0; for(int j=1;j<=jm;j++) dim+=j+1;
  if(dim>10){ fprintf(stderr,"dim too large\n"); exit(6); }
  for(int t=0;t<r;t++){ PL*pl=pl_[R[t]]; for(int k=0;k<nc[t];k++){ const u8*b=pl->b[cand[t][k]]; uint64_t P=0,N=0; int q_=0; for(int j=1;j<=jm;j++) for(int a=0;a<=j;a++){ int v=b[j]*FT[R[t]][j][a]%Q; P|=(uint64_t)v<<(6*q_); N|=(uint64_t)((Q-v)%Q)<<(6*q_); q_++; } cvp[t][k]=P; cvn[t][k]=N; } }
  for(int t=0;t<r;t++){ for(int z=0;z<Q;z++) nbt[t][z]=0; PL*pl=pl_[R[t]];
    for(int k=0;k<nc[t];k++){ int id=cand[t][k]; int v=pl->b[id][j1];
      if(K1[0][t]){ int z=md((v-p1[t])*inv(K1[0][t])); bt[t][z][nbt[t][z]++]=k; }
      else if(v==p1[t]) for(int z=0;z<Q;z++) bt[t][z][nbt[t][z]++]=k; } }
  for(int z=0;z<Q;z++){
    int okz=1; for(int t=0;t<r;t++) if(!nbt[t][z]){okz=0;break;} if(!okz) continue;
    if(BND){ /* point-sum bounds with the candidates of this bucket, with candidate filtering (propagation) */
      int changed=1, it=0;
      while(changed&&it<4&&okz){ changed=0; it++;
        int mn[12][Q],mx[12][Q];
        for(int t=0;t<r;t++){ PL*pl=pl_[R[t]]; for(int c=0;c<Q;c++){mn[t][c]=99;mx[t][c]=-1;}
          for(int k=0;k<nbt[t][z];k++){ const u8*e=pl->p[cand[t][bt[t][z][k]]]; for(int c=0;c<Q;c++){ if(e[c]<mn[t][c]) mn[t][c]=e[c]; if(e[c]>mx[t][c]) mx[t][c]=e[c]; } } }
        int need[121],low[121],smin[121],smax[121];
        for(int i=0;i<121;i++){ int a=0,b2=0; for(int t=0;t<r;t++){ int c=ci[R[t]][i]; a+=mn[t][c]; b2+=mx[t][c]; } smin[i]=a; smax[i]=b2;
          int toLO=LO-val[i], toHI=HI-val[i]; int canLO=(toLO>=0&&a<=toLO&&b2>=toLO), canHI=(a<=toHI&&b2>=toHI); if(!canLO&&!canHI){okz=0;break;}
          need[i]=canHI?toHI:toLO; low[i]=canLO?toLO:toHI; }
        if(!okz) break;
        if(BND<3) break;
        for(int t=0;t<r;t++){ int D2=R[t]; PL*pl=pl_[D2]; int U[Q],Lw[Q]; for(int c=0;c<Q;c++){U[c]=99;Lw[c]=-99;}
          for(int i=0;i<121;i++){ int c=ci[D2][i]; int u=need[i]-smin[i]+mn[t][c]; int l=low[i]-smax[i]+mx[t][c]; if(u<U[c]) U[c]=u; if(l>Lw[c]) Lw[c]=l; }
          int n=0; for(int k=0;k<nbt[t][z];k++){ const u8*e=pl->p[cand[t][bt[t][z][k]]]; int ok=1; for(int c=0;c<Q;c++) if(e[c]>U[c]||e[c]<Lw[c]){ok=0;break;} if(ok) bt[t][z][n++]=bt[t][z][k]; }
          if(n!=nbt[t][z]){ changed=1; nbt[t][z]=n; if(!n){okz=0;break;} } } }
      if(!okz) continue; }
    st_t++;
    /* 3. degree r-3: cells (s,u) */
    static int L[121][12][64]; static int nlc[121][12]; memset(nlc,0,sizeof nlc);
    for(int t=0;t<r;t++){ PL*pl=pl_[R[t]]; int k1=K2[0][t],k2=K2[1][t]; int ik2=inv(k2);
      for(int k=0;k<nbt[t][z];k++){ int pos=bt[t][z][k]; int id=cand[t][pos]; int v=md(pl->b[id][j2]-p2[t]);
        for(int s_=0;s_<Q;s_++){ if(k2){ int u=md((v-s_*k1)*ik2); int cell=s_*Q+u; if(nlc[cell][t]<64) L[cell][t][nlc[cell][t]++]=pos; else {fprintf(stderr,"L overflow\n");exit(4);} }
          else if(md(s_*k1)==v){ for(int u=0;u<Q;u++){ int cell=s_*Q+u; if(nlc[cell][t]<64) L[cell][t][nlc[cell][t]++]=pos; else {fprintf(stderr,"L overflow\n");exit(4);} } } } } }
    for(int cell=0;cell<121;cell++){ int okc=1; for(int t=0;t<r;t++) if(!nlc[cell][t]){okc=0;break;} if(!okc) continue; st_cell++;
      int (*Lc)[64]=L[cell]; int*nl=nlc[cell];
      if(BND>=2){ int mn[12][Q],mx[12][Q]; int okc2=1;
        for(int t=0;t<r;t++){ PL*pl=pl_[R[t]]; for(int c=0;c<Q;c++){mn[t][c]=99;mx[t][c]=-1;}
          for(int k=0;k<nl[t];k++){ const u8*e=pl->p[cand[t][Lc[t][k]]]; for(int c=0;c<Q;c++){ if(e[c]<mn[t][c]) mn[t][c]=e[c]; if(e[c]>mx[t][c]) mx[t][c]=e[c]; } } }
        for(int i=0;i<121;i++){ int a=0,b2=0; for(int t=0;t<r;t++){ int c=ci[R[t]][i]; a+=mn[t][c]; b2+=mx[t][c]; }
          int toLO=LO-val[i], toHI=HI-val[i]; int canLO=(toLO>=0&&a<=toLO&&b2>=toLO), canHI=(a<=toHI&&b2>=toHI); if(!canLO&&!canHI){okc2=0;break;} }
        if(!okc2) continue; st_cellok++; }
      /* 4. meet in the middle on degrees 1..r-4: packed 6-bit lanes, sums mod 11 lane-wise */
      uint64_t TTp=0; { int q_=0; for(int j=1;j<=jm;j++) for(int a=0;a<=j;a++){ TTp|=(uint64_t)md(-S[j][a])<<(6*q_); q_++; } }
      /* balance the two sides by product of list sizes */
      int side[12]; double la=0,lb=0; int ord[12]; for(int t=0;t<r;t++) ord[t]=t;
      for(int x=0;x<r;x++) for(int y=x+1;y<r;y++) if(nl[ord[y]]>nl[ord[x]]){int tt=ord[x];ord[x]=ord[y];ord[y]=tt;}
      for(int x=0;x<r;x++){ int t=ord[x]; double w=log((double)nl[t]); if(la<=lb){ side[t]=0; la+=w; } else { side[t]=1; lb+=w; } }
      int SA[12],nA=0,SB[12],nB=0; for(int t=0;t<r;t++){ if(side[t]==0) SA[nA++]=t; else SB[nB++]=t; }
      static uint64_t Akey[1<<17]; static int Apos[1<<17][12]; int na=0;
      { int idx[12]={0}; uint64_t part[13]; part[0]=0; int lev_=0;
        /* iterative odometer with running partial sums */
        for(int x=0;x<nA;x++){ uint64_t v=part[x]+cvp[SA[x]][Lc[SA[x]][0]]; uint64_t tt=v+ADD21; v-=((tt>>5)&ONES)*Q; part[x+1]=v; }
        while(1){ if(na>=(1<<17)){ fprintf(stderr,"A overflow\n"); exit(5);} Akey[na]=part[nA]; for(int x=0;x<nA;x++) Apos[na][x]=Lc[SA[x]][idx[x]]; na++;
          int x=nA-1; while(x>=0){ idx[x]++; if(idx[x]<nl[SA[x]]) break; idx[x]=0; x--; } if(x<0) break;
          for(int y=x;y<nA;y++){ uint64_t v=part[y]+cvp[SA[y]][Lc[SA[y]][idx[y]]]; uint64_t tt=v+ADD21; v-=((tt>>5)&ONES)*Q; part[y+1]=v; } (void)lev_; } }
      { int idx[12]={0}; uint64_t part[13]; part[0]=TTp;
        for(int x=0;x<nB;x++){ uint64_t v=part[x]+cvn[SB[x]][Lc[SB[x]][0]]; uint64_t tt=v+ADD21; v-=((tt>>5)&ONES)*Q; part[x+1]=v; }
        while(1){ uint64_t key=part[nB];
          for(int a_=0;a_<na;a_++){ if(Akey[a_]!=key) continue; st_combo++;
            int nv[121]; memcpy(nv,val,sizeof nv); int ok=1;
            for(int x=0;x<nA;x++){ int t=SA[x]; int D=R[t]; const u8*e=pl_[D]->p[cand[t][Apos[a_][x]]]; for(int i=0;i<121;i++) nv[i]+=e[ci[D][i]]; }
            for(int x=0;x<nB;x++){ int t=SB[x]; int D=R[t]; const u8*e=pl_[D]->p[cand[t][Lc[t][idx[x]]]]; for(int i=0;i<121;i++) nv[i]+=e[ci[D][i]]; }
            for(int i=0;i<121;i++) if(nv[i]!=LO&&nv[i]!=HI){ok=0;break;}
            st_exact++;
            if(ok){ nsol++; printf("SOLUTION:"); for(int i=0;i<121;i++) if(nv[i]==LO) printf(" %d",i); printf("\n"); fflush(stdout); } }
          int x=nB-1; while(x>=0){ idx[x]++; if(idx[x]<nl[SB[x]]) break; idx[x]=0; x--; } if(x<0) break;
          for(int y=x;y<nB;y++){ uint64_t v=part[y]+cvn[SB[y]][Lc[SB[y]][idx[y]]]; uint64_t tt=v+ADD21; v-=((tt>>5)&ONES)*Q; part[y+1]=v; } } }
    }
  }
}
static void onalrm(int sg){ (void)sg; fprintf(stderr,"[prog %lds]",(long)clock()/CLOCKS_PER_SEC); for(int d=0;d<=12;d++) fprintf(stderr," %ld",nodes[d]); fprintf(stderr," | refute nodes %ld t %ld cells %ld combos %ld exact %ld cellok %ld",cnodes[12-NKD],st_t,st_cell,st_combo,st_exact,st_cellok); fprintf(stderr,"\n"); alarm(60); }
int main(int argc,char**argv){
  if(getenv("NPART")){NPART=atoi(getenv("NPART"));PART=getenv("PART")?atoi(getenv("PART")):0;}
  if(getenv("PROP")) PROP=atoi(getenv("PROP"));
  if(getenv("BND")) BND=atoi(getenv("BND"));
  if(getenv("COUNTONLY")) COUNTONLY=1;
  if(getenv("NARC")){ int n_=atoi(getenv("NARC")); LO=12*RR-n_-11; HI=LO+11; }
  if(getenv("CTRL")){ CTRL=getenv("CTRL"); FILE*f=fopen(CTRL,"r"); int n_; if(fscanf(f,"%d %d",&RR,&n_)!=2) return 1; fclose(f); LO=12*RR-n_-11; HI=LO+11; }
  for(int i=0;i<12;i++){ binom[i][0]=1; for(int k=1;k<=i;k++) binom[i][k]=(binom[i-1][k-1]+(k<=i-1?binom[i-1][k]:0))%Q; }
  for(int a=0;a<Q;a++){ pw[a][0]=1; for(int k=1;k<Q;k++) pw[a][k]=pw[a][k-1]*a%Q; }
  /* Vandermonde inverse by Gaussian elimination: V[c][j]=c^j, want b = V^{-1} e */
  { int A[Q][2*Q]; for(int c=0;c<Q;c++){ for(int j=0;j<Q;j++){ A[c][j]=(c==0&&j==0)?1:pw[c][j]; A[c][Q+j]=(c==j);} }
    for(int col=0;col<Q;col++){ int p=col; while(!A[p][col]) p++; for(int k=0;k<2*Q;k++){int t=A[p][k];A[p][k]=A[col][k];A[col][k]=t;}
      int iv=inv(A[col][col]); for(int k=0;k<2*Q;k++) A[col][k]=A[col][k]*iv%Q;
      for(int i=0;i<Q;i++) if(i!=col&&A[i][col]){int f=A[i][col]; for(int k=0;k<2*Q;k++) A[i][k]=md(A[i][k]-f*A[col][k]);} }
    for(int j=0;j<Q;j++) for(int c=0;c<Q;c++) VDM_INV[j][c]=A[j][Q+c]; }
  int k=0; for(int a=argc-1;a>=1;a--){ int D=atoi(argv[a]); dirs[k++]=D; inK[D]=1; } NKD=argc-1;
  for(int D=11;D>=0;D--) if(!inK[D]) dirs[k++]=D;
  for(int D=0;D<12;D++) slope_[D]=D;
  for(int D=0;D<12;D++) for(int x=0;x<Q;x++) for(int y=0;y<Q;y++) ci[D][x*Q+y]=(D==11)?x:md(y-D*x);
  for(int L=0;L<12;L++) buildfun(L);
  if(getenv("FLAG")) FLAG=1;
  if(FLAG) ktypes_init();
  for(int L=0;L<NKD;L++) mklev(L);
  csp_init();
  fprintf(stderr,"order:"); for(int L=0;L<NKD;L++) fprintf(stderr," %d(n=%d,kl=%d)",dirs[L],lev[L].n,lev[L].kl); fprintf(stderr,"\n");
  signal(SIGALRM,onalrm); alarm(60);
  int T1LO=0,T1HI=1; if(FLAG){ T1HI=nktypes; if(getenv("T1LO")) T1LO=atoi(getenv("T1LO")); if(getenv("T1HI")) T1HI=atoi(getenv("T1HI")); fprintf(stderr,"K types: %d (flag-max mode)\n",nktypes); }
  for(int t1=T1LO;t1<T1HI;t1++){ curT1=t1; if(FLAG){ printf("T1 %d [",t1); for(int c=0;c<Q;c++) printf("%d",ktypes[kt_ord[t1]][c]); printf("] size %d\n",ktsize[kt_ord[t1]]); fflush(stdout); }
  char pl[4096]; snprintf(pl,sizeof pl,"%s",getenv("PARTS")?getenv("PARTS"):""); char*tok=pl[0]?strtok(pl,","):NULL;
  do { if(tok) PART=atoi(tok); memset(nodes,0,sizeof nodes); memset(cnodes,0,sizeof cnodes); nsol=0; cnt1=0;
    int val[121]={0}; int S[Q][Q]; memset(S,0,sizeof S);
    rec(0,val,S);
    printf("D K-dirs:"); for(int a=1;a<argc;a++) printf(" %s",argv[a]); printf(" part %d/%d nodes:",PART,NPART); for(int d=0;d<=12;d++) printf(" %ld",nodes[d]); printf(" csp:"); for(int t=0;t<=12;t++) printf(" %ld",cnodes[t]); printf(" solutions: %ld\n",nsol); fflush(stdout);
  } while(tok&&(tok=strtok(NULL,",")));
  }
}
