/* Implementation B (written separately from A): (45,5)-arc in PG(2,11), 5-secant at infinity.
   Same exact reformulation (excess e = 5 - |L cap K|; values per affine point must be 4 or 15),
   but the mod-11 filter is done on interpolation coefficients:
     e_D(c) = sum_{j=0}^{10} b_{D,j} c^j over F_11, and the function Q -> e_D(c_D(Q)) has degree-j part b_{D,j} l_D^j
     with l_D = y - s x (slope s) or x (vertical).  The sum over all 12 directions is constant mod 11 iff for every
     j = 1..10 the degree-j forms sum_D b_{D,j} l_D^j vanish.  With m directions still open, the degree-j part of the
     residual must lie in span{ l_D^j : D open }, which has codimension max(0, j+1-m) in the (j+1)-dim space of forms.
   Candidates of each level are stored in a hash table keyed by these functionals.
   Direction order differs from A: K directions in reverse order, then the outside directions in decreasing index.
   Normalisation: first chosen K direction under c -> lam*c + b, second under c -> c + b, keeping the
   lexicographically SMALLEST representative (A keeps the largest).
   usage: arcsB d1 d2 d3 d4 d5   (env NPART/PART split second-level branches) */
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
static long nodes[13], nsol=0; static int PART=0,NPART=1; static long cnt1=0;
static int binom[12][12], pw[Q][Q];
static int VDM_INV[Q][Q]; /* coefficients: b_j = sum_c VDM_INV[j][c] e(c) */
static int md(int a){ a%=Q; return a<0?a+Q:a; }
static int inv(int a){ for(int b=1;b<Q;b++) if(a*b%Q==1) return b; return 0; }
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
static void mklev(int L){
  int D=dirs[L]; nbuf=0; u8 v[Q];
  int isfull=0; if(getenv("FULL")){ char buf_[256]; strncpy(buf_,getenv("FULL"),255); buf_[255]=0; for(char*t=strtok(buf_,","); t; t=strtok(NULL,",")) if(atoi(t)==D) isfull=1; }
  if(CTRL&&!isfull){ FILE*f=fopen(CTRL,"r"); int r_,n_; if(fscanf(f,"%d %d",&r_,&n_)!=2) exit(1); for(int t=0;t<12;t++){ int DD,cnt; if(fscanf(f,"%d %d",&DD,&cnt)!=2) exit(1); for(int u=0;u<cnt;u++){ char s_[32]; if(fscanf(f,"%31s",s_)!=1) exit(1); if(DD==D){ for(int c=0;c<Q;c++) v[c]=s_[c]-'0'; push(v);} } } fclose(f); }
  else if(inK[D]) gen(v,0,LO,LO<RR-1?LO:RR-1); else gen(v,0,HI,RR);
  if(L<=1){ int m=0; for(int j=0;j<nbuf;j++){ int keep=1;
      for(int lam=1;lam<Q&&keep;lam++){ if(L==1&&lam>1) break; for(int b=0;b<Q;b++){ u8 w[Q]; for(int c=0;c<Q;c++) w[md(lam*c+b)]=buf[j][c]; if(memcmp(w,buf[j],Q)<0){keep=0;break;} } }
      if(keep) memcpy(buf[m++],buf[j],Q); } nbuf=m; }
  Lev*lv=&lev[L]; lv->n=nbuf; lv->p=malloc((size_t)nbuf*Q); memcpy(lv->p,buf,(size_t)nbuf*Q);
  lv->kl=nfun[L]; lv->key=malloc((size_t)nbuf*(lv->kl+1));
  lv->nb=1; while(lv->nb<2*nbuf) lv->nb<<=1; lv->head=malloc(sizeof(int)*lv->nb); lv->next=malloc(sizeof(int)*nbuf);
  for(int i=0;i<lv->nb;i++) lv->head[i]=-1;
  for(int j=0;j<nbuf;j++){ u8*k=lv->key+(size_t)j*(lv->kl+1); dkey(L,D,lv->p[j],k); uint64_t h=hkey(k,lv->kl)&(lv->nb-1); lv->next[j]=lv->head[h]; lv->head[h]=j; }
}
/* state: point values (x*11+y) and running sum of degree-j forms of the fixed directions */
static int ci[12][121];
static void rec(int d,const int*val,int (*S)[Q]){
  nodes[d]++;
  if(d==12){ for(int i=0;i<121;i++) if(val[i]!=LO&&val[i]!=HI) return; nsol++;
    printf("SOLUTION:"); for(int i=0;i<121;i++) if(val[i]==LO) printf(" %d",i); printf("\n"); fflush(stdout); return; }
  Lev*lv=&lev[d]; int D=dirs[d];
  u8 want[80]; for(int f=0;f<lv->kl;f++){ int j=fj[d][f]; int s=0; for(int a=0;a<=j;a++) s+=fr[d][f][a]*S[j][a]; want[f]=md(-s); }
  uint64_t h=hkey(want,lv->kl)&(lv->nb-1);
  int nv[121]; int S2[Q][Q];
  for(int j=lv->head[h];j>=0;j=lv->next[j]){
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
static void onalrm(int sg){ (void)sg; fprintf(stderr,"[prog %lds]",(long)clock()/CLOCKS_PER_SEC); for(int d=0;d<=12;d++) fprintf(stderr," %ld",nodes[d]); fprintf(stderr,"\n"); alarm(60); }
int main(int argc,char**argv){
  if(getenv("NPART")){NPART=atoi(getenv("NPART"));PART=getenv("PART")?atoi(getenv("PART")):0;}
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
  int k=0; for(int a=argc-1;a>=1;a--){ int D=atoi(argv[a]); dirs[k++]=D; inK[D]=1; }
  for(int D=11;D>=0;D--) if(!inK[D]) dirs[k++]=D;
  for(int D=0;D<12;D++) slope_[D]=D;
  for(int D=0;D<12;D++) for(int x=0;x<Q;x++) for(int y=0;y<Q;y++) ci[D][x*Q+y]=(D==11)?x:md(y-D*x);
  for(int L=0;L<12;L++) buildfun(L);
  for(int L=0;L<12;L++) mklev(L);
  fprintf(stderr,"order:"); for(int L=0;L<12;L++) fprintf(stderr," %d(n=%d,kl=%d)",dirs[L],lev[L].n,lev[L].kl); fprintf(stderr,"\n");
  signal(SIGALRM,onalrm); alarm(60);
  char pl[4096]; snprintf(pl,sizeof pl,"%s",getenv("PARTS")?getenv("PARTS"):""); char*tok=pl[0]?strtok(pl,","):NULL;
  do { if(tok) PART=atoi(tok); memset(nodes,0,sizeof nodes); nsol=0; cnt1=0;
    int val[121]={0}; int S[Q][Q]; memset(S,0,sizeof S);
    rec(0,val,S);
    printf("B K-dirs:"); for(int a=1;a<argc;a++) printf(" %s",argv[a]); printf(" part %d/%d nodes:",PART,NPART); for(int d=0;d<=12;d++) printf(" %ld",nodes[d]); printf(" solutions: %ld\n",nsol); fflush(stdout);
  } while(tok&&(tok=strtok(NULL,",")));
}
