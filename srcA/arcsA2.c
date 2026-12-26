/* Implementation A: projection search for a (45,5)-arc K in PG(2,11), line at infinity = a 5-secant.
   Excess e(L) = 5 - |L cap K|.  Through a point of K the 12 excesses add to 4, through any other point to 15.
   Directions: slope s=0..10 (lines y = s x + c, intercept c = y - s x) and 11 = vertical (x = c).
   The 5 directions in K (given on the command line) get affine excess vectors with entries <= 4 summing to 4;
   the 7 other directions get vectors with entries <= 5 summing to 15.  K exists iff at every affine point the
   12 chosen values add to 4 (point of K) or 15.
   Filter: the residual must lie (mod 11) in the span of the line indicators of the directions still open;
   tested with the annihilator of that span, reduced modulo the annihilator of the span of all 12 directions.
   Normalisation: first K direction under c -> lam*c+b (homotheties, translations), second under translations.
   usage: arcsA2 d1 d2 d3 d4 d5    (env NPART/PART splits the work on the first-level branches) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <signal.h>
#include <unistd.h>
#define Q 11
#define NP 121
typedef unsigned char u8;
static int LO=4, HI=15, RR=5; static char*CTRL=0;
static int ci_[12][NP], order[12], inK[12];
static long nodes[13], nsol=0; static int PART=0,NPART=1; static long bidx=0;

/* ---------- linear algebra mod 11 ---------- */
static int inv11(int a){ int r=1; for(int k=0;k<Q-2;k++) r=r*a%Q; return r; }
/* row-reduce rows (n x NP) in place; return rank; pivots in piv */
static int rref(int (*M)[NP],int n,int*piv){
  int r=0;
  for(int c=0;c<NP&&r<n;c++){ int p=-1; for(int i=r;i<n;i++) if(M[i][c]){p=i;break;} if(p<0) continue;
    if(p!=r) for(int k=0;k<NP;k++){int t=M[p][k];M[p][k]=M[r][k];M[r][k]=t;}
    int iv=inv11(M[r][c]); for(int k=0;k<NP;k++) M[r][k]=M[r][k]*iv%Q;
    for(int i=0;i<n;i++) if(i!=r&&M[i][c]){ int f=M[i][c]; for(int k=0;k<NP;k++) M[i][k]=((M[i][k]-f*M[r][k])%Q+Q)%Q; }
    piv[r]=c; r++; }
  return r;
}
/* annihilator (as rows) of the span of the given rows */
static int annih(int (*M)[NP],int n,int (*A)[NP]){
  int piv[NP]; int r=rref(M,n,piv); int isp[NP]={0}; for(int i=0;i<r;i++) isp[piv[i]]=1; int na=0;
  for(int f=0;f<NP;f++){ if(isp[f]) continue; for(int k=0;k<NP;k++) A[na][k]=0; A[na][f]=1; for(int i=0;i<r;i++) A[na][piv[i]]=(Q-M[i][f])%Q; na++; }
  return na;
}
static int (*keyrow[13])[NP]; static int klen[13];
static void buildkey(int L){ /* constraints on vectors of span12 so that they lie in span(order[L..11]) */
  static int M[NP*2][NP], A[NP][NP], A12[NP][NP], W[NP*2][NP]; int n=0;
  for(int t=L;t<12;t++){ int D=order[t]; for(int c=0;c<Q;c++){ for(int i=0;i<NP;i++) M[n][i]=(ci_[D][i]==c); n++; } }
  int na=annih(M,n,A);
  n=0; for(int D=0;D<12;D++) for(int c=0;c<Q;c++){ for(int i=0;i<NP;i++) M[n][i]=(ci_[D][i]==c); n++; }
  int n12=annih(M,n,A12);
  /* choose rows of A independent modulo rowspace(A12) */
  int w=0; for(int i=0;i<n12;i++){ memcpy(W[w],A12[i],sizeof(W[0])); w++; }
  int piv[NP]; int base=rref(W,w,piv); w=base;
  keyrow[L]=malloc(sizeof(int[NP])*(na+1)); klen[L]=0;
  for(int a=0;a<na;a++){ memcpy(W[w],A[a],sizeof(W[0])); int r=rref(W,w+1,piv); if(r>w){ memcpy(keyrow[L][klen[L]],A[a],sizeof(W[0])); klen[L]++; w=r; } else { /* dependent; restore */ }
    /* rebuild W as echelon basis of size w */ }
}
static u8 *kr8[13]; /* the same rows as bytes, padded to 128 columns (vectorisable dot products) */
static void mk8(int L){ kr8[L]=aligned_alloc(64,(size_t)(klen[L]+1)*128); memset(kr8[L],0,(size_t)(klen[L]+1)*128); for(int r=0;r<klen[L];r++) for(int i=0;i<NP;i++) kr8[L][r*128+i]=(u8)keyrow[L][r][i]; }
static inline void keyof(int L,const u8*v,u8*out){ for(int r=0;r<klen[L];r++){ const u8*a=kr8[L]+r*128; unsigned short s=0; for(int i=0;i<128;i++) s+=(unsigned short)(a[i]*v[i]); out[r]=s%Q; } }

/* ---------- domains ---------- */
typedef struct { int n,kl,bl; u8 (*p)[Q]; u8*key; int*bst; } Lev; /* bst: start index of each value of the first bl key bytes */
static Lev lev[12];
static u8 (*tmp)[Q]; static int ntmp,cap_;
static void push(const u8*v){ if(ntmp==cap_){cap_=cap_?2*cap_:1024; tmp=realloc(tmp,(size_t)cap_*Q);} memcpy(tmp[ntmp++],v,Q); }
static void comps(u8*v,int k,int rem,int mx){ if(k==Q){ if(!rem) push(v); return; } for(int x=0;x<=rem&&x<=mx;x++){ v[k]=x; comps(v,k+1,rem-x,mx);} }
static int KLc; static u8*KB;
static int kcmp(const void*a,const void*b){ return memcmp(KB+(size_t)(*(int*)a)*KLc,KB+(size_t)(*(int*)b)*KLc,KLc); }
static void mklevel(int L){
  int D=order[L]; ntmp=0; u8 v[Q];
  int isfull=0; if(getenv("FULL")){ char buf_[256]; strncpy(buf_,getenv("FULL"),255); buf_[255]=0; for(char*t=strtok(buf_,","); t; t=strtok(NULL,",")) if(atoi(t)==D) isfull=1; }
  if(CTRL&&!isfull){ FILE*f=fopen(CTRL,"r"); int r_,n_; if(fscanf(f,"%d %d",&r_,&n_)!=2) exit(1); for(int t=0;t<12;t++){ int DD,cnt; if(fscanf(f,"%d %d",&DD,&cnt)!=2) exit(1); for(int u=0;u<cnt;u++){ char s_[32]; if(fscanf(f,"%31s",s_)!=1) exit(1); if(DD==D){ for(int c=0;c<Q;c++) v[c]=s_[c]-'0'; push(v);} } } fclose(f); }
  else if(inK[D]) comps(v,0,LO,LO<RR-1?LO:RR-1); else comps(v,0,HI,RR);
  if(L<=1){ /* keep canonical representatives */ int m=0;
    for(int j=0;j<ntmp;j++){ u8 best[Q]; int first=1; for(int lam=1;lam<Q;lam++){ if(L==1&&lam>1) break; for(int b=0;b<Q;b++){ u8 w[Q]; for(int c=0;c<Q;c++) w[(lam*c+b)%Q]=tmp[j][c]; if(first||memcmp(w,best,Q)>0){memcpy(best,w,Q);first=0;} } }
      if(!memcmp(best,tmp[j],Q)) memcpy(tmp[m++],tmp[j],Q); } ntmp=m; }
  int kl=(L<11)?klen[L+1]:0; Lev*lv=&lev[L]; lv->n=ntmp; lv->kl=kl;
  u8*key=malloc((size_t)ntmp*(kl?kl:1)); u8 vv[128]={0};
  for(int j=0;j<ntmp;j++){ for(int i=0;i<NP;i++) vv[i]=tmp[j][ci_[D][i]]; if(kl) keyof(L+1,vv,key+(size_t)j*kl); }
  int*ix=malloc(sizeof(int)*ntmp); for(int j=0;j<ntmp;j++) ix[j]=j; KLc=kl; KB=key; if(kl) qsort(ix,ntmp,sizeof(int),kcmp);
  lv->p=malloc((size_t)ntmp*Q); lv->key=malloc((size_t)ntmp*(kl?kl:1));
  for(int j=0;j<ntmp;j++){ memcpy(lv->p[j],tmp[ix[j]],Q); if(kl) memcpy(lv->key+(size_t)j*kl,key+(size_t)ix[j]*kl,kl); }
  free(key); free(ix);
  lv->bl=kl<3?kl:3; int nbk=1; for(int t=0;t<lv->bl;t++) nbk*=Q; lv->bst=malloc(sizeof(int)*(nbk+1));
  { int j=0; for(int b=0;b<=nbk;b++){ while(j<ntmp){ int v=0; for(int t=0;t<lv->bl;t++) v=v*Q+lv->key[(size_t)j*kl+t]; if(v>=b) break; j++; } lv->bst[b]=j; } }
}
static int remcap[13];
static void rec(int d,const int*part){
  nodes[d]++;
  if(d==12){ for(int i=0;i<NP;i++) if(part[i]!=LO&&part[i]!=HI) return; nsol++;
    printf("SOLUTION affine points of K:"); for(int i=0;i<NP;i++) if(part[i]==LO) printf(" (%d,%d)",i/Q,i%Q); printf("\n"); fflush(stdout); return; }
  int D=order[d]; Lev*lv=&lev[d]; int a=0,b=lv->n,kl=lv->kl;
  if(kl){ u8 r[128]={0}; u8 want[NP]; for(int i=0;i<NP;i++) r[i]=(u8)(((LO-part[i])%Q+Q)%Q); keyof(d+1,r,want);
    { int v=0; for(int t=0;t<lv->bl;t++) v=v*Q+want[t]; a=lv->bst[v]; b=lv->bst[v+1]; } int bend=b;
    while(a<b){ int mid=(a+b)/2; if(memcmp(lv->key+(size_t)mid*kl,want,kl)<0) a=mid+1; else b=mid; } int lo_=a; b=bend;
    while(a<b){ int mid=(a+b)/2; if(memcmp(lv->key+(size_t)mid*kl,want,kl)<=0) a=mid+1; else b=mid; } b=a; a=lo_; }
  int np_[NP]; int cap=remcap[d+1];
  for(int j=a;j<b;j++){ const u8*pv=lv->p[j]; int ok=1;
    for(int i=0;i<NP;i++){ int x=part[i]+pv[ci_[D][i]]; if(x>HI||(x>LO&&x+cap<HI)){ok=0;break;} np_[i]=x; }
    if(!ok) continue;
    if(d==1){ long id=bidx++; if(id%NPART!=PART) continue; }
    if(d==11){ int z=1; for(int i=0;i<NP;i++) if(np_[i]!=LO&&np_[i]!=HI){z=0;break;} if(!z) continue; }
    rec(d+1,np_);
  }
}
static void onalrm(int s){ (void)s; fprintf(stderr,"[prog]"); for(int d=0;d<=12;d++) fprintf(stderr," %ld",nodes[d]); fprintf(stderr,"\n"); alarm(60); }
int main(int argc,char**argv){
  if(getenv("NPART")){NPART=atoi(getenv("NPART"));PART=getenv("PART")?atoi(getenv("PART")):0;}
  if(getenv("NARC")){ int n_=atoi(getenv("NARC")); LO=12*RR-n_-11; HI=LO+11; }
  if(getenv("CTRL")){ CTRL=getenv("CTRL"); FILE*f=fopen(CTRL,"r"); int n_; if(fscanf(f,"%d %d",&RR,&n_)!=2) return 1; fclose(f); LO=12*RR-n_-11; HI=LO+11; }
  for(int a=1;a<argc;a++) inK[atoi(argv[a])]=1;
  for(int D=0;D<12;D++) for(int x=0;x<Q;x++) for(int y=0;y<Q;y++){ int i=x*Q+y; ci_[D][i]= D==11? x : ((y-D*x)%Q+Q)%Q; }
  int k=0; for(int a=1;a<argc;a++) order[k++]=atoi(argv[a]); for(int D=0;D<12;D++) if(!inK[D]) order[k++]=D;
  for(int L=1;L<12;L++){ buildkey(L); mk8(L); }
  for(int L=0;L<12;L++) mklevel(L);
  for(int d=0;d<=12;d++){ int c=0; for(int t=d;t<12;t++) c+=inK[order[t]]?RR-1:RR; remcap[d]=c; }
  fprintf(stderr,"order:"); for(int L=0;L<12;L++) fprintf(stderr," %d(n=%d,kl=%d)",order[L],lev[L].n,lev[L].kl); fprintf(stderr,"\n");
  signal(SIGALRM,onalrm); alarm(60);
  /* env PARTS="p1,p2,..." runs several parts of NPART in one process (one summary line per part) */
  char pl[4096]; snprintf(pl,sizeof pl,"%s",getenv("PARTS")?getenv("PARTS"):""); char*tok=pl[0]?strtok(pl,","):NULL;
  do { if(tok) PART=atoi(tok); memset(nodes,0,sizeof nodes); nsol=0; bidx=0;
    int zero[NP]={0}; rec(0,zero);
    printf("K-directions:"); for(int a=1;a<argc;a++) printf(" %s",argv[a]); printf(" part %d/%d nodes:",PART,NPART); for(int d=0;d<=12;d++) printf(" %ld",nodes[d]); printf(" solutions: %ld\n",nsol); fflush(stdout);
  } while(tok&&(tok=strtok(NULL,",")));
  return 0;
}
