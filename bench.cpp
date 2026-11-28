// bench.cpp -- three ways to evaluate  const(p) * W = sum_{sigma in Phi_p} (-1)^sigma prod_k E_k^{falling p}
//
//   A  "ver. 1":  run through all N! permutations, discard sigma(1) != 1, test T_k >= 0,
//                 evaluate the closed form for the survivors.
//   B  "ver. 2":  backtracking generator (positions filled from right to left, branch pruned
//                 when the running sum T_k < 0); closed form evaluated for every leaf.
//   C  deviation: same tree, but the deviation delta_k = rho(lambda(id - sigma))_k is carried
//                 along the branch, the test is delta_k <= v^m_k - p, and the leaf value is
//                 F(v^m - delta) read from a table of falling factorials.
//   D  = C with the partial products of F carried down the tree (one multiplication per node).
//   E  = B with E_k carried along the branch and the same table (no deviation vector).
//
// Usage: bench p variant [repeats]
// Prints: variant p seconds |Phi_p| (e_p - o_p) sign hex-magnitude-of-the-signed-sum
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <algorithm>
#include <chrono>
typedef uint64_t u64; typedef unsigned __int128 u128;
const int L = 9;                       // 576 bits
struct Big { u64 a[L]; };              // two's complement accumulator / unsigned magnitude
static inline void zero(Big &x){ memset(x.a,0,sizeof x.a); }
static inline void mulsmall(Big &x, u64 m){ u64 c=0; for(int i=0;i<L;i++){ u128 t=(u128)x.a[i]*m+c; x.a[i]=(u64)t; c=(u64)(t>>64);} }
static inline void addto(Big &s, const Big &x){ unsigned char c=0; for(int i=0;i<L;i++){ u128 t=(u128)s.a[i]+x.a[i]+c; s.a[i]=(u64)t; c=(unsigned char)(t>>64);} }
static inline void subfrom(Big &s, const Big &x){ unsigned char b=0; for(int i=0;i<L;i++){ u128 t=(u128)s.a[i]-x.a[i]-b; s.a[i]=(u64)t; b=(unsigned char)((t>>64)&1);} }

int p, N; Big S; u64 cnt; long long eo;
int vm[64]; u64 ff[4096];              // master vector, table E -> E^{falling p}

static inline u64 falling(int E){ u64 r=1; for(int t=0;t<p;t++) r*=(u64)(E-t); return r; }

// closed form for a complete permutation s[0..N-1] (values 1..N), evaluated from scratch
static inline void closedform(const int *s){
    Big c; zero(c); c.a[0]=1;
    int E=0;
    for(int k=1;k<=N-1;k++){ E += s[N-k]-1; if(k>1) E-=p; mulsmall(c, falling(E)); }
    int inv=0; for(int i=0;i<N;i++) for(int j=i+1;j<N;j++) inv += s[i]>s[j];
    if(inv&1){ subfrom(S,c); eo--; } else { addto(S,c); eo++; }
    cnt++;
}

// ---- A
void runA(){
    int s[64]; for(int i=0;i<N;i++) s[i]=i+1;
    do{
        if(s[0]!=1) continue;
        int T=0; bool ok=true;
        for(int k=1;k<=N-1;k++){ T += s[N-k]-1-p; if(T<0){ ok=false; break; } }
        if(ok) closedform(s);
    } while(std::next_permutation(s,s+N));
}
// ---- B
int sB[64];
void recB(int k, unsigned used, int T){          // k elements already placed at positions N-k+1..N
    if(k==N-1){ sB[0]=1; closedform(sB); return; }
    for(int R=2;R<=N;R++){ if(used>>R&1) continue;
        int T2=T+R-1-p; if(T2<0) continue;
        sB[N-1-k]=R; recB(k+1, used|1u<<R, T2); }
}
// ---- C
int dC[64];
void recC(int k, unsigned used, int delta, int par){
    if(k==N-1){
        Big c; zero(c); c.a[0]=1;
        for(int j=1;j<=N-1;j++) mulsmall(c, ff[vm[j]-dC[j]]);
        if(par){ subfrom(S,c); eo--; } else { addto(S,c); eo++; }
        cnt++; return; }
    for(int R=2;R<=N;R++){ if(used>>R&1) continue;
        int d2=delta+(N-k)-R;                    // position N-k receives R; identity has N-k there
        if(d2>vm[k+1]-p) continue;
        dC[k+1]=d2;
        recC(k+1, used|1u<<R, d2, par ^ (__builtin_popcount(used & ((1u<<R)-1))&1)); }
}
// ---- D
void recD(int k, unsigned used, int delta, int par, const Big &prod){
    if(k==N-1){ if(par){ subfrom(S,prod); eo--; } else { addto(S,prod); eo++; } cnt++; return; }
    for(int R=2;R<=N;R++){ if(used>>R&1) continue;
        int d2=delta+(N-k)-R;
        if(d2>vm[k+1]-p) continue;
        Big q=prod; mulsmall(q, ff[vm[k+1]-d2]);
        recD(k+1, used|1u<<R, d2, par ^ (__builtin_popcount(used & ((1u<<R)-1))&1), q); }
}
// ---- E
int eE[64];
void recE(int k, unsigned used, int Eprev, int par){
    if(k==N-1){
        Big c; zero(c); c.a[0]=1;
        for(int j=1;j<=N-1;j++) mulsmall(c, ff[eE[j]]);
        if(par){ subfrom(S,c); eo--; } else { addto(S,c); eo++; }
        cnt++; return; }
    for(int R=2;R<=N;R++){ if(used>>R&1) continue;
        int E2 = (k==0? R-1 : Eprev-p+R-1);
        if(E2<p) continue;
        eE[k+1]=E2;
        recE(k+1, used|1u<<R, E2, par ^ (__builtin_popcount(used & ((1u<<R)-1))&1)); }
}

int main(int argc,char**argv){
    p=atoi(argv[1]); N=2*p; char v=argv[2][0]; int reps= argc>3? atoi(argv[3]):1;
    for(int k=1;k<=N-1;k++) vm[k]=(k+1)*(2*p-k)/2;
    for(int E=p;E<=p*(p+1)/2;E++) ff[E]=falling(E);
    double best=1e300;
    for(int r=0;r<reps;r++){
        zero(S); cnt=0; eo=0;
        auto t0=std::chrono::steady_clock::now();
        if(v=='A') runA();
        else if(v=='B') recB(0,0,0);
        else if(v=='C') recC(0,0,0,0);
        else if(v=='D'){ Big one; zero(one); one.a[0]=1; recD(0,0,0,0,one); }
        else if(v=='E') recE(0,0,0,0);
        double sec=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
        if(sec<best) best=sec;
    }
    bool neg = S.a[L-1]>>63;
    if(neg){ Big z; zero(z); subfrom(z,S); S=z; }
    printf("%c %d %.6f %llu %lld %c ",v,p,best,(unsigned long long)cnt,eo,neg?'-':'+');
    for(int i=L-1;i>=0;i--) printf("%016llx",(unsigned long long)S.a[i]);
    printf("\n");
    return 0;
}
