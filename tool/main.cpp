#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <string>
#include <unordered_set>
#include <vector>

using namespace std;

struct Seq { string name, s; };
struct Col { array<int,26> n{}; int occ=0; };
struct Profile {
  vector<string> row;
  vector<int> id;
  vector<vector<int>> pos;
  vector<Col> col;
  int nrow() const { return (int)row.size(); }
  int width() const { return (int)col.size(); }
};

static char to_caps(char c) {
  return (c>='a'&&c<='z')?(char)(c-'a'+'A'):c;
}
static int aa(char c) {
  c=to_caps(c);
  if(c>='A'&&c<='Z') return c-'A';
  return 23; // unknowns are treated as a weakly matching residue
}

static vector<Seq> read_fasta(const string &fn) {
  ifstream f(fn);
  vector<Seq> a; string line;
  while(getline(f,line)) {
    if(!line.empty() && line.back()=='\r') line.pop_back();
    if(line.empty()) continue;
    if(line[0]=='>') {
      string h=line.substr(1), id;
      for(char c:h) { if(c==' '||c=='\t'||c==',') break; id+=c; }
      a.push_back({id,{}});
    } else if(!a.empty()) {
      for(char c:line) if(!isspace((unsigned char)c) && c!='-' && c!='.' && c!='~')
        a.back().s.push_back(to_caps(c));
    }
  }
  return a;
}

static Profile singleton(const string &s, int id=-1) {
  Profile p; p.row={s}; p.id={id}; p.pos.resize(1); p.pos[0].resize(s.size());
  iota(p.pos[0].begin(),p.pos[0].end(),0); p.col.resize(s.size());
  for(size_t i=0;i<s.size();++i) { int x=aa(s[i]); p.col[i].n[x]++; p.col[i].occ=1; }
  return p;
}

// BLOSUM62, in the conventional A..Z indexing. The uncommon letters are
// deliberately conservative; X can match any residue weakly.
static int sub[26][26];
struct Consistency {
  int n=0;
  vector<unordered_set<uint64_t>> hit;
};
static const Consistency *g_cons=nullptr;
static void init_sub() {
  for(int i=0;i<26;i++) for(int j=0;j<26;j++) sub[i][j]=-2;
  const string letters="ARNDCQEGHILKMFPSTWYV";
  const int b[20][20]={
  {4,-1,-2,-2,0,-1,-1,0,-2,-1,-1,-1,-1,-2,-1,1,0,-3,-2,0},
  {-1,5,0,-2,-3,1,0,-2,0,-3,2,-1,-2,-3,-2,-1,-1,-3,-2,-3},
  {-2,0,6,1,-3,0,0,0,1,-3,0,-2,-3,-2,-2,1,0,-4,-2,-3},
  {-2,-2,1,6,-3,0,2,-1,-1,-4,-1,-3,-3,-1,-1,0,-1,-4,-3,-3},
  {0,-3,-3,-3,9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1},
  {-1,1,0,0,-3,5,2,-2,0,-3,1,0,-2,0,-1,0,-1,-2,-1,-2},
  {-1,0,0,2,-4,2,5,-2,0,-3,1,0,-2,0,-1,0,-1,-3,-2,-2},
  {0,-2,0,-1,-3,-2,-2,6,-2,-4,-2,-3,-2,-2,-2,0,-2,-3,-3,-3},
  {-2,0,1,-1,-3,0,0,-2,8,-3,-1,-2,-1,-2,-2,-1,-1,-2,2,-3},
  {-1,-3,-3,-4,-1,-3,-3,-4,-3,4,2,-3,1,0,-3,-2,-1,-3,-1,3},
  {-1,2,0,-1,-1,1,1,-2,-1,2,4,-2,2,0,-3,-2,-1,-2,-1,1},
  {-1,-1,-2,-3,-3,0,0,-3,-2,-3,-2,7,-2,-1,-2,-1,-1,-1,-2,-3},
  {-1,-2,-3,-3,-1,-2,-2,-2,-1,1,2,-2,5,0,-2,-1,-1,-1,-1,1},
  {-2,-3,-2,-1,-2,0,0,-2,-2,0,0,-1,0,6,-4,0,-2,1,3,-1},
  {-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-2,-2,-4,7,-1,-1,-4,-3,-2},
  {1,-1,1,0,-1,0,0,0,-1,-2,-2,-1,-1,0,-1,4,1,-3,-2,-2},
  {0,-1,0,-1,-1,-1,-1,-2,-1,-1,-1,-1,-1,-2,-1,1,5,-2,-2,0},
  {-3,-3,-4,-4,-2,-2,-3,-3,-2,-3,-2,-1,-1,1,-4,-3,-2,11,2,-3},
  {-2,-2,-2,-3,-2,-1,-2,-3,2,-1,-1,-2,-1,3,-3,-2,-2,2,7,-1},
  {0,-3,-3,-3,-1,-2,-2,-3,-3,3,1,-3,1,-1,-2,-2,0,-3,-1,4} };
  for(int i=0;i<20;i++) for(int j=0;j<20;j++) sub[letters[i]-'A'][letters[j]-'A']=b[i][j];
  for(int j=0;j<26;j++) sub[23][j]=sub[j][23]=-1;
  sub[23][23]=1;
}

static inline int pscore(const Profile &A, int ia, const Profile &B, int ib) {
  const Col &a=A.col[ia], &b=B.col[ib]; int na=A.nrow(), nb=B.nrow();
  if(!a.occ || !b.occ) return 0;
  int z=0;
  for(int i=0;i<26;i++) if(a.n[i]) for(int j=0;j<26;j++) if(b.n[j]) z += a.n[i]*b.n[j]*sub[i][j];
  // Average residue-residue score, lightly downweighted for sparse columns.
  double fa=(double)a.occ/na, fb=(double)b.occ/nb;
  double sparse=sqrt(fa*fb);
  int ca=max_element(a.n.begin(),a.n.end())-a.n.begin(), cb=max_element(b.n.begin(),b.n.end())-b.n.begin();
  double bonus=(ca==cb ? 3.0 : 0.0)*sparse;
  double column_gaps=fa*(1.0-fb)+(1.0-fa)*fb;
  double consistency=0;
  if(g_cons && a.occ && b.occ) {
    int hit=0;
    for(int ra=0;ra<na;ra++) if(A.pos[ra][ia]>=0)
      for(int rb=0;rb<nb;rb++) if(B.pos[rb][ib]>=0) {
        int x=A.id[ra], y=B.id[rb]; uint64_t key=0; const unordered_set<uint64_t> *set=nullptr;
        if(x<y) { key=((uint64_t)(uint32_t)A.pos[ra][ia]<<32)|(uint32_t)B.pos[rb][ib]; set=&g_cons->hit[x*g_cons->n+y]; }
        else if(y<x) { key=((uint64_t)(uint32_t)B.pos[rb][ib]<<32)|(uint32_t)A.pos[ra][ia]; set=&g_cons->hit[y*g_cons->n+x]; }
        if(set && set->count(key)) ++hit;
      }
    consistency=2.0*(double)hit/(a.occ*b.occ)*sparse;
  }
  return (int)llround((double)z/(a.occ*b.occ)*sparse*2.0+bonus-2.0*column_gaps+consistency);
}

static inline int gapcost(const Col &a, int na, bool opening) {
  double f=(double)a.occ/na;
  // The linear extension is intentionally cheap: long terminal and domain
  // insertions should not drag the conserved blocks apart.
  return (int)llround(-(opening ? 9.0 : 1.0)*f*2.0);
}

// Align two profiles with affine profile gaps. A path is encoded as 0=diag,
// 1=consume A, 2=consume B.
// mode: 0 global, 1 overlap (terminal gaps free), 2 local core plus free
// prefix/suffix.  Local mode is used for the first remote pair and for
// leave-one-out attachment of an outlier.
static Profile merge_profile(const Profile &A, const Profile &B, int mode=0) {
  int n=A.width(), m=B.width(), na=A.nrow(), nb=B.nrow();
  const int NEG=-1000000000;
  size_t sz=(size_t)(n+1)*(m+1);
  vector<int> M(sz,NEG), X(sz,NEG), Y(sz,NEG);
  vector<unsigned char> dM(sz), dX(sz), dY(sz);
  auto ix=[&](int i,int j)->size_t { return (size_t)i*(m+1)+j; };
  M[0]=0;
  for(int i=1;i<=n;i++) {
    if(mode==2) M[ix(i,0)]=X[ix(i,0)]=Y[ix(i,0)]=0;
    else X[ix(i,0)]= mode==1?0:(i==1?gapcost(A.col[i-1],na,true):X[ix(i-1,0)]+gapcost(A.col[i-1],na,false));
    dX[ix(i,0)]=(i==1?0:1);
  }
  for(int j=1;j<=m;j++) {
    if(mode==2) M[ix(0,j)]=X[ix(0,j)]=Y[ix(0,j)]=0;
    else Y[ix(0,j)]= mode==1?0:(j==1?gapcost(B.col[j-1],nb,true):Y[ix(0,j-1)]+gapcost(B.col[j-1],nb,false));
    dY[ix(0,j)]=(j==1?0:2);
  }
  int best_local=0, best_i=0,best_j=0,best_state=0;
  for(int i=1;i<=n;i++) for(int j=1;j<=m;j++) {
    size_t q=ix(i,j), qd=ix(i-1,j-1), qx=ix(i-1,j), qy=ix(i,j-1);
    int best=M[qd]; unsigned char bd=0;
    if(X[qd]>best) best=X[qd],bd=1;
    if(Y[qd]>best) best=Y[qd],bd=2;
    M[q]=best+pscore(A,i-1,B,j-1); dM[q]=bd;
    if(mode==2 && M[q]<0) M[q]=0,dM[q]=3;
    int go=(mode==1&&j==m?0:gapcost(A.col[i-1],na,true)), ge=(mode==1&&j==m?0:gapcost(A.col[i-1],na,false));
    best=X[qx]+ge; bd=1;
    if(M[qx]+go>best) best=M[qx]+go,bd=0;
    if(Y[qx]+go>best) best=Y[qx]+go,bd=2;
    X[q]=best; dX[q]=bd; if(mode==2 && X[q]<0) X[q]=0;
    go=(mode==1&&i==n?0:gapcost(B.col[j-1],nb,true)); ge=(mode==1&&i==n?0:gapcost(B.col[j-1],nb,false));
    best=Y[qy]+ge; bd=2;
    if(M[qy]+go>best) best=M[qy]+go,bd=0;
    if(X[qy]+go>best) best=X[qy]+go,bd=1;
    Y[q]=best; dY[q]=bd; if(mode==2 && Y[q]<0) Y[q]=0;
    if(mode==2 && M[q]>best_local) best_local=M[q],best_i=i,best_j=j,best_state=0;
    if(mode==2 && X[q]>best_local) best_local=X[q],best_i=i,best_j=j,best_state=1;
    if(mode==2 && Y[q]>best_local) best_local=Y[q],best_i=i,best_j=j,best_state=2;
  }
  int i=(mode==2?best_i:n),j=(mode==2?best_j:m),state=(mode==2?best_state:0);
  if(mode!=2) { if(X[ix(n,m)]>M[ix(n,m)]) state=1; if(Y[ix(n,m)]>(state==1?X[ix(n,m)]:M[ix(n,m)])) state=2; }
  int end_i=i,end_j=j;
  vector<unsigned char> path;
  while(i||j) {
    if(mode==2 && ((state==0?M[ix(i,j)]:(state==1?X[ix(i,j)]:Y[ix(i,j)]))<=0)) break;
    if(state==0) { path.push_back(0); unsigned char t=dM[ix(i,j)]; --i;--j;state=t; }
    else if(state==1) { path.push_back(1); unsigned char t=dX[ix(i,j)]; --i;state=t==0?0:(t==2?2:1); }
    else { path.push_back(2); unsigned char t=dY[ix(i,j)]; --j;state=t==0?0:(t==1?1:2); }
  }
  reverse(path.begin(),path.end());
  if(mode==2) {
    vector<unsigned char> full;
    full.insert(full.end(),i,1); full.insert(full.end(),j,2);
    full.insert(full.end(),path.begin(),path.end());
    full.insert(full.end(),n-end_i,1); full.insert(full.end(),m-end_j,2);
    path.swap(full);
  }
  Profile C; C.row.resize(na+nb); C.pos.resize(na+nb); C.col.reserve(path.size());
  C.id=A.id; C.id.insert(C.id.end(),B.id.begin(),B.id.end());
  int ia=0,ib=0;
  for(unsigned char z:path) {
    Col c;
    if(z==0) {
      for(int r=0;r<na;r++) { char x=A.row[r][ia]; C.row[r]+=x; C.pos[r].push_back(A.pos[r][ia]); if(x!='-') c.n[aa(x)]++,c.occ++; }
      for(int r=0;r<nb;r++) { char x=B.row[r][ib]; C.row[na+r]+=x; C.pos[na+r].push_back(B.pos[r][ib]); if(x!='-') c.n[aa(x)]++,c.occ++; }
      ++ia;++ib;
    } else if(z==1) {
      for(int r=0;r<na;r++) { char x=A.row[r][ia]; C.row[r]+=x; C.pos[r].push_back(A.pos[r][ia]); if(x!='-') c.n[aa(x)]++,c.occ++; }
      for(int r=0;r<nb;r++) { C.row[na+r]+='-'; C.pos[na+r].push_back(-1); } ++ia;
    } else {
      for(int r=0;r<na;r++) { C.row[r]+='-'; C.pos[r].push_back(-1); }
      for(int r=0;r<nb;r++) { char x=B.row[r][ib]; C.row[na+r]+=x; C.pos[na+r].push_back(B.pos[r][ib]); if(x!='-') c.n[aa(x)]++,c.occ++; }
      ++ib;
    }
    C.col.push_back(c);
  }
  return C;
}

static Consistency make_consistency(const vector<Seq> &s) {
  Consistency c; c.n=s.size(); c.hit.resize(c.n*c.n);
  for(int i=0;i<c.n;i++) for(int j=i+1;j<c.n;j++) {
    Profile q=merge_profile(singleton(s[i].s,i),singleton(s[j].s,j),2);
    for(int k=0;k<q.width();k++) if(q.pos[0][k]>=0 && q.pos[1][k]>=0)
      c.hit[i*c.n+j].insert(((uint64_t)(uint32_t)q.pos[0][k]<<32)|(uint32_t)q.pos[1][k]);
  }
  return c;
}

static uint64_t hmer(const string &s,int p,int k) {
  uint64_t x=1469598103934665603ULL;
  for(int q=0;q<k;q++) x=(x^((unsigned char)s[p+q]))*1099511628211ULL;
  return x;
}
static double distance_kmer(const string &a,const string &b) {
  int k=3;
  unordered_set<uint64_t> x,y;
  if((int)a.size()<k || (int)b.size()<k) return 1.0;
  for(int i=0;i+k<=(int)a.size();i++) x.insert(hmer(a,i,k));
  for(int i=0;i+k<=(int)b.size();i++) y.insert(hmer(b,i,k));
  int common=0; for(auto z:x) if(y.count(z)) common++;
  double j=(double)common/(x.size()+y.size()-common+1e-9);
  // A small length term breaks ties among unrelated-looking very divergent
  // sequences without overwhelming shared conserved seeds.
  double lr=fabs(log((double)a.size()/b.size()));
  return 1.0-j+0.04*min(2.0,lr);
}

// A Smith-Waterman score is a much better guide signal than word overlap for
// remote proteins with long extensions.  It is used selectively (all pairs
// in small families, and the closest word-neighbours in large ones).
static int local_score(const string &a,const string &b) {
  int n=a.size(),m=b.size(), best=0;
  vector<int> pm(m+1),px(m+1),py(m+1), cm(m+1),cx(m+1),cy(m+1);
  for(int i=1;i<=n;i++) {
    cm[0]=cx[0]=cy[0]=0;
    for(int j=1;j<=m;j++) {
      int q=max({0,pm[j-1],px[j-1],py[j-1]})+sub[aa(a[i-1])][aa(b[j-1])];
      cm[j]=max(0,q);
      cx[j]=max({0,px[j]-1,pm[j]-10,py[j]-10});
      cy[j]=max({0,cy[j-1]-1,cm[j-1]-10,cx[j-1]-10});
      best=max({best,cm[j],cx[j],cy[j]});
    }
    pm.swap(cm); px.swap(cx); py.swap(cy);
  }
  return best;
}
static double distance_guide(const string &a,const string &b,bool use_local) {
  double dk=distance_kmer(a,b);
  if(!use_local) return dk;
  int z=local_score(a,b);
  // Approximate self-score uses the typical four-point match.  Geometric
  // length normalization keeps a short conserved block meaningful in a long
  // multidomain sequence.
  double sim=max(0.0,min(0.95,(double)z/(4.0*sqrt((double)a.size()*b.size()))));
  double word=max(0.0,1.0-dk);
  return 1.0-(0.82*sim+0.18*word);
}

struct Node { Profile p; vector<int> leaves; };
static Profile progressive(const vector<Seq> &seqs, bool local_guide=true, bool nj_guide=false) {
  int N=seqs.size();
  vector<vector<double>> d(N,vector<double>(N));
  for(int i=0;i<N;i++) for(int j=0;j<i;j++) {
    bool use=local_guide && (N<=40);
    if(!use) {
      // The expensive local calculation is reserved for word-neighbours.
      // This still gives a useful metric for the divergent tail of large
      // families while keeping quadratic guide construction bounded.
      double dk=distance_kmer(seqs[i].s,seqs[j].s);
      use=(dk<0.88);
    }
    d[i][j]=d[j][i]=distance_guide(seqs[i].s,seqs[j].s,use);
  }
  vector<Node> c; c.reserve(N);
  vector<vector<double>> cd;
  cd=d;
  for(int i=0;i<N;i++) c.push_back({singleton(seqs[i].s,i),{i}});
  while(c.size()>1) {
    int bi=0,bj=1; double bd=numeric_limits<double>::infinity();
    if(nj_guide) {
      int k=c.size(); vector<double> sum(k);
      for(int x=0;x<k;x++) sum[x]=accumulate(cd[x].begin(),cd[x].end(),0.0);
      for(int x=0;x<k;x++) for(int y=0;y<x;y++) { double z=(k-2)*cd[x][y]-sum[x]-sum[y]; if(z<bd) bd=z,bi=x,bj=y; }
      bd=cd[bi][bj];
    } else {
      for(int i=0;i<(int)c.size();i++) for(int j=0;j<i;j++) {
        double z=0; int nn=0; for(int x:c[i].leaves) for(int y:c[j].leaves) z+=d[x][y],nn++;
        z/=nn; if(z<bd) bd=z,bi=i,bj=j;
      }
    }
    if(bi<bj) swap(bi,bj);
    bool pair_overlap=(c[bi].p.nrow()==1 && c[bj].p.nrow()==1);
    bool pair_local=pair_overlap && fabs(log((double)seqs[c[bi].leaves[0]].s.size()/seqs[c[bj].leaves[0]].s.size()))>0.45;
    Node q; q.p=merge_profile(c[bi].p,c[bj].p,pair_local?2:(pair_overlap?1:0)); q.leaves=c[bi].leaves; q.leaves.insert(q.leaves.end(),c[bj].leaves.begin(),c[bj].leaves.end());
    vector<int> keep; for(int z=0;z<(int)c.size();z++) if(z!=bi&&z!=bj) keep.push_back(z);
    vector<vector<double>> nd(keep.size()+1,vector<double>(keep.size()+1));
    for(int x=0;x<(int)keep.size();x++) for(int y=0;y<x;y++) nd[x][y]=nd[y][x]=cd[keep[x]][keep[y]];
    for(int x=0;x<(int)keep.size();x++) {
      double z;
      if(nj_guide) z=0.5*(cd[bi][keep[x]]+cd[bj][keep[x]]-cd[bi][bj]);
      else z=((double)c[bi].leaves.size()*cd[bi][keep[x]]+c[bj].leaves.size()*cd[bj][keep[x]])/(c[bi].leaves.size()+c[bj].leaves.size());
      nd[x].back()=nd.back()[x]=max(0.0,z);
    }
    vector<Node> nc; nc.reserve(keep.size()+1);
    for(int x:keep) nc.push_back(move(c[x]));
    nc.push_back(move(q)); c.swap(nc); cd.swap(nd);
  }
  return move(c[0].p);
}

static long long alignment_score(const Profile &p) {
  int n=p.nrow(), L=p.width(); long long z=0;
  // Consensus-weighted SP score; this is only used to decide refinement moves.
  for(int c=0;c<L;c++) {
    const Col &x=p.col[c];
    for(int i=0;i<26;i++) for(int j=i;j<26;j++) if(x.n[i]&&x.n[j]) {
      long long k=(long long)x.n[i]*x.n[j]-(i==j?x.n[i]:0);
      if(i==j) z+=k/2*sub[i][j]; else z+=k*sub[i][j];
    }
    int occ=x.occ; if(occ && occ<n) z-= (long long)(n-occ)*occ*2;
  }
  return z;
}

// A leave-one-out pass is useful for terminal extensions and for sequences
// that were attached to the guide tree before their true profile was formed.
static void refine_single(Profile &p, int passes) {
  if(p.nrow()<4) return;
  for(int pass=0;pass<passes;pass++) {
    bool any=false;
    for(int who=0;who<p.nrow();who++) {
      Profile rest; rest.row.reserve(p.nrow()-1); rest.id.reserve(p.nrow()-1);
      rest.pos.reserve(p.nrow()-1);
      for(int r=0;r<p.nrow();r++) if(r!=who) { rest.row.push_back(p.row[r]); rest.id.push_back(p.id[r]); rest.pos.push_back(p.pos[r]); }
      // Recompute columns of the leave-one-out profile.
      rest.col.resize(p.width());
      for(int c=0;c<p.width();c++) { Col q; for(int r=0;r<(int)rest.row.size();r++){char x=rest.row[r][c];if(x!='-')q.n[aa(x)]++,q.occ++;} rest.col[c]=q; }
      Profile one=singleton(string(1,p.row[who][0]),p.id[who]);
      one.row[0].clear(); one.pos[0].clear();
      for(int c=0;c<(int)p.row[who].size();c++) if(p.row[who][c]!='-') { one.row[0]+=p.row[who][c]; one.pos[0].push_back(p.pos[who][c]); }
      one.col.clear(); one.col.resize(one.row[0].size()); for(int c=0;c<(int)one.row[0].size();c++){one.col[c].n[aa(one.row[0][c])]++;one.col[c].occ=1;}
      Profile merged=merge_profile(rest,one,0);
      Profile overlap=merge_profile(rest,one,1);
      long long old=alignment_score(p), neu=alignment_score(merged), ov=alignment_score(overlap);
      if(ov>neu) merged=move(overlap),neu=ov;
      if(neu>old) {
        // merge ordering is [all rest rows, who]; restore original row order
        string nr; int rr=0; vector<vector<int>> np(p.nrow());
        for(int r=0;r<p.nrow();r++) {
          if(r==who) { nr=merged.row.back(); np[r]=merged.pos.back(); }
          else { nr=merged.row[rr]; np[r]=merged.pos[rr++]; }
          p.row[r]=nr;
        }
        p.pos.swap(np); p.col=move(merged.col); any=true;
      }
    }
    if(!any) break;
  }
}

static Profile subprofile(const Profile &p, const vector<int> &which) {
  Profile q; q.row.reserve(which.size()); q.id.reserve(which.size()); q.pos.reserve(which.size());
  for(int r:which) { q.row.push_back(p.row[r]); q.id.push_back(p.id[r]); q.pos.push_back(p.pos[r]); }
  q.col.resize(p.width());
  for(int c=0;c<p.width();c++) {
    Col x;
    for(int r=0;r<(int)q.row.size();r++) if(q.row[r][c]!='-') x.n[aa(q.row[r][c])]++,x.occ++;
    q.col[c]=x;
  }
  return q;
}

static void refine_splits(Profile &p, int rounds) {
  int n=p.nrow();
  if(n<6) return;
  uint32_t seed=0x9e3779b9u;
  for(int it=0;it<rounds;it++) {
    vector<int> a,b;
    for(int r=0;r<n;r++) {
      // Several balanced, reproducible partitions expose different early
      // guide-tree mistakes without relying on any hidden reference.
      uint32_t x=(uint32_t)(p.id[r]+1)*2654435761u + seed;
      bool left = (it==0 ? (r&1) : ((x>>((it-1)%23))&1));
      (left?a:b).push_back(r);
    }
    if(a.empty()||b.empty()) continue;
    Profile A=subprofile(p,a), B=subprofile(p,b);
    Profile q=merge_profile(A,B,0);
    long long old=alignment_score(p), neu=alignment_score(q);
    if(neu<=old) continue;
    vector<string> nr(n); vector<int> pos(n,-1);
    for(int r=0;r<(int)q.id.size();r++) if(q.id[r]>=0 && q.id[r]<(int)pos.size()) pos[q.id[r]]=r;
    for(int r=0;r<n;r++) nr[r]=q.row[pos[p.id[r]]];
    vector<vector<int>> np(n); for(int r=0;r<n;r++) np[r]=q.pos[pos[p.id[r]]];
    p.row.swap(nr); p.pos.swap(np); p.col.swap(q.col);
  }
}

// A fixed-centre construction is a useful independent hypothesis for remote
// families.  Every sequence is aligned locally to the same centre, so later
// profile merges cannot move an already established core register.  Residues
// not paired to a centre residue are retained as unscored insertion tracks.
static Profile center_star(const vector<Seq> &s, int forced=-1) {
  int n=s.size(), cen=0;
  vector<vector<int>> ls(n,vector<int>(n));
  vector<int> total(n);
  for(int i=0;i<n;i++) for(int j=0;j<i;j++) {
    int z=local_score(s[i].s,s[j].s); ls[i][j]=ls[j][i]=z;
    total[i]+=z; total[j]+=z;
  }
  cen=(forced>=0 && forced<n)?forced:(int)(max_element(total.begin(),total.end())-total.begin());
  int L=s[cen].s.size();
  vector<vector<char>> anch(n,vector<char>(L,'-'));
  vector<vector<string>> ins(n,vector<string>(L+1));
  anch[cen]=vector<char>(s[cen].s.begin(),s[cen].s.end());
  for(int q=0;q<n;q++) if(q!=cen) {
    Profile pair=merge_profile(singleton(s[cen].s,cen),singleton(s[q].s,q),2);
    const string &a=pair.row[0], &b=pair.row[1];
    int cp=0;
    for(size_t k=0;k<a.size();k++) {
      bool hasc=a[k]!='-', hasb=b[k]!='-';
      if(hasb) {
        if(hasc && cp<L) anch[q][cp]=b[k];
        else ins[q][min(cp,L)]+=b[k];
      }
      if(hasc) ++cp;
    }
  }
  int W=0;
  for(int k=0;k<=L;k++) { int mx=0; for(int q=0;q<n;q++) mx=max(mx,(int)ins[q][k].size()); W+=mx+(k<L?1:0); }
  Profile p; p.row.assign(n,string()); p.id.resize(n); p.pos.resize(n);
  for(int q=0;q<n;q++) {
    p.id[q]=q; p.row[q].reserve(W); p.pos[q].reserve(W);
    int ord=0;
    for(int k=0;k<=L;k++) {
      int mx=0; for(int z=0;z<n;z++) mx=max(mx,(int)ins[z][k].size());
      p.row[q]+=ins[q][k]; p.row[q]+=string(mx-ins[q][k].size(),'-');
      for(int z=0;z<mx;z++) p.pos[q].push_back(z<(int)ins[q][k].size()?ord++:-1);
      if(k<L) { p.row[q]+=anch[q][k]; p.pos[q].push_back(anch[q][k]!='-'?ord++:-1); }
    }
  }
  p.col.resize(W);
  for(int k=0;k<W;k++) { Col c; for(int q=0;q<n;q++) if(p.row[q][k]!='-') c.n[aa(p.row[q][k])]++,c.occ++; p.col[k]=c; }
  return p;
}

static void write_fasta(const string &fn,const vector<Seq> &in,const Profile &p) {
  ofstream f(fn);
  vector<int> at(in.size());
  for(int r=0;r<(int)p.id.size();r++) if(p.id[r]>=0 && p.id[r]<(int)in.size()) at[p.id[r]]=r;
  for(int i=0;i<(int)in.size();i++) { f<<">"<<in[i].name<<"\n"; const string &s=p.row[at[i]]; for(size_t k=0;k<s.size();k+=80) f<<s.substr(k,80)<<"\n"; }
}

int main(int argc,char **argv) {
  if(argc<3) return 2;
  init_sub();
  vector<Seq> in=read_fasta(argv[1]); if(in.empty()) return 3;
  Profile p=progressive(in);
  if(in.size()<=20) {
    Profile cs=center_star(in);
    long long cs_score=alignment_score(cs);
    if(cs_score>alignment_score(p)) p=move(cs);
  }
  refine_single(p, 2);
  refine_splits(p, 0);
  write_fasta(argv[2],in,p);
  return 0;
}
