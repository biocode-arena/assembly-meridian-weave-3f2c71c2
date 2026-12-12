#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <climits>
#include <functional>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <omp.h>
#include <parallel/algorithm>
#include <unistd.h>
#include <sched.h>
using namespace std;
using U128=__uint128_t;
static int THREADS=8;
static string STREAM;
static auto T0=chrono::steady_clock::now();
void logmsg(const string&s){cerr<<"["<<int(chrono::duration<double>(chrono::steady_clock::now()-T0).count())<<"s] "<<s<<"\n";}
uint64_t mix64(uint64_t x){x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;return x^(x>>31);}
int nt(char c){switch(c){case 'A':case 'a':return 0;case 'C':case 'c':return 1;case 'G':case 'g':return 2;case 'T':case 't':return 3;default:return -1;}}
string rc(const string&s){string r(s.size(),'N');for(size_t i=0;i<s.size();++i){int b=nt(s[i]);r[s.size()-1-i]=b<0?'N':"TGCA"[b];}return r;}
uint64_t rev64(uint64_t x,int k){uint64_t y=0;for(int i=0;i<k;++i){y=(y<<2)|(3-(x&3));x>>=2;}return y;}
U128 rev128(U128 x,int k){U128 y=0;for(int i=0;i<k;++i){y=(y<<2)|(3-int(x&3));x>>=2;}return y;}
string decode(uint64_t x,int k){string s(k,'A');for(int i=k-1;i>=0;--i){s[i]="ACGT"[x&3];x>>=2;}return s;}
string quote(const string&s){string r="'";for(char c:s)r+=c=='\''?"'\\''":string(1,c);return r+"'";}
struct Fastx{
 FILE*f=nullptr;bool pipe=false;array<char,1<<20>buf;size_t p=0,n=0;string pending;
 Fastx(const string&fn){if(fn.size()>3&&fn.substr(fn.size()-3)==".gz"){string c="python3 "+quote(STREAM)+" "+quote(fn);f=popen(c.c_str(),"r");pipe=true;}else f=fopen(fn.c_str(),"rb");if(!f)throw runtime_error("Cannot read "+fn);}
 ~Fastx(){if(f){if(pipe)pclose(f);else fclose(f);}}
 bool line(string&s){s.clear();for(;;){if(p==n){n=fread(buf.data(),1,buf.size(),f);p=0;if(!n)return !s.empty();}size_t b=p;while(p<n&&buf[p]!='\n')++p;s.append(buf.data()+b,p-b);if(p<n){++p;if(!s.empty()&&s.back()=='\r')s.pop_back();return true;}}}
 bool next(string&s,string&q){string h;if(!pending.empty()){h.swap(pending);}else if(!line(h))return false;while(h.empty())if(!line(h))return false;s.clear();q.clear();if(h[0]=='>'){string t;while(line(t)){if(!t.empty()&&t[0]=='>'){pending=t;break;}s+=t;}return true;}if(h[0]!='@')throw runtime_error("Invalid FASTQ header");string t;while(line(t)){if(!t.empty()&&t[0]=='+')break;s+=t;}while(q.size()<s.size()&&line(t))q+=t;if(q.size()<s.size())throw runtime_error("Truncated FASTQ");return true;}
};
struct Library{string sample,tech;vector<string>files;};
vector<Library> manifest(const string&path){ifstream f(path);if(!f)throw runtime_error("Cannot open manifest");string l;getline(f,l);vector<Library>v;auto base=filesystem::absolute(path).parent_path();while(getline(f,l)){if(l.empty())continue;if(l.back()=='\r')l.pop_back();stringstream ss(l);Library x;string p;getline(ss,x.sample,'\t');getline(ss,x.tech,'\t');getline(ss,p,'\t');if(x.tech!="illumina"&&x.tech!="ont"&&x.tech!="hifi")throw runtime_error("Unknown technology: "+x.tech);stringstream fs(p);while(getline(fs,p,','))x.files.push_back((base/p).string());if(!x.files.empty())v.push_back(x);}if(v.empty())throw runtime_error("Empty manifest");return v;}
struct Key{uint64_t lo,hi;bool operator<(const Key&o)const{return hi<o.hi||(hi==o.hi&&lo<o.lo);}bool operator==(const Key&o)const{return lo==o.lo&&hi==o.hi;}};
constexpr uint64_t WEAK=1ULL<<57;
constexpr uint64_t QMASK=255ULL<<48;
constexpr uint64_t AMBIG=1ULL<<56;
constexpr uint64_t POSMASK=63ULL<<40;
constexpr uint64_t META=WEAK|QMASK|AMBIG|POSMASK;
Key makekey(U128 f,int n,bool weak,int qual){U128 r=rev128(f,n);f=min(f,r);return{uint64_t(f),uint64_t(f>>64)|(uint64_t(n)<<58)|(weak?WEAK:0)|(uint64_t(qual)<<48)};}
U128 keyseq(Key k){return (U128((k.hi&~META)&((1ULL<<57)-1))<<64)|k.lo;}
struct Counted{Key key;uint32_t count,quality;};
struct Read{string s,q;};
#include "shortprep.hpp"
static int K=31,S=11,CORRK=21;
static double CONFERR=.2;
static array<double,94> ERROR_PROB=[](){array<double,94>a{};for(int i=0;i<94;++i)a[i]=pow(10.,-i*.1);return a;}();
static int MINCOUNT=1;
void extract(const Read&r,vector<Key>&out,const vector<uint32_t>*suspect=nullptr){size_t si=0;
 int n=r.s.size();if(n<K+1)return;
 vector<uint64_t>km(n,0),sm(n,UINT64_MAX);vector<double>err(n+1,0);vector<int>bad(n+1,0);
 uint64_t f=0,b=0,fs=0,bs=0,mask=(1ULL<<(2*K))-1,ms=(1ULL<<(2*S))-1;int valid=0;
 for(int i=0;i<n;++i){int c=nt(r.s[i]);int q=r.q.empty()?40:max(0,int(r.q[i])-33);err[i+1]=err[i]+ERROR_PROB[min(93,q)];bad[i+1]=bad[i]+(c<0||q<10);if(c<0){valid=0;f=b=fs=bs=0;continue;}++valid;f=((f<<2)|c)&mask;b=(b>>2)|(uint64_t(3-c)<<(2*(K-1)));fs=((fs<<2)|c)&ms;bs=(bs>>2)|(uint64_t(3-c)<<(2*(S-1)));if(valid>=S)sm[i-S+1]=mix64(min(fs,bs));if(valid>=K)km[i-K+1]=f;}
 deque<int>dq;int prev=-1;U128 seq=0;int plen=0;
 for(int i=0;i<=n-S;++i){while(!dq.empty()&&sm[dq.back()]>sm[i])dq.pop_back();dq.push_back(i);int a=i-(K-S);while(!dq.empty()&&dq.front()<a)dq.pop_front();if(a<0)continue;if(bad[a+K]!=bad[a]){prev=-1;continue;}if(sm[dq.front()]!=sm[a]&&sm[dq.front()]!=sm[i])continue;
  if(prev>=0&&a>prev&&a-prev<=K-S&&bad[a+K]==bad[prev]){int d=a-prev;seq=km[prev];for(int j=prev+K;j<a+K;++j)seq=(seq<<2)|nt(r.s[j]);bool weak=(err[a+K]-err[prev]>CONFERR);int qscore=min(60,max(0,int(-10*log10(max(1e-6,err[a+K]-err[prev])))));Key edgekey=makekey(seq,K+d,weak,qscore);if(suspect){while(si<suspect->size()&&(*suspect)[si]<uint32_t(prev))++si;if(si<suspect->size()&&(*suspect)[si]<uint32_t(a+K)){int pp=(*suspect)[si]-prev;for(size_t z=si+1;z<suspect->size()&&(*suspect)[z]<uint32_t(a+K);++z){int v=(*suspect)[z]-prev;if(abs(v-(K+d)/2)<abs(pp-(K+d)/2))pp=v;}if(keyseq(edgekey)!=seq)pp=K+d-1-pp;edgekey.hi|=AMBIG|(uint64_t(pp)<<40);}}out.push_back(edgekey);}prev=a;
 }
}
struct Node{uint64_t key;uint32_t head[2];};
struct Edge{uint32_t a,b,next[2];uint16_t cov,quality;uint8_t span,flags;};
constexpr uint32_t NIL=UINT32_MAX;
struct Graph{
 vector<Node>nodes;vector<uint64_t>solidKeys;vector<Edge>edges;vector<uint32_t>table;vector<uint8_t>deg,trusted;vector<uint32_t>branch;
 uint32_t lookup(uint64_t x)const{size_t h=mix64(x)&(table.size()-1);while(table[h]!=NIL){if((solidKeys.empty()?nodes[table[h]].key:solidKeys[table[h]])==x)return table[h];h=(h+1)&(table.size()-1);}return NIL;}
 uint32_t solid_lookup(uint64_t x)const{uint32_t id=lookup(x);return id!=NIL&&(trusted.empty()||trusted[id])?id:NIL;}
 uint32_t destination(uint32_t e,uint32_t s)const{return edges[e].a==s?edges[e].b:edges[e].a^1;}
 template<class F>void each(uint32_t s,F fun)const{uint32_t e=nodes[s>>1].head[s&1];size_t guard=0;while(e!=NIL){const auto&v=edges[e];int j=v.a==s?0:1;uint32_t next=v.next[j];if(!(v.flags&1))fun(e,destination(e,s));e=next;if(++guard>100000)break;}}
 uint32_t only(uint32_t s)const{uint32_t r=NIL;each(s,[&](uint32_t e,uint32_t){r=e;});return r;}
 void degrees(){deg.assign(nodes.size()*2,0);for(auto&e:edges)if(!(e.flags&1)){if(deg[e.a]<255)++deg[e.a];if(deg[e.b^1]<255)++deg[e.b^1];}}
 void erase(uint32_t i){auto&e=edges[i];if(e.flags&1)return;e.flags|=1;if(deg[e.a]&&deg[e.a]<255)--deg[e.a];if(deg[e.b^1]&&deg[e.b^1]<255)--deg[e.b^1];}
 string node_seq(uint32_t s)const{uint64_t x=nodes[s>>1].key;if(s&1)x=rev64(x,K);return decode(x,K);}
};
// Keep graph allocation below a conservative budget on very large communities.
uint64_t bound_edges(const string&fn,uint64_t target){
 constexpr size_t bins=256*64;array<uint64_t,bins>hist{};Counted c;
 auto rank=[](const Counted&x){return min(x.count,255U)*64+min(63U,(x.quality&65535U)/max(1U,x.count));};
 {ifstream f(fn,ios::binary);while(f.read((char*)&c,sizeof(c)))++hist[rank(c)];}
 uint64_t higher=0;size_t cutoff=bins-1;for(;;){if(higher+hist[cutoff]>=target||!cutoff)break;higher+=hist[cutoff--];}
 double fraction=hist[cutoff]?double(target-higher)/hist[cutoff]:1.;uint64_t kept=0;
 string next=fn+".bounded";ifstream in(fn,ios::binary);ofstream out(next,ios::binary);
 while(in.read((char*)&c,sizeof(c))){auto r=rank(c);double h=double(mix64(c.key.lo^c.key.hi)>>11)*(1./9007199254740992.);if(r>cutoff||(r==cutoff&&h<fraction)){out.write((char*)&c,sizeof(c));++kept;}}
 out.close();if(!out)throw runtime_error("Failed to reduce graph partitions");in.close();filesystem::remove(fn);filesystem::rename(next,fn);logmsg("Memory budget retained "+to_string(kept)+" higher-support graph edges");return kept;
}
void buildgraph(Graph&g,const string&fn,uint64_t ne){
 double gb=getenv("MW_GRAPH_GB")?atof(getenv("MW_GRAPH_GB")):48.;uint64_t budget=uint64_t(max(.05,gb)*1073741824.);
 if(ne>1000000000ULL)ne=bound_edges(fn,1000000000ULL);
 if(ne>=UINT32_MAX)throw runtime_error("Graph exceeds the 32-bit edge index capacity");logmsg("Indexing "+to_string(ne)+" sparse edges");vector<uint64_t>keys;keys.reserve(ne*2);ifstream in(fn,ios::binary);Counted c;uint64_t mask=(1ULL<<(2*K))-1;
 while(in.read((char*)&c,sizeof(c))){int d=(c.key.hi>>58)-K;U128 x=keyseq(c.key);uint64_t a=uint64_t(x>>(2*d)),b=uint64_t(x)&mask;keys.push_back(min(a,rev64(a,K)));keys.push_back(min(b,rev64(b,K)));}
 __gnu_parallel::sort(keys.begin(),keys.end());keys.erase(unique(keys.begin(),keys.end()),keys.end());if(keys.size()>=UINT32_MAX/2)throw runtime_error("Graph exceeds the 31-bit vertex index capacity");
 size_t cap=16;while(cap<keys.size()*1.4)cap*=2;uint64_t need=max(uint64_t(keys.capacity())*8+keys.size()*(sizeof(Node)+4)+cap*4,ne*sizeof(Edge)+keys.size()*(sizeof(Node)+6)+cap*4);if(need>budget){in.close();vector<uint64_t>().swap(keys);ne=bound_edges(fn,max(uint64_t(1),uint64_t(ne*(double(budget)/need)*.88)));buildgraph(g,fn,ne);return;}g.nodes.resize(keys.size());g.branch.assign(keys.size(),0);g.table.assign(cap,NIL);
 for(size_t i=0;i<keys.size();++i){g.nodes[i]={keys[i],{NIL,NIL}};size_t h=mix64(keys[i])&(cap-1);while(g.table[h]!=NIL)h=(h+1)&(cap-1);g.table[h]=i;}vector<uint64_t>().swap(keys);
 in.clear();in.seekg(0);g.edges.reserve(ne);
 while(in.read((char*)&c,sizeof(c))){int d=(c.key.hi>>58)-K;U128 x=keyseq(c.key);uint64_t a=uint64_t(x>>(2*d)),b=uint64_t(x)&mask;uint64_t ar=rev64(a,K),br=rev64(b,K);uint32_t na=g.lookup(min(a,ar))*2+(ar<a),nb=g.lookup(min(b,br))*2+(br<b);if(na==(nb^1))continue;if(c.quality&0x80000000U){int pos=(c.quality>>16)&63;if(pos<K)g.branch[na>>1]|=1U<<((na&1)?K-1-pos:pos);if(pos>=d)g.branch[nb>>1]|=1U<<((nb&1)?K-1-(pos-d):(pos-d));}Edge e{na,nb,{g.nodes[na>>1].head[na&1],g.nodes[nb>>1].head[(nb^1)&1]},uint16_t(min(c.count,65535U)),uint16_t(c.quality&65535U),uint8_t(d),0};uint32_t id=g.edges.size();g.nodes[na>>1].head[na&1]=id;g.nodes[nb>>1].head[(nb^1)&1]=id;g.edges.push_back(e);}
 g.degrees();g.branch.resize(g.nodes.size());for(size_t i=0;i<g.nodes.size();++i)if(g.deg[i*2]>1||g.deg[i*2+1]>1)g.branch[i]|=1U<<(K/2);logmsg("Graph: "+to_string(g.nodes.size())+" vertices, "+to_string(g.edges.size())+" edges");
}
struct Path{vector<uint32_t>es;uint32_t end;int len=0;double cov=0,quality=0;};
Path branchpath(Graph&g,uint32_t start,uint32_t e,int maxlen){Path p;p.end=start;for(int iter=0;iter<2000;++iter){if(e==NIL||g.edges[e].flags&1)break;p.es.push_back(e);auto&v=g.edges[e];p.len+=v.span;p.cov+=v.span*v.cov;p.quality+=v.span*v.quality;p.end=g.destination(e,p.end);if(p.len>maxlen||g.deg[p.end]!=1||g.deg[p.end^1]!=1||p.end==start)break;e=g.only(p.end);}p.cov/=max(1,p.len);p.quality/=max(1,p.len);return p;}
void clean(Graph&g){
 for(int iter=0;iter<8;++iter){uint64_t tips=0,bubbles=0,weak=0;
  if(!getenv("MW_NOWEAK"))for(uint32_t s=0;s<g.nodes.size()*2;++s)if(g.deg[s]>=2){vector<uint32_t>es;int high=0;g.each(s,[&](uint32_t e,uint32_t){es.push_back(e);high=max(high,int(g.edges[e].cov));});int highq=0;for(auto e:es)highq=max(highq,int(g.edges[e].quality));for(auto e:es){bool low=g.edges[e].cov<=2&&high>=2*int(g.edges[e].cov);bool lowq=g.edges[e].cov==1&&high==1&&int(g.edges[e].quality)+10<=highq;if(low||lowq){auto p=branchpath(g,s,e,240);if(p.len<=240&&(lowq||p.cov<=max(1.5,high*.35))){g.erase(e);++weak;}}}}
  for(uint32_t s=0;s<g.nodes.size()*2;++s){if(g.deg[s]!=0||g.deg[s^1]!=1)continue;Path p=branchpath(g,s^1,g.only(s^1),450);if(p.len<350&&g.deg[p.end^1]>1){double other=0;g.each(p.end^1,[&](uint32_t e,uint32_t){if(e!=p.es.back())other=max(other,double(g.edges[e].cov));});if(p.cov<=2.1||p.cov<other*.5||p.len<70){for(auto e:p.es)g.erase(e);++tips;}}}
  for(uint32_t s=0;s<g.nodes.size()*2;++s){if(g.deg[s]<2||g.deg[s]>4)continue;vector<Path>ps;g.each(s,[&](uint32_t e,uint32_t){ps.push_back(branchpath(g,s,e,600));});for(size_t a=0;a<ps.size();++a)for(size_t b=a+1;b<ps.size();++b){auto &u=ps[a],&v=ps[b];if(u.end!=v.end||u.end==s||u.len>600||v.len>600||abs(u.len-v.len)>30)continue;auto*win=&u;auto*lose=&v;if(win->cov<lose->cov)swap(win,lose);if(win->cov>=lose->cov*(max(u.len,v.len)<=150?1.35:2.8)||lose->cov<=1.05){for(auto e:lose->es)g.erase(e);++bubbles;}}}
  logmsg("Simplify "+to_string(iter)+": tips="+to_string(tips)+", bubbles="+to_string(bubbles)+", weak="+to_string(weak));if(!tips&&!bubbles&&!weak)break;
 }
}
struct Contig{string seq;double cov=1;vector<uint32_t>suspect;};
vector<Contig> compact(Graph&g){vector<Contig>out;vector<uint8_t>seen(g.edges.size(),0);auto follow=[&](uint32_t s,uint32_t e){string seq=g.node_seq(s);vector<uint32_t>suspect;if(!g.branch.empty()){uint32_t mask=g.branch[s>>1];while(mask){int b=__builtin_ctz(mask);mask&=mask-1;suspect.push_back((s&1)?K-1-b:b);}}double cov=0;uint64_t len=0;for(;;){if(e==NIL||seen[e]||g.edges[e].flags&1)break;seen[e]=1;auto &v=g.edges[e];uint32_t t=g.destination(e,s);string tail=g.node_seq(t);seq.append(tail,K-v.span,v.span);if(!g.branch.empty()){uint32_t mask=g.branch[t>>1];while(mask){int b=__builtin_ctz(mask);mask&=mask-1;suspect.push_back(seq.size()-K+((t&1)?K-1-b:b));}}len+=v.span;cov+=v.span*v.cov;s=t;if(g.deg[s]!=1||g.deg[s^1]!=1)break;e=g.only(s);}if(seq.size()>=100){sort(suspect.begin(),suspect.end());suspect.erase(unique(suspect.begin(),suspect.end()),suspect.end());out.push_back({move(seq),cov/max(uint64_t(1),len),move(suspect)});}};
 for(uint32_t s=0;s<g.nodes.size()*2;++s)if(g.deg[s]&&(g.deg[s]!=1||g.deg[s^1]!=1))g.each(s,[&](uint32_t e,uint32_t){if(!seen[e])follow(s,e);});
 for(uint32_t i=0;i<g.edges.size();++i)if(!seen[i]&&!(g.edges[i].flags&1))follow(g.edges[i].a,i);return out;}
uint64_t corrected_bases=0;
void correct_read(Read&r,const Graph&g){
 const int k=CORRK;int n=r.s.size();if(n<k)return;uint64_t mask=(1ULL<<(2*k))-1;vector<uint64_t>fw(n),bw(n);vector<uint8_t>covered(n,0);int edits=0;vector<int>ns(n+1,0);for(int i=0;i<n;++i)ns[i+1]=ns[i]+(nt(r.s[i])<0);
 for(int iteration=0;iteration<4;++iteration){fill(covered.begin(),covered.end(),0);uint64_t f=0,b=0;int valid=0;for(int j=0;j<n;++j){int c=nt(r.s[j]);if(c<0){f=b=0;valid=0;continue;}++valid;f=((f<<2)|c)&mask;b=(b>>2)|(uint64_t(3-c)<<(2*(k-1)));if(valid>=k){int p=j-k+1;fw[p]=f;bw[p]=b;uint32_t id=g.solid_lookup(min(f,b));if(id!=NIL)for(int x=p;x<=j;++x)covered[x]=1;}}
  auto firstCoveredIt=find(covered.begin(),covered.end(),uint8_t(1));if(firstCoveredIt==covered.end())break;int firstCovered=firstCoveredIt-covered.begin(),lastCovered=n-1-(find(covered.rbegin(),covered.rend(),uint8_t(1))-covered.rbegin());
  int best=-1,bbase=0,bscore=2;bool ambiguous=false;
  for(int p=0;p<n;++p)if(!covered[p]&&nt(r.s[p])>=0){if((p<4||p>=n-4)&&!r.q.empty()&&r.q[p]>=63)continue;int old=nt(r.s[p]);for(int c=0;c<4;++c)if(c!=old){int score=0,strength=0;for(int j=max(0,p-k+1);j<=min(p,n-k);++j){if(ns[j+k]!=ns[j])continue;int x=p-j;uint64_t ff=(fw[j]&~(3ULL<<(2*(k-1-x))))|(uint64_t(c)<<(2*(k-1-x)));uint64_t bb=(bw[j]&~(3ULL<<(2*x)))|(uint64_t(3-c)<<(2*x));uint32_t found=g.solid_lookup(min(ff,bb));if(found!=NIL){++score;strength=max(strength,int(g.trusted[found]));}}score=score*2+(strength>=3&&((p>firstCovered&&p<lastCovered)||(!r.q.empty()&&r.q[p]<53)));if(score>bscore){best=p;bbase=c;bscore=score;ambiguous=false;}else if(score==bscore&&abs(p-best)<k&&(p!=best||c!=bbase))ambiguous=true;}}
  if(best<0||ambiguous)break;r.s[best]="ACGT"[bbase];if(!r.q.empty())r.q[best]='F';++edits;
 }
 if(!r.q.empty())for(int p=0;p<n;++p)if(covered[p]&&r.q[p]<'D')r.q[p]='D';
 if(edits){
#pragma omp atomic update
 corrected_bases+=edits;
 }
}
Graph make_short_graph(const vector<Library>&libs,const string&work,Graph*corrector,vector<Contig>*seeds){
 int parts=64;vector<FILE*>files(parts);for(int p=0;p<parts;++p){files[p]=fopen((work+"/p"+to_string(p)).c_str(),"wb");if(!files[p])throw runtime_error("Cannot create intermediate");setvbuf(files[p],nullptr,_IOFBF,1<<20);}
 uint64_t bases=0,reads=0,occ=0;int workers=THREADS;fstream corrected;if(corrector)corrected.open(work+"/reads.cache",ios::binary|ios::in|ios::out);
 for(int pass=0;pass<1;++pass){string fn=work+"/reads.cache";logmsg("Reading merged read cache");CachedReads f(fn);bool more=true;while(more){streampos batchOffset=f.f.tellg();vector<Read>batch;batch.reserve(16384);for(int i=0;i<16384;++i){Read r;if(!f.next(r.s,r.q)){more=false;break;}bases+=r.s.size();++reads;batch.push_back(move(r));}vector<vector<Key>>xs(workers);
#pragma omp parallel for num_threads(workers) schedule(static)
 for(size_t i=0;i<batch.size();++i){if(corrector)correct_read(batch[i],*corrector);extract(batch[i],xs[omp_get_thread_num()]);}
 if(corrector){corrected.seekp(batchOffset);for(auto&r:batch)cache_write(corrected,r);}
 vector<vector<Key>>buckets(parts);for(auto&x:xs)for(auto&v:x){uint64_t h=mix64(v.lo^(v.hi&~META));buckets[h&(parts-1)].push_back(v);}for(int p=0;p<parts;++p){auto&v=buckets[p];if(!v.empty())fwrite(v.data(),sizeof(Key),v.size(),files[p]);occ+=v.size();}
 } }
 if(corrector)corrected.close();
 if(seeds){for(const auto&c:*seeds){Read r{c.seq,string(c.seq.size(),'I')};vector<Key>v;extract(r,v,&c.suspect);int count=max(2,min(8,int(c.cov+.5)));for(auto key:v){int p=mix64(key.lo^(key.hi&~META))&(parts-1);for(int j=0;j<count;++j)fwrite(&key,sizeof(key),1,files[p]);occ+=count;}}}
 if(corrector)*corrector=Graph();if(seeds)vector<Contig>().swap(*seeds);
 for(auto*f:files)fclose(f);logmsg("Read "+to_string(reads)+" reads / "+to_string(bases)+" bases; "+to_string(occ)+" edge observations");
 vector<uint64_t>counts(parts);omp_set_num_threads(THREADS);
#pragma omp parallel for schedule(dynamic,1)
 for(int p=0;p<parts;++p){string fn=work+"/p"+to_string(p);size_t n=filesystem::file_size(fn)/sizeof(Key);vector<Key>v(n);{ifstream f(fn,ios::binary);f.read((char*)v.data(),n*sizeof(Key));}sort(v.begin(),v.end(),[](const Key&a,const Key&b){uint64_t ah=a.hi&~META,bh=b.hi&~META;return ah<bh||(ah==bh&&a.lo<b.lo);});ofstream out(fn+"c",ios::binary);for(size_t i=0;i<v.size();){size_t j=i;uint32_t strong=0,quality=0;bool ambig=false;uint32_t apos=0;Key k=v[i];k.hi&=~META;while(j<v.size()&&v[j].lo==k.lo&&(v[j].hi&~META)==k.hi){strong|=!(v[j].hi&WEAK);if(v[j].hi&AMBIG){uint32_t pos=(v[j].hi>>40)&63,mid=(v[j].hi>>58)/2;if(!ambig||abs(int(pos)-int(mid))<abs(int(apos)-int(mid)))apos=pos;ambig=true;}quality=min(65535U,quality+uint32_t((v[j].hi>>48)&255));++j;}if(j-i>=2||(MINCOUNT==1&&strong)){Counted c{k,uint32_t(min(j-i,size_t(UINT32_MAX))),quality|(ambig?(0x80000000U|(apos<<16)):0U)};out.write((char*)&c,sizeof(c));++counts[p];}i=j;}out.close();filesystem::remove(fn);}
 string cf=work+"/counted";ofstream out(cf,ios::binary);uint64_t ne=0;for(int p=0;p<parts;++p){string fn=work+"/p"+to_string(p)+"c";ifstream f(fn,ios::binary);if(counts[p])out<<f.rdbuf();ne+=counts[p];f.close();filesystem::remove(fn);}out.close();if(!out||filesystem::file_size(cf)!=ne*sizeof(Counted))throw runtime_error("Failed to write graph partitions");Graph g;buildgraph(g,cf,ne);filesystem::remove(cf);return g;
}
#include "scaffold.hpp"
#include "validate.hpp"
vector<Contig> shortassemble(const vector<Library>&libs,const string&work){
 prepare_short(libs,work);int finalK=K;double finalErr=CONFERR;int finalMin=MINCOUNT;
 if(getenv("MW_SINGLE")){Graph g=make_short_graph(libs,work,nullptr,nullptr);clean(g);auto out=pair_join(compact(g),libs,g);g=Graph();return validate_short(move(out),work);}
 K=filesystem::file_size(work+"/reads.cache")>4000000000ULL?25:21;if(getenv("MW_INITIAL_K")){K=atoi(getenv("MW_INITIAL_K"));if(K!=21&&K!=25)throw runtime_error("MW_INITIAL_K must be 21 or 25");}CORRK=K;S=K==21?7:11;MINCOUNT=getenv("MW_INITIAL_MIN")?atoi(getenv("MW_INITIAL_MIN")):(K>=25?2:1);CONFERR=.2;logmsg("Building correction graph k="+to_string(K));Graph initial=make_short_graph(libs,work,nullptr,nullptr);clean(initial);auto seeds=compact(initial);initial.trusted.assign(initial.nodes.size(),0);for(auto&e:initial.edges)if(!(e.flags&1)&&e.cov>=2){initial.trusted[e.a>>1]=max(initial.trusted[e.a>>1],uint8_t(min(255,int(e.cov))));initial.trusted[e.b>>1]=max(initial.trusted[e.b>>1],uint8_t(min(255,int(e.cov))));}vector<Edge>().swap(initial.edges);vector<uint8_t>().swap(initial.deg);vector<uint32_t>().swap(initial.branch);size_t nsolid=0;for(size_t i=0;i<initial.nodes.size();++i)if(initial.trusted[i]){initial.solidKeys.push_back(initial.nodes[i].key);initial.trusted[nsolid++]=initial.trusted[i];}initial.trusted.resize(nsolid);initial.trusted.shrink_to_fit();initial.solidKeys.shrink_to_fit();vector<Node>().swap(initial.nodes);vector<uint32_t>().swap(initial.table);size_t cap=16;while(cap<nsolid*1.4)cap*=2;initial.table.assign(cap,NIL);for(uint32_t i=0;i<nsolid;++i){size_t h=mix64(initial.solidKeys[i])&(cap-1);while(initial.table[h]!=NIL)h=(h+1)&(cap-1);initial.table[h]=i;}logmsg("Trusted correction anchors: "+to_string(nsolid));
 K=finalK;S=K==21?7:11;MINCOUNT=finalMin;CONFERR=finalErr;logmsg("Correcting reads and building final graph k="+to_string(K));Graph final=make_short_graph(libs,work,&initial,&seeds);initial=Graph();vector<Contig>().swap(seeds);logmsg("Corrected substitutions: "+to_string(corrected_bases));clean(final);auto out=compact(final);logmsg("Short-read unitigs: "+to_string(out.size()));out=pair_join(move(out),libs,final);final=Graph();return validate_short(move(out),work);
}
#include "longread.hpp"
#include "hybrid.hpp"
int main(int argc,char**argv){
 string work;
 try {
  if(argc!=5)throw runtime_error("usage: meridian manifest out threads stream.py");
  THREADS=max(1,atoi(argv[3]));STREAM=argv[4];
  cpu_set_t available,chosen;CPU_ZERO(&available);CPU_ZERO(&chosen);
  if(sched_getaffinity(0,sizeof(available),&available)==0){int n=0;for(int c=0;c<CPU_SETSIZE&&n<THREADS;++c)if(CPU_ISSET(c,&available)){CPU_SET(c,&chosen);++n;}if(n){THREADS=n;sched_setaffinity(0,sizeof(chosen),&chosen);}}
  if(getenv("MW_K")){K=atoi(getenv("MW_K"));if(K!=21&&K!=31)throw runtime_error("MW_K must be 21 or 31");S=K==21?7:11;}
  if(getenv("MW_ERR"))CONFERR=atof(getenv("MW_ERR"));
  if(getenv("MW_MINCOUNT"))MINCOUNT=atoi(getenv("MW_MINCOUNT"));
  omp_set_num_threads(THREADS);
  auto libs=manifest(argv[1]);
  for(uint32_t attempt=0;;++attempt){work="meridian-work-"+to_string(getpid())+"-"+to_string(attempt);if(filesystem::create_directory(work))break;}
  vector<Contig>cs;bool sh=false,lo=false;
  for(auto&l:libs){sh|=l.tech=="illumina";lo|=l.tech!="illumina";}
  if(sh)cs=shortassemble(libs,work);
  if(lo){auto a=longassemble(libs,work);if(sh)cs=retain_novel_short(move(cs),a);cs.insert(cs.end(),make_move_iterator(a.begin()),make_move_iterator(a.end()));}
  cs.erase(remove_if(cs.begin(),cs.end(),[](const Contig&c){return c.seq.size()<500;}),cs.end());
  if(sh&&lo)cs=refine_long(move(cs),true);
  sort(cs.begin(),cs.end(),[](auto&a,auto&b){return a.seq.size()>b.seq.size();});
  auto parent=filesystem::path(argv[2]).parent_path();if(!parent.empty())filesystem::create_directories(parent);
  ofstream out(argv[2]);if(!out)throw runtime_error("Cannot create output FASTA");
  uint64_t bases=0,n=0;
  for(auto&c:cs)if(c.seq.size()>=500){out<<">mw_"<<++n<<" length="<<c.seq.size()<<" cov="<<c.cov<<"\n";for(size_t i=0;i<c.seq.size();i+=80)out<<c.seq.substr(i,80)<<'\n';bases+=c.seq.size();}
  out.close();if(!out)throw runtime_error("Failed to write output FASTA");
  filesystem::remove_all(work);work.clear();
  logmsg("Wrote "+to_string(n)+" contigs / "+to_string(bases)+" bp");
  if(!n)throw runtime_error("No contigs of at least 500 bp could be assembled");
  return 0;
 }catch(exception&e){cerr<<"ERROR: "<<e.what()<<"\n";if(!work.empty()){error_code ec;filesystem::remove_all(work,ec);}return 1;}
}
