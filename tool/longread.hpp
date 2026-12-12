// Sparse-anchor overlap layout. All assembly logic is implemented here.
struct PackedReads {
 static constexpr uint64_t SHIFT=20, CHUNK=1ULL<<SHIFT;
 struct Rec {uint64_t off;uint32_t len;uint32_t parent=NIL;};
 vector<vector<uint64_t>>data;vector<Rec>reads;uint64_t words=0;
 uint32_t add(const string&s){if(reads.size()>=UINT32_MAX/2||s.size()>=UINT32_MAX/2)throw runtime_error("Long-read index capacity exceeded");uint32_t id=reads.size();reads.push_back({words,uint32_t(s.size()),NIL});for(size_t a=0;a<s.size();a+=32){if((words&(CHUNK-1))==0)data.emplace_back(CHUNK,0);uint64_t x=0;for(size_t j=a;j<min(a+32,s.size());++j){int c=nt(s[j]);x|=uint64_t(max(0,c))<<(2*(j-a));}data[words>>SHIFT][words&(CHUNK-1)]=x;++words;}return id;}
 inline int base(uint32_t r,uint32_t p)const {uint64_t w=reads[r].off+(p>>5);return (data[w>>SHIFT][w&(CHUNK-1)]>>(2*(p&31)))&3;}
 inline int obase(uint32_t state,uint32_t p)const{uint32_t r=state>>1;return state&1?3-base(r,reads[r].len-1-p):base(r,p);}
 string sequence(uint32_t state)const{uint32_t r=state>>1;string s(reads[r].len,'A');for(uint32_t i=0;i<s.size();++i)s[i]="ACGT"[obase(state,i)];return s;}
};
#include "overlap_check.hpp"
struct LSeed{uint64_t code;uint32_t read,pos;bool operator<(const LSeed&o)const{return code<o.code||(code==o.code&&read<o.read);}};
struct LHit{uint32_t target,q,t;bool operator<(const LHit&o)const{return target<o.target||(target==o.target&&(q<o.q||(q==o.q&&t<o.t)));}};
struct ParentAnchor{uint32_t state=NIL,childpos=0,parentpos=0;};
struct ReadPlacement{uint32_t contig=NIL;int64_t start=0;uint8_t rev=0;};
struct LOverlap{uint32_t a,b,qa,tb;uint32_t overlap;float conservation;uint32_t score=0;};
struct LIndex{
 vector<LSeed> seeds;vector<uint32_t>table;int k=23,shift=7,minfreq=2,minOverlap=0;bool noisy=false;double identityFloor=0,conservationFloor=0;PackedReads*p=nullptr;
 template<class F>void anchors(uint32_t r,F fun)const{int density=p->reads[r].len<3000?min(shift,5):shift;uint64_t f=0,b=0,mask=(1ULL<<(2*k))-1;for(uint32_t j=0;j<p->reads[r].len;++j){int c=p->base(r,j);f=((f<<2)|c)&mask;b=(b>>2)|(uint64_t(3-c)<<(2*(k-1)));if(j+1>=uint32_t(k)){uint64_t x=min(f,b);if((mix64(x)&((1ULL<<density)-1))==0)fun(x,j-k+1,b<f);}}}
 uint32_t lookup(uint64_t x)const{size_t h=mix64(x+0x517cc1b727220a95ULL)&(table.size()-1);while(table[h]!=NIL){if(seeds[table[h]].code==x)return table[h];h=(h+1)&(table.size()-1);}return NIL;}
 void build(){if(seeds.size()>=UINT32_MAX)throw runtime_error("Long-read anchor index capacity exceeded");logmsg("Sorting "+to_string(seeds.size())+" long-read anchors");
  __gnu_parallel::sort(seeds.begin(),seeds.end());size_t w=0,groups=0;
  for(size_t i=0;i<seeds.size();){size_t j=i+1;while(j<seeds.size()&&seeds[j].code==seeds[i].code)++j;if(j-i>=size_t(minfreq)&&j-i<=180){++groups;for(size_t z=i;z<j;++z)seeds[w++]=seeds[z];}i=j;}seeds.resize(w);seeds.shrink_to_fit();size_t cap=16;while(cap<groups*1.4)cap*=2;table.assign(cap,NIL);for(size_t i=0;i<seeds.size();){size_t h=mix64(seeds[i].code+0x517cc1b727220a95ULL)&(cap-1);while(table[h]!=NIL)h=(h+1)&(cap-1);table[h]=i;size_t j=i+1;while(j<seeds.size()&&seeds[j].code==seeds[i].code)++j;i=j;}logmsg("Indexed "+to_string(groups)+" repeated anchors");
 }
 vector<LOverlap> query(uint32_t q,uint32_t&parent,ParentAnchor*parentAnchor=nullptr,bool filterContained=false,bool mapOnly=false)const{
  vector<LHit>hits;hits.reserve(4096);vector<uint32_t>qseeds,qCoarse;uint32_t qn=p->reads[q].len;int qdensity=qn<3000?min(shift,5):shift;
  anchors(q,[&](uint64_t code,uint32_t qp,bool qr){qseeds.push_back(qp);if(qdensity<shift&&(mix64(code)&((1ULL<<shift)-1))==0)qCoarse.push_back(qp);uint32_t a=lookup(code);if(a==NIL)return;for(size_t j=a;j<seeds.size()&&seeds[j].code==code;++j){auto&s=seeds[j];if(s.read==q||(filterContained&&p->reads[s.read].parent!=NIL))continue;uint32_t tr=(s.pos>>31)^qr;uint32_t tp=s.pos&0x7fffffff;if(tr)tp=p->reads[s.read].len-k-tp;hits.push_back({s.read*2+tr,qp,tp});}});
  sort(hits.begin(),hits.end());vector<LOverlap>left,right;parent=NIL;uint32_t parentlen=0;double bestMapScore=-1,maxConservation=0;struct PC{uint32_t t,state,qa,tp,score;double fraction;};vector<PC>pc;
  vector<int>ds;vector<pair<uint32_t,uint32_t>>chain;
  for(size_t a=0;a<hits.size();){size_t z=a+1;while(z<hits.size()&&hits[z].target==hits[a].target)++z;uint32_t target=hits[a].target,t=target>>1,tn=p->reads[t].len;int need=noisy?5:4;
   if(z-a<size_t(need)){a=z;continue;}ds.clear();for(size_t j=a;j<z;++j)ds.push_back(int(hits[j].q)-int(hits[j].t));nth_element(ds.begin(),ds.begin()+ds.size()/2,ds.end());int med=ds[ds.size()/2],band=max(noisy?120:35,int(min(qn,tn)*(noisy?.025:.003)));
   chain.clear();for(size_t j=a;j<z;){size_t e=j+1;while(e<z&&hits[e].q==hits[j].q)++e;size_t best=j;for(size_t u=j+1;u<e;++u)if(abs(int(hits[u].q)-int(hits[u].t)-med)<abs(int(hits[best].q)-int(hits[best].t)-med))best=u;auto&h=hits[best];if(abs(int(h.q)-int(h.t)-med)<=band){if(chain.empty())chain.push_back({h.q,h.t});else{auto prev=chain.back();int dq=int(h.q)-prev.first,dt=int(h.t)-prev.second;if(dt>0&&dq>0&&abs(dq-dt)<(noisy?80:25)+max(dq,dt)*(noisy?.15:.025))chain.push_back({h.q,h.t});}}j=e;}
   a=z;if(chain.size()<size_t(need))continue;int q0=chain.front().first,q1=chain.back().first,t0=chain.front().second,t1=chain.back().second;int d0=q0-t0,d1=q1-t1;int ol=min(int(qn),d1+int(tn))-max(0,d0);int minov=minOverlap?minOverlap:(noisy?1400:1800);minov=min(minov,max(300,int(min(qn,tn)*.70)));if(ol<minov||q1-q0<max(minov/2,int(ol*.55)))continue;int margin=max(noisy?1100:550,int(ol*(noisy?.18:.12)));if((minOverlap>0&&minOverlap<500)||min(qn,tn)<3000)margin=min(margin,max(60,int(min(qn,tn)*.15)));if(q0-max(0,d0)>margin||min(int(qn),d1+int(tn))-(q1+k)>margin)continue;
   int prefix=min({q0,t0,1200}),suffix=min({int(qn)-q1-k,int(tn)-t1-k,1200});
   if(!overlap_boundary(*p,q*2,target,q0-prefix,t0-prefix,prefix,noisy)||!overlap_boundary(*p,q*2,target,q1+k,t1+k,suffix,noisy))continue;
   // Verify bases adjacent to exact anchors, which are not themselves included.
   int matches=0,checks=0;size_t step=max(size_t(1),chain.size()/40);for(size_t j=0;j<chain.size();j+=step){auto h=chain[j];for(int u=0;u<12;++u){uint32_t x=h.first+k+u,y=h.second+k+u;if(x<qn&&y<tn){matches+=p->base(q,x)==p->obase(target,y);++checks;}}}float identity=checks?float(matches)/checks:0;if(identity<(identityFloor>0?identityFloor:(noisy?.63:.86)))continue;
   size_t junction=chain.size()/2;int center=(q0+q1)/2,bestJ=INT_MAX;for(size_t jj=0;jj<chain.size();++jj){auto h=chain[jj];if(int(h.first)<q0+(q1-q0)/4||int(h.first)>q1-(q1-q0)/4)continue;int distance=abs(int(h.first)-int(h.second)-med)*100000+abs(int(h.first)-center);if(distance<bestJ){bestJ=distance;junction=jj;}}
   const auto&expectedSeeds=(qdensity<shift&&tn>=3000)?qCoarse:qseeds;int expected=upper_bound(expectedSeeds.begin(),expectedSeeds.end(),uint32_t(max(0,min(int(qn),d1+int(tn))-k)))-lower_bound(expectedSeeds.begin(),expectedSeeds.end(),uint32_t(max(0,d0)));
   double conservation=min(1.,double(chain.size())/max(1,expected));if(expected>=40)maxConservation=max(maxConservation,conservation-2*sqrt(conservation*(1-conservation)/expected));
   if(conservation<conservationFloor)continue;uint32_t overlapScore=ol;
   if(mapOnly){double score=(q1-q0)*identity+chain.size()*20;if(score>bestMapScore){bestMapScore=score;parent=t;if(parentAnchor){auto h=chain[junction];*parentAnchor={target,h.first,h.second};}}continue;}
   int tol=noisy?180:65;bool contained=d0<=tol&&d1+int(tn)>=int(qn)-tol;bool contains=d0>=-tol&&d1+int(tn)<=int(qn)+tol;
   if(contained&&(tn>qn||(tn==qn&&t<q))){auto h=chain[junction];pc.push_back({t,target,h.first,h.second,overlapScore,conservation});}
   if(contained||contains)continue;
   uint32_t qa=chain[junction].first,tb=chain[junction].second;
   if(d0>tol&&d1+int(tn)>int(qn)+tol)right.push_back({q*2,target,qa,tb,uint32_t(ol),float(conservation),overlapScore});
   else if(d0<-tol&&d1+int(tn)<int(qn)-tol)left.push_back({q*2+1,target^1,qn-qa-k,tn-tb-k,uint32_t(ol),float(conservation),overlapScore});
  }
  for(auto&c:pc)if((noisy||c.fraction>=maxConservation-.05)&&(parent==NIL||p->reads[c.t].len>parentlen)){parent=c.t;parentlen=p->reads[c.t].len;if(parentAnchor)*parentAnchor={c.state,c.qa,c.tp};}
  auto trim=[&](vector<LOverlap>&v){if(!noisy)v.erase(remove_if(v.begin(),v.end(),[&](auto&e){return e.overlap>=5000&&e.conservation<maxConservation-.08;}),v.end());sort(v.begin(),v.end(),[](auto&a,auto&b){return a.score>b.score||(a.score==b.score&&a.overlap>b.overlap);});if(v.size()>24)v.resize(24);};trim(left);trim(right);left.insert(left.end(),right.begin(),right.end());return left;
 }
};
#include "polish.hpp"
#include "refine.hpp"
#include "repolish.hpp"
vector<Contig> longassemble(const vector<Library>&libs,const string&work){
 PackedReads packed;LIndex idx;idx.p=&packed;for(auto&l:libs)if(l.tech=="ont")idx.noisy=true;idx.k=idx.noisy?19:23;
 uint64_t bases=0;for(auto&lib:libs)if(lib.tech!="illumina")for(auto&fn:lib.files){logmsg("Loading long reads "+fn);Fastx f(fn);string s,q;while(f.next(s,q)){if(s.size()<500)continue;size_t begin=0;while(begin<s.size()){while(begin<s.size()&&nt(s[begin])<0)++begin;size_t end=begin;while(end<s.size()&&nt(s[end])>=0)++end;if(end-begin>=500){uint32_t r=(begin==0&&end==s.size())?packed.add(s):packed.add(s.substr(begin,end-begin));bases+=end-begin;idx.anchors(r,[&](uint64_t c,uint32_t pos,bool rev){idx.seeds.push_back({c,r,pos|(uint32_t(rev)<<31)});});}begin=end+1;}}}
 logmsg("Long input: "+to_string(packed.reads.size())+" reads / "+to_string(bases)+" bases");idx.build();size_t nr=packed.reads.size();vector<vector<LOverlap>>candidates(nr);vector<uint32_t>parents(nr,NIL);vector<ParentAnchor>parentAnchors(nr);atomic<uint64_t>done{0};
#pragma omp parallel for schedule(dynamic,16) num_threads(THREADS)
 for(uint32_t q=0;q<nr;++q){candidates[q]=idx.query(q,parents[q],&parentAnchors[q]);uint64_t n=++done;if(n%100000==0){
#pragma omp critical
 logmsg("Overlap queries: "+to_string(n)+" / "+to_string(nr));}}
 uint64_t ncontained=0;for(size_t q=0;q<nr;++q){packed.reads[q].parent=parents[q];ncontained+=parents[q]!=NIL;}
 logmsg("Contained long reads: "+to_string(ncontained));
 vector<LOverlap>best(nr*2,{NIL,NIL,0,0,0,0});
 for(uint32_t q=0;q<nr;++q)if(parents[q]==NIL){for(auto&e:candidates[q])if(parents[e.b>>1]==NIL&&e.score>best[e.a].score)best[e.a]=e;}
 // Recover neighbors hidden by contained alternatives in the original top lists.
#pragma omp parallel for schedule(dynamic,16) num_threads(THREADS)
 for(uint32_t q=0;q<nr;++q)if(parents[q]==NIL&&(best[q*2].b==NIL||best[q*2+1].b==NIL)&&candidates[q].size()>=24){uint32_t par;auto v=idx.query(q,par,nullptr,true);for(auto&e:v)if(e.score>best[e.a].score)best[e.a]=e;}
 vector<vector<LOverlap>>().swap(candidates);
 vector<uint32_t>next(nr*2,NIL);uint64_t joins=0;
 for(uint32_t s=0;s<nr*2;++s){auto&e=best[s];if(e.b==NIL)continue;auto&back=best[e.b^1];if(back.b==(s^1)){next[s]=e.b;++joins;}}
 logmsg("Reciprocal overlap links: "+to_string(joins/2));
 vector<uint8_t>used(nr,0);vector<Contig>contigs;vector<ReadPlacement>placements(nr);
 auto walk=[&](uint32_t s){string seq=packed.sequence(s);uint32_t cur=s;int64_t start=0;uint32_t nreads=1;used[s>>1]=1;placements[s>>1]={uint32_t(contigs.size()),0,uint8_t(s&1)};for(;;){uint32_t target=next[cur];if(target==NIL||used[target>>1])break;auto&e=best[cur];int64_t cut=start+e.qa;if(cut<0||cut>int64_t(seq.size()))break;string t=packed.sequence(target);seq.resize(cut);seq.append(t,e.tb,string::npos);start=cut-e.tb;cur=target;used[cur>>1]=1;placements[cur>>1]={uint32_t(contigs.size()),start,uint8_t(cur&1)};++nreads;if(seq.size()>100000000)break;}contigs.push_back({move(seq),double(nreads)});};
 for(uint32_t q=0;q<nr;++q)if(parents[q]==NIL&&!used[q]){if(next[q*2+1]==NIL)walk(q*2);else if(next[q*2]==NIL)walk(q*2+1);}
 for(uint32_t q=0;q<nr;++q)if(parents[q]==NIL&&!used[q])walk(q*2);
 logmsg("Long-read layouts: "+to_string(contigs.size()));
 vector<LSeed>().swap(idx.seeds);vector<uint32_t>().swap(idx.table);vector<LOverlap>().swap(best);vector<uint32_t>().swap(next);
 for(uint32_t q=0;q<nr;++q)if(placements[q].contig==NIL){vector<uint32_t>path;uint32_t cur=q;for(int guard=0;guard<200&&cur!=NIL&&placements[cur].contig==NIL;++guard){path.push_back(cur);cur=parents[cur];}if(cur==NIL||placements[cur].contig==NIL)continue;for(auto it=path.rbegin();it!=path.rend();++it){uint32_t child=*it;auto&a=parentAnchors[child];uint32_t par=a.state>>1;if(a.state==NIL||placements[par].contig==NIL)break;auto pl=placements[par];bool rev=pl.rev^(a.state&1);int64_t parentCoord=(a.state&1)?int64_t(packed.reads[par].len)-1-a.parentpos:a.parentpos;int64_t global=pl.start+(pl.rev?int64_t(packed.reads[par].len)-1-parentCoord:parentCoord);int64_t childstart=global-(rev?int64_t(packed.reads[child].len)-1-a.childpos:a.childpos);placements[child]={pl.contig,childstart,uint8_t(rev)};}}
 if(!getenv("MW_NOPOLISH"))polish_layout(contigs,packed,placements,idx.noisy);
 if(!getenv("MW_NOREFINE"))contigs=refine_long(move(contigs),false,idx.noisy);
 if(idx.noisy&&!getenv("MW_NOREPOLISH")){repolish_layout(contigs,packed,nr);if(!getenv("MW_NOREFINE"))contigs=refine_long(move(contigs),false,idx.noisy);}
 return contigs;
}
