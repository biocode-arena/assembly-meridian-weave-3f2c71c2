struct Pile {uint16_t b[5]={0,0,0,0,0};};
struct PolSeed{uint64_t code;uint32_t pos;};
struct PolIndex{
 vector<PolSeed>seeds;vector<uint32_t>table;int k,shift;
 PolIndex(const string&s,int kk,int sh):k(kk),shift(sh){uint64_t f=0,b=0,mask=(1ULL<<(2*k))-1;int valid=0;for(uint32_t j=0;j<s.size();++j){int c=nt(s[j]);if(c<0){valid=0;f=b=0;continue;}++valid;f=((f<<2)|c)&mask;b=(b>>2)|(uint64_t(3-c)<<(2*(k-1)));uint64_t x=min(f,b);if(valid>=k&&(mix64(x)&((1ULL<<shift)-1))==0)seeds.push_back({x,(j-k+1)|(uint32_t(b<f)<<31)});}sort(seeds.begin(),seeds.end(),[](auto&a,auto&b){return a.code<b.code;});size_t w=0;for(size_t i=0;i<seeds.size();){size_t j=i+1;while(j<seeds.size()&&seeds[j].code==seeds[i].code)++j;if(j-i==1)seeds[w++]=seeds[i];i=j;}seeds.resize(w);size_t cap=16;while(cap<seeds.size()*1.5)cap*=2;table.assign(cap,NIL);for(uint32_t i=0;i<seeds.size();++i){size_t h=mix64(seeds[i].code)&(cap-1);while(table[h]!=NIL)h=(h+1)&(cap-1);table[h]=i;}}
 vector<pair<int,int>>anchors(const string&q,int64_t start,int band)const{vector<pair<int,int>>a;uint64_t f=0,b=0,mask=(1ULL<<(2*k))-1;int valid=0;for(uint32_t j=0;j<q.size();++j){int c=nt(q[j]);if(c<0){valid=0;f=b=0;continue;}++valid;f=((f<<2)|c)&mask;b=(b>>2)|(uint64_t(3-c)<<(2*(k-1)));uint64_t x=min(f,b);if(valid<k||(mix64(x)&((1ULL<<shift)-1)))continue;size_t h=mix64(x)&(table.size()-1);while(table[h]!=NIL&&seeds[table[h]].code!=x)h=(h+1)&(table.size()-1);if(table[h]==NIL)continue;auto&s=seeds[table[h]];if(bool(s.pos>>31)!=(b<f))continue;int qp=j-k+1,tp=s.pos&0x7fffffff;if(abs(int64_t(tp)-qp-start)>band)continue;if(a.empty()||(qp-a.back().first>=k&&tp-a.back().second>=k&&abs((qp-a.back().first)-(tp-a.back().second))<40+max(qp-a.back().first,tp-a.back().second)*.12))a.push_back({qp,tp});}return a;}
};
using Insertions=unordered_map<uint32_t,vector<pair<string,uint16_t>>>;
inline void vote(vector<Pile>&p,int pos,int base){if(pos>=0&&pos<int(p.size())&&base>=0&&base<5&&p[pos].b[base]<65535)++p[pos].b[base];}
void insvote(Insertions&ins,int pos,const string&s){if(s.empty()||s.size()>40||pos<0)return;auto&v=ins[pos];for(auto&x:v)if(x.first==s){if(x.second<65535)++x.second;return;}if(v.size()<8)v.push_back({s,1});}
void segment_vote(const string&q,const string&r,int qa,int qz,int ra,int rz,vector<Pile>&pile,Insertions&ins,bool noisy){
 int m=qz-qa,n=rz-ra;if(m<0||n<0||m>2500||n>2500||ra<0||rz>int(r.size()))return;
 if(m==0){for(int j=ra;j<rz;++j)vote(pile,j,4);return;}if(n==0){insvote(ins,ra,q.substr(qa,m));return;}
 if(m==n){int mm=0;for(int j=0;j<m;++j)mm+=q[qa+j]!=r[ra+j];if(mm<=1||mm<=m*(noisy?.06:.035)){for(int j=0;j<m;++j)vote(pile,ra+j,nt(q[qa+j]));return;}}
 int band=max(abs(m-n)+4,noisy?12:5);if(band>100)return;int width=2*band+1;constexpr uint16_t INF=30000;vector<uint16_t>prev(width,INF),cur(width,INF);vector<uint8_t>trace((m+1)*width,3);
 for(int j=0;j<=min(n,band);++j){prev[j+band]=j;trace[j+band]=2;}
 for(int i=1;i<=m;++i){fill(cur.begin(),cur.end(),INF);int lo=max(0,i-band),hi=min(n,i+band);for(int j=lo;j<=hi;++j){int x=j-i+band;uint16_t val=INF;uint8_t dir=3;if(j>0&&prev[x]<INF){val=prev[x]+(q[qa+i-1]!=r[ra+j-1]);dir=0;}if(x+1<width&&prev[x+1]+1<val){val=prev[x+1]+1;dir=1;}if(j>0&&x>0&&cur[x-1]+1<val){val=cur[x-1]+1;dir=2;}cur[x]=val;trace[i*width+x]=dir;}prev.swap(cur);}
 if(n-m+band<0||n-m+band>=width||prev[n-m+band]>max(8,int(max(m,n)*(noisy?.35:.15))))return;
 vector<uint8_t>ops;int i=m,j=n;while(i||j){int x=j-i+band;if(x<0||x>=width)return;uint8_t d=trace[i*width+x];if(d==0&&i&&j){--i;--j;}else if(d==1&&i)--i;else if(d==2&&j)--j;else return;ops.push_back(d);}reverse(ops.begin(),ops.end());i=qa;j=ra;string inserted;int ipos=-1;auto flush=[&](){if(!inserted.empty()){insvote(ins,ipos,inserted);inserted.clear();}};
 for(auto d:ops){if(d==1){if(inserted.empty())ipos=j;inserted+=q[i++];}else{flush();if(d==0){vote(pile,j++,nt(q[i++]));}else vote(pile,j++,4);}}flush();
}
void polish_layout(vector<Contig>&contigs,const PackedReads&reads,const vector<ReadPlacement>&placements,bool noisy){
 vector<vector<uint32_t>>groups(contigs.size());for(uint32_t q=0;q<placements.size();++q)if(placements[q].contig!=NIL)groups[placements[q].contig].push_back(q);logmsg("Consensus polishing "+to_string(contigs.size())+" layouts");atomic<uint64_t>polished{0},substitutions{0},inserted{0},deleted{0};vector<uint32_t>order(contigs.size());iota(order.begin(),order.end(),0);sort(order.begin(),order.end(),[&](auto a,auto b){return contigs[a].seq.size()>contigs[b].seq.size();});
#pragma omp parallel for schedule(dynamic,1) num_threads(THREADS)
 for(size_t ii=0;ii<order.size();++ii){uint32_t c=order[ii];string&r=contigs[c].seq;if(groups[c].size()<2||r.size()>150000000)continue;PolIndex index(r,noisy?15:19,noisy?3:4);vector<Pile>pile(r.size());Insertions ins;uint64_t mapped=0;
  for(uint32_t read:groups[c]){auto&pl=placements[read];string q=reads.sequence(read*2+pl.rev);auto a=index.anchors(q,pl.start,noisy?1800:500);if(a.size()<3||a.back().first-a.front().first<int(q.size()*.4))continue;++mapped;
   // Short unanchored ends have too little information for indel placement.
   for(size_t x=0;x<a.size();++x){auto h=a[x];for(int j=0;j<index.k;++j)vote(pile,h.second+j,nt(q[h.first+j]));if(x+1<a.size())segment_vote(q,r,h.first+index.k,a[x+1].first,h.second+index.k,a[x+1].second,pile,ins,noisy);}
  }
  string out;out.reserve(r.size()+r.size()/100);uint64_t ns=0,ni=0,nd=0;for(uint32_t pos=0;pos<r.size();++pos){auto&p=pile[pos];uint32_t depth=0;for(int b=0;b<5;++b)depth+=p.b[b];auto it=ins.find(pos);if(it!=ins.end()){auto best=max_element(it->second.begin(),it->second.end(),[](auto&a,auto&b){return a.second<b.second;});if(best!=it->second.end()&&best->second>=2&&best->second*2>max(2U,depth)){out+=best->first;ni+=best->first.size();}}
   int old=nt(r[pos]);if(old<0)old=0;int best=old;for(int b=0;b<4;++b)if(p.b[b]>p.b[best])best=b;uint32_t bases=depth-p.b[4];if(p.b[4]>=2&&p.b[4]>bases){++nd;continue;}if(best!=old&&p.b[best]>=2){++ns;out+="ACGT"[best];}else out+=r[pos];}
  r.swap(out);polished+=mapped;substitutions+=ns;inserted+=ni;deleted+=nd;
 }
 logmsg("Consensus: mapped="+to_string(polished.load())+", substitutions="+to_string(substitutions.load())+", inserted="+to_string(inserted.load())+", deleted="+to_string(deleted.load()));
}
