vector<Contig> retain_novel_short(vector<Contig>shorts,const vector<Contig>&longs){
 uint64_t total=0;for(auto&c:longs)total+=c.seq.size();if(!total)return shorts;size_t cap=16;while(cap<total/16*1.5)cap*=2;vector<uint64_t>table(cap,0);constexpr int k=31;constexpr uint64_t mask=(1ULL<<62)-1;
 auto scan=[&](const string&s,auto fun){uint64_t f=0,b=0;int valid=0;for(char ch:s){int c=nt(ch);if(c<0){valid=0;f=b=0;continue;}++valid;f=((f<<2)|c)&mask;b=(b>>2)|(uint64_t(3-c)<<60);uint64_t x=min(f,b);if(valid>=k&&(mix64(x)&15)==0)fun(x+1);}};
 for(auto&c:longs)scan(c.seq,[&](uint64_t x){size_t h=mix64(x)&(cap-1);while(table[h]&&table[h]!=x)h=(h+1)&(cap-1);table[h]=x;});
 vector<Contig>out;uint64_t redundant=0;for(auto&c:shorts){if(c.seq.size()<500)continue;uint64_t n=0,hits=0;scan(c.seq,[&](uint64_t x){++n;size_t h=mix64(x)&(cap-1);while(table[h]&&table[h]!=x)h=(h+1)&(cap-1);hits+=table[h]!=0;});if(n>=8&&hits>=n*.90){++redundant;continue;}out.push_back(move(c));}logmsg("Mixed libraries: removed "+to_string(redundant)+" short contigs already represented by long-read layouts");return out;
}
