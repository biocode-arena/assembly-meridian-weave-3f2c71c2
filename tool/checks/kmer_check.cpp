#include <bits/stdc++.h>
using namespace std;
uint64_t hash64(uint64_t x){x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;return x^(x>>31);}
int nt(char c){switch(c){case 'A':case 'a':return 0;case 'C':case 'c':return 1;case 'G':case 'g':return 2;case 'T':case 't':return 3;default:return -1;}}
vector<string> fasta(const string&fn){ifstream f(fn);string l;vector<string>ss;while(getline(f,l)){if(l.empty())continue;if(l[0]=='>')ss.emplace_back();else if(!ss.empty())ss.back()+=l;}return ss;}
int main(int argc,char**argv){vector<string>refs;uint64_t n=0;for(int i=2;i<argc;++i)for(auto&s:fasta(argv[i])){n+=s.size();refs.push_back(move(s));}size_t cap=16;while(cap<n*1.5)cap*=2;vector<uint64_t>idx(cap,0);constexpr int k=21;uint64_t mask=(1ULL<<42)-1;for(auto&s:refs){uint64_t f=0,b=0;int valid=0;for(char a:s){int c=nt(a);if(c<0){valid=0;f=b=0;continue;}++valid;f=((f<<2)|c)&mask;b=(b>>2)|(uint64_t(3-c)<<40);if(valid<k)continue;uint64_t x=min(f,b)+1,h=hash64(x)&(cap-1);while(idx[h]&&idx[h]!=x)h=(h+1)&(cap-1);idx[h]=x;}}
 uint64_t all=0,hits=0,bases=0,supported=0;for(auto&s:fasta(argv[1])){if(s.size()<500)continue;bases+=s.size();vector<int8_t>d(s.size()+1,0);uint64_t f=0,b=0;int valid=0;for(uint32_t j=0;j<s.size();++j){int c=nt(s[j]);if(c<0){valid=0;f=b=0;continue;}++valid;f=((f<<2)|c)&mask;b=(b>>2)|(uint64_t(3-c)<<40);if(valid<k)continue;++all;uint64_t x=min(f,b)+1,h=hash64(x)&(cap-1);while(idx[h]&&idx[h]!=x)h=(h+1)&(cap-1);if(idx[h]){++hits;++d[j-k+1];--d[j+1];}}int c=0;for(size_t i=0;i<s.size();++i){c+=d[i];supported+=c>0;}}
 cout<<fixed<<setprecision(8)<<"{\"exact_21mer_fraction\": "<<double(hits)/max(uint64_t(1),all)<<", \"bases_in_exact_21mers\": "<<supported<<", \"base_support_fraction\": "<<double(supported)/max(uint64_t(1),bases)<<"}\n";
}
