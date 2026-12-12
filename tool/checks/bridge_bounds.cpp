// Development-only regression for insert-compatible graph bridge lengths.
#define main meridian_assembly_main
#include "../assembler.cpp"
#undef main
#include <cassert>
int main(int argc,char**argv){
 if(argc!=2)return 2;
 std::ifstream input(argv[1]);std::string line,seq;
 while(std::getline(input,line)&&seq.size()<size_t(K+10))if(!line.empty()&&line[0]!='>')seq+=line;
 if(seq.size()<size_t(K+10))return 2;
 Graph g;g.nodes.resize(2);uint32_t states[2];
 for(int i=0;i<2;++i){uint64_t f=0;for(int j=0;j<K;++j){int b=nt(seq[i*10+j]);if(b<0)return 2;f=(f<<2)|b;}uint64_t r=rev64(f,K);states[i]=i*2+(r<f);g.nodes[i]={std::min(f,r),{NIL,NIL}};}
 uint32_t a=states[0],b=states[1];
 g.nodes[a>>1].head[a&1]=0;g.nodes[b>>1].head[(b^1)&1]=0;
 g.edges.push_back({a,b,{NIL,NIL},3,40,10,0});
 std::string bridge;
 assert(graph_bridge(g,a,a,-K,5,bridge)&&bridge.empty());
 assert(!graph_bridge(g,a,a,200,30,bridge));
 assert(!graph_bridge(g,a,a,-200,30,bridge));
 assert(graph_bridge(g,a,b,10-K,5,bridge)&&bridge==seq.substr(K,10));
 assert(!graph_bridge(g,a,b,-K,5,bridge));
 assert(!graph_bridge(g,a,b,100-K,5,bridge));
 assert(graph_bridge(g,b^1,a^1,10-K,5,bridge)&&bridge==rc(seq.substr(0,10)));
 std::cout<<"Bridge bounds and orientations passed\n";
}
