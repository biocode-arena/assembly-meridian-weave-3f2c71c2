void repolish_layout(vector<Contig>&cs,PackedReads&raw,uint32_t original){
 uint32_t first=raw.reads.size();LIndex index;index.p=&raw;index.k=19;index.shift=6;index.noisy=true;index.minfreq=1;index.minOverlap=900;
 for(auto&c:cs){uint32_t r=raw.add(c.seq);index.anchors(r,[&](uint64_t code,uint32_t pos,bool rev){index.seeds.push_back({code,r,pos|(uint32_t(rev)<<31)});});}
 logmsg("Remapping original reads to refined layouts");index.build();vector<ReadPlacement>placement(original);
#pragma omp parallel for schedule(dynamic,16) num_threads(THREADS)
 for(uint32_t q=0;q<original;++q){uint32_t parent=NIL;ParentAnchor a;index.query(q,parent,&a,false,true);if(parent==NIL||a.state==NIL)continue;uint32_t p=a.state>>1;bool rev=a.state&1;int64_t start=rev?int64_t(raw.reads[p].len)-a.parentpos-raw.reads[q].len+a.childpos:int64_t(a.parentpos)-a.childpos;placement[q]={p-first,start,uint8_t(rev)};}
 vector<LSeed>().swap(index.seeds);vector<uint32_t>().swap(index.table);polish_layout(cs,raw,placement,true);
}
