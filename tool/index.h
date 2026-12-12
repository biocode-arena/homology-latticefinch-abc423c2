#pragma once
// Packed protein sequences and one-triangle search of a compact collection.
#include "simd.h"
#include "forward.h"
struct Pack {
    vector<AA> aa,sim,bonus;
    vector<u32> start;
    vector<int> lens;
    Pack(const vector<Seq>& records, bool first) {
        size_t size=0;
        for(auto& x:records)size+=x.size()+32;
        aa.resize(size+32,20);
        sim.resize(size+32,first?50:200);
        if(!first)bonus.resize(size+32);
        int off=32;
        for(auto& x:records){
            start.push_back(off);lens.push_back(x.size());
            for(AA r:x.a){
                aa[off]=r;
                if(!first)bonus[off]=max(0,matrix62[r][r]-1);
                sim[off++]=r==20?(first?50:200):simcode[r];
            }
            off+=32;
        }
    }
};
struct Index {
    int shape;
    static constexpr u32 N=1<<16;
    struct Occ {u32 pos,seq;};
    vector<u32> ptr;
    vector<Occ> list;
    const Pack& p;
    template<class Func> void words(const AA* s,int len,Func op) const {
        switch(shape){
        case 0:
            for(int i=3;i<len;i++)op(i-2,4096*group[s[i-3]]+256*group[s[i-2]]+16*group[s[i-1]]+group[s[i]]);
            break;
        case 1:
            for(int i=6;i<len;i++)op(i-3,4096*group[s[i-6]]+256*group[s[i-5]]+16*group[s[i-2]]+group[s[i]]);
            break;
        case 2:
            for(int i=7;i<len;i++)op(i-3,4096*group[s[i-7]]+256*group[s[i-5]]+16*group[s[i-2]]+group[s[i]]);
            break;
        }
    }
    Index(const Pack& pack,int a=0):shape(a),ptr(N+1),p(pack){
        for(int j=0;j<(int)p.start.size();j++){
            words(p.aa.data()+p.start[j],p.lens[j],[&](int,u32 w){ptr[w+1]++;});
        }
        u32 n=0;
        for(u32 i=1;i<=N;i++){
            if(ptr[i]>max(150u,u32(p.aa.size()/500)))ptr[i]=0;
            n+=ptr[i];ptr[i]=n;
        }
        list.resize(n);
        auto cur=ptr;
        for(u32 j=0;j<p.start.size();j++){
            words(p.aa.data()+p.start[j],p.lens[j],[&](int i,u32 w){
                if(cur[w]<ptr[w+1])list[cur[w]++]={p.start[j]+i,j};
            });
        }
    }
};
inline int extend(const AA* a,const AA* b) {
    int score=0,best=0;
    for(int j=-1;score>=best-11;--j){
        if(a[j]==20 || b[j]==20)break;
        score+=matrix62[a[j]][b[j]];
        best=max(score,best);
    }
    int left=best;
    score=best=0;
    for(int j=0;score>=best-11;++j){
        if(a[j]==20 || b[j]==20)break;
        score+=matrix62[a[j]][b[j]];
        best=max(score,best);
    }
    return left+best;
}
struct Match {int u,v;float score; int diag;};
struct Options {
    int window=18,ungap=32,gap=46;
};
vector<Match> scan(const Pack& p,const Pack& db,Options opt,int shapes){
    vector<Index> indexes;
    for(int i=0;i<shapes;i++)indexes.emplace_back(p,i);
    vector<Match> out;
    #pragma omp parallel
    {
        vector<int> mark(p.start.size(),-1);
        vector<Match> hits,candidates;
        Band32 sw;
        #pragma omp for schedule(dynamic,8)
        for(int i=0;i<(int)db.start.size();i++) {
            u32 base=db.start[i];
            candidates.clear();
            for(auto& idx:indexes)idx.words(db.aa.data()+base,db.lens[i],[&](int r,u32 w){
                V v=load(db.sim.data()+base+r-16);
                V bonus=load(db.bonus.data()+base+r-16);
                u32 end=idx.ptr[w+1];
                for(u32 k=idx.ptr[w];k<end;k++) {
                    auto m=idx.list[k];
                    // Index positions are sorted. The two packs use identical
                    // offsets so this skips self and all already covered pairs.
                    if(m.pos>=base)break;
                    if(context(v,load(p.sim.data()+m.pos-16),bonus)<opt.window)continue;
                    int last=mark[m.seq];
                    int diag=r-int(m.pos-p.start[m.seq]);
                    if(last>=0 && (candidates[last].diag==diag || candidates[last].score>=80))continue;
                    int u=extend(p.aa.data()+m.pos,db.aa.data()+base+r);
                    if(u<opt.ungap-8)continue;
                    if(last>=0){
                        if(candidates[last].score<u)candidates[last]={(int)m.seq,i,float(u),diag};
                        continue;
                    }
                    float adj=clamp(log2f(float(db.lens[i])*p.lens[m.seq]/25000.f),-4.f,6.f);
                    if(u<opt.ungap+int(adj*2))continue;
                    mark[m.seq]=candidates.size();
                    candidates.push_back({(int)m.seq,i,float(u),diag});
                }
            });
            size_t first=hits.size();
            for(auto a:candidates){
                mark[a.u]=-1;
                float adj=clamp(log2f(float(db.lens[i])*p.lens[a.u]/25000.f),-4.f,6.f);
                int g=sw.score(p.aa.data()+p.start[a.u],p.lens[a.u],db.aa.data()+base,db.lens[i],a.diag);
                if(g>=opt.gap+int(adj*2.6f)){
                    a.score=g;hits.push_back(a);
                }
            }
            // Keep work bounded when an entire block is closely related.
            if(hits.size()-first>768) {
                nth_element(hits.begin()+first,hits.begin()+first+768,hits.end(),[](Match a,Match b){
                    return a.score==b.score?a.u<b.u:a.score>b.score;
                });
                hits.resize(first+768);
            }
        }
        #pragma omp critical
        out.insert(out.end(),hits.begin(),hits.end());
    }
    return out;
}
