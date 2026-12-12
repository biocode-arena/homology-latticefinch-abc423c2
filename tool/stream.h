#pragma once
// Scan blocks of a large FASTA file against indexes of query seeds.
#include "combine.h"

struct Spaced {
    // Five reduced letters packed into 20 bits.
    static constexpr u32 words=1<<20;
    struct Position {u32 pos,q;};
    vector<u32> bounds;
    vector<Position> table;
    int shape;
    template<class F>
    void visit(const AA *s,int n,F action)const{
        if(shape==0){
            for(int i=3;i<n-4;i++)action(i,s[i-3]*65536+s[i-2]*4096+s[i+1]*256+s[i+2]*16+s[i+4]);
        }else{
            for(int i=5;i<n-5;i++)action(i,s[i-5]*65536+s[i-2]*4096+s[i]*256+s[i+4]*16+s[i+5]);
        }
    }
    Spaced(const Pack& p,const vector<AA>& codes,int sh):bounds(words+1),shape(sh) {
        for(int q=0;q<(int)p.lens.size();q++)
            visit(codes.data()+p.start[q],p.lens[q],[&](int,u32 w){bounds[w+1]++;});
        u32 sum=0,cap=max(64u,u32(p.aa.size()/25000));
        for(u32 i=1;i<bounds.size();i++){
            if(bounds[i]<=cap)sum+=bounds[i];
            bounds[i]=sum;
        }
        table.resize(sum);
        vector<u32> pos=bounds;
        for(u32 q=0;q<p.lens.size();q++){
            visit(codes.data()+p.start[q],p.lens[q],[&](int i,u32 w){
                if(pos[w]<bounds[w+1])table[pos[w]++]={p.start[q]+i,q};
            });
        }
    }
};
vector<AA> recode(const Pack& p){
    const AA split[A]={0,1,2,3,4,5,3,6,7,8,12,1,12,9,10,11,11,13,9,8,14};
    vector<AA> res(p.aa.size());
    #pragma omp parallel for
    for(u32 i=0;i<p.aa.size();i++)res[i]=split[p.aa[i]];
    return res;
}

struct Candidate {int q,t,diag,ungap;float score;};
struct Streaming {
    const vector<Seq>& Q;
    Pack p;
    Model model;
    vector<Spaced> index;
    // Only these candidate sequences survive after their input block.
    // The direct hit lists retain target IDs and scores independently.
    vector<Anchor> pool;
    size_t qualified=0;
    vector<vector<float>> comp;
    int window=27,ungap=40,gap=62;
    Streaming(const vector<Seq>& qs):Q(qs),p(Q,true),comp(qs.size()) {
        model.bias=.5f;
        #pragma omp parallel for
        for(int i=0;i<(int)qs.size();i++)comp[i]=model.comp(qs[i]);
        auto codes=recode(p);
        // Keep highly predictable runs out of the seed list.
        for(u32 q=0;q<Q.size();q++){
            const auto& weight=comp[q];
            float sum=0;
            for(int j=0;j<(int)weight.size();j++){
                sum+=weight[j];
                if(j>=12)sum-=weight[j-12];
                if(j>=11 && sum<10.1f)codes[p.start[q]+j-5]=15;
            }
        }
        for(int s=0;s<2;s++)index.emplace_back(p,codes,s);
        for(auto& w:comp){
            float v=exp2f(3.f/max(40,int(w.size())));
            for(auto& x:w)x*=v;
        }
    }
    vector<Candidate> screen(const vector<Seq>& T,const Pack& db)const{
        auto codes=recode(db);
        vector<Candidate> out;
        #pragma omp parallel
        {
            vector<int> mark(Q.size(),-1);
            vector<Candidate> hits;
            vector<Candidate> good;
            Band32 sw;
            #pragma omp for schedule(dynamic,64)
            for(int i=0;i<(int)T.size();i++){
                u32 base=db.start[i];
                int n=db.lens[i];
                good.clear();
                for(auto& idx:index){
                    idx.visit(codes.data()+base,n,[&](int r,u32 word){
                        u32 k=idx.bounds[word],end=idx.bounds[word+1];
                        if(k==end)return;
                        V v=load(db.sim.data()+base+r-16);
                        V bonus=load(db.bonus.data()+base+r-16);
                        for(;k<end;k++){
                            auto [pos,q]=idx.table[k];
                            if(context(v,load(p.sim.data()+pos-16),bonus)<window)continue;
                            int j=mark[q];
                            int diag=r-int(pos-p.start[q]);
                            if(j>=0 && (good[j].ungap>100 || good[j].diag==diag))continue;
                            int u=extend(p.aa.data()+pos,db.aa.data()+base+r);
                            if(u<ungap-10)continue;
                            float adj=clamp(log2f(float(n)*p.lens[q]/25000.f),-4.f,6.f);
                            if(u<ungap+int(2*adj))continue;
                            if(j<0){
                                mark[q]=good.size();
                                good.push_back({(int)q,i,diag,u,float(gap+int(2.6*adj))});
                            }else if(u>good[j].ungap){
                                good[j].ungap=u;good[j].diag=diag;
                            }
                        }
                    });
                }
                if(good.empty())continue;

                for(auto a:good){
                    mark[a.q]=-1;
                    int g=sw.score(p.aa.data()+p.start[a.q],p.lens[a.q],db.aa.data()+base,n,a.diag);
                    if(g>=a.score){a.score=g;hits.push_back(a);}
                }
            }
            #pragma omp critical
            out.insert(out.end(),hits.begin(),hits.end());
        }
        return out;
    }
    void process(const vector<Seq>& T,vector<vector<Hit>>& hits){
        auto cand=screen(T,Pack(T,false));
        vector<vector<float>> tc(T.size());
        int rad=32;
        vector<int> used;
        vector<bool> seen(T.size());
        for(auto& m:cand)if(!seen[m.t]){seen[m.t]=true;used.push_back(m.t);}
        #pragma omp parallel for schedule(dynamic,32)
        for(int i=0;i<(int)used.size();i++)tc[used[i]]=model.comp(T[used[i]]);
        #pragma omp parallel for schedule(dynamic,32)
        for(int k=0;k<(int)cand.size();k++){
            auto& m=cand[k];
            auto& a=Q[m.q];auto& b=T[m.t];
            auto stat=model.calc(a,b,comp[m.q],tc[m.t],m.diag,rad);
            m.score=stat-1.2f-log2f(float(a.size())*b.size()/30000.f);
        }
        float floor=32;
        vector<float> best(T.size());
        vector<int> strongest(T.size());
        for(auto& m:cand){
            auto& t=T[m.t];
            if(m.score>=floor)hits[m.q].push_back({m.score,t.name});
            if(best[m.t]<m.score){best[m.t]=m.score;strongest[m.t]=m.q;}
        }
        for(int j:used)if(best[j]>=34 && T[j].size()<=3000){
            float quality=(best[j]-25)/sqrtf(80.f+T[j].size());
            pool.push_back({best[j],quality,T[j],strongest[j]});
            ++qualified;
        }
        if(pool.size()>24000){
            nth_element(pool.begin(),pool.begin()+24000,pool.end(),strong);
            pool.resize(24000);
        }

        for(auto& h:hits)if(h.size()>=5000)limit(h);
    }
};
