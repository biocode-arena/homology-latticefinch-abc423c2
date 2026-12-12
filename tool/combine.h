#pragma once
// Merge the results from the streaming pass and the graph.
#include "graph.h"
#include <string_view>
struct Anchor {
    float score,confidence;
    Seq record;
    int owner=-1;
};
bool strong(const Anchor& a,const Anchor& b){
    return a.confidence!=b.confidence?a.confidence>b.confidence:a.record.name<b.record.name;
}

// Find agreements between direct and intermediate matches. IDs are used
// only as keys. Coalesce identical sequences while building the graph.
struct Neighborhood {
    vector<Seq> seqs;
    unordered_map<string_view,int> keys;
    vector<vector<int>> targets;
    vector<vector<int>> queries;
    vector<int> source;
    int insert(const Seq& s) {
        string_view k((const char*)s.a.data(),s.a.size());
        auto p=keys.find(k);
        if(p!=keys.end())return p->second;
        int node=seqs.size();
        seqs.push_back(s);
        auto& a=seqs.back().a;
        keys.emplace(string_view((const char*)a.data(),a.size()),node);
        targets.emplace_back();
        queries.emplace_back();
        return node;
    }
    void search(const vector<Seq>& Q,const vector<Anchor>& pool,
                vector<vector<Hit>>& hits,bool whole,size_t records,size_t qualified){
        seqs.reserve(pool.size()+Q.size());
        for(int i=0;i<(int)Q.size();i++){
            int u=insert(Q[i]);
            source.push_back(u);
            queries[u].push_back(i);
        }
        size_t total=0;
        for(const auto& s:seqs)total+=s.size();
        vector<int> admitted(Q.size());
        for(int j=0;j<(int)pool.size();j++){
            auto &s=pool[j].record;
            if(!whole){
                // The compact graph always includes the queries. Limit
                // extra nodes supported by the same query for diversity.
                if(total>4300000 || seqs.size()>24000)break;
                if(admitted[pool[j].owner]++>=96)continue;
            }
            size_t n=seqs.size();
            int u=insert(s);
            targets[u].push_back(j);
            if(n<seqs.size())total+=s.size();
        }
        if(!whole && total>6500000)return;
        auto g=buildGraph(seqs);
        vector<vector<Hit>> result(Q.size());
        float lift=whole?0.f:clamp(log2f(float(records)/max(size_t(1),qualified))-1.f,0.f,12.f);
        #pragma omp parallel
        {
            Paths paths(seqs.size());
            #pragma omp for schedule(dynamic,8)
            for(int i=0;i<(int)Q.size();i++){
                auto edges=paths.rank(g,source[i]);
                auto& out=result[i];
                unordered_map<string_view,float> scores;
                for(auto& h:hits[i])scores.try_emplace(h.name,h.bits);
                // An exact sequence shared with the query represents direct
                // evidence even when the sequence has no other neighbors.
                for(int j:targets[source[i]]){
                    auto& s=pool[j].record;
                    if(s.name!=Q[i].name){
                        float exact=0;
                        for(AA x:s.a)exact+=max(0,int(matrix62[x][x]));
                        float& z=scores[s.name];
                        z=max(z,exact*.4f+4);
                    }
                }
                int kept=0,bridges=0;
                for(auto [u,b]:edges){
                    if(kept>=4000 || (kept>=256 && b<42) || (kept>=120 && b<36) || (kept>=40 && b<31))break;
                    for(int j:targets[u]){
                        auto& a=pool[j];
                        float boost=lift*clamp((a.score-39)/18.f,0.f,1.f);
                        float& z=scores[a.record.name];
                        z=max(z,b+boost);
                        if(++kept>=4000)break;
                    }
                    // Transfer strong links to targets outside the graph, with
                    // a multiple-search penalty and a cap on fan-out.
                    if(!whole && bridges<20 && b>=42 && !queries[u].empty()){
                        int other=queries[u].front();
                        if(Q[other].size()>2*Q[i].size() || Q[i].size()>2*Q[other].size())continue;
                        ++bridges;
                        int count=0;
                        for(auto& h:hits[other]){
                            if(h.bits<42 || ++count>1500)break;
                            float s=min(b,h.bits)-3;
                            auto& z=scores[h.name];
                            z=max(z,s);
                        }
                    }
                }
                out.reserve(min(size_t(4000),scores.size()));
                for(auto& r:scores)out.push_back({r.second,string(r.first)});
                limit(out);
            }
        }
        hits.swap(result);
    }
};
