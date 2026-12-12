#pragma once
// Build a weighted graph and search for paths supported by multiple edges.
#include "index.h"
#include "profile.h"
#include "forward.h"
#include <unordered_map>
struct Edge { int v; float s; };
bool higher(Edge a,Edge b){return a.s>b.s || (a.s==b.s && a.v<b.v);}
using Graph=vector<vector<Edge>>;

Graph reinforce(const Graph& graph) {
    int n=graph.size();
    Graph out(n);
    vector<float> degree(n);
    for(int i=0;i<n;i++){
        int d=0;
        for(auto e:graph[i])d+=e.s>=32;
        degree[i]=log2f(1+d);
    }
    float coeff=2.2,pen=.5,center=26.5f;
    #pragma omp parallel
    {
        vector<float> lookup(n,-100);
        #pragma omp for schedule(dynamic,16)
        for(int i=0;i<n;i++){
            for(auto e:graph[i])lookup[e.v]=e.s;
            for(auto [j,score]:graph[i]){
                // Triangles with two good sides strengthen an edge. Limit
                // contributions from very strong neighbors and dense hubs.
                float sum=0;
                for(auto [k,y]:graph[j]){
                    if(y<23)break;
                    float a=min(lookup[k],y);
                    if(a>=23)sum+=exp2f(min(5.f,.77f*(a-center)));
                }
                float s=score+coeff*min(10.f,log2f(1+sum))-pen*(degree[i]+degree[j]);
                if(s>=23)out[i].push_back({j,s});
            }
            for(auto e:graph[i])lookup[e.v]=-100;
            sort(out[i].begin(),out[i].end(),higher);
        }
    }
    return out;
}

// A frontier expansion maximizes the bottleneck score with a cost
// per hop. Read one frontier and commit its improvements together.
struct Paths {
    vector<float> score,next;
    vector<int> todo,changed,touched;
    explicit Paths(int n):score(n),next(n){}
    vector<Edge> rank(const Graph& g,int src) {
        float cut=28,step=.75,pass=30.5;
        int depth=5;
        for(int i:touched)score[i]=next[i]=0;
        todo.clear();touched.clear();
        score[src]=1e8;touched.push_back(src);
        for(auto [v,s]:g[src]){
            if(s<cut)break;
            touched.push_back(v);
            score[v]=s;
            if(s>=pass)todo.push_back(v);
        }
        for(int hop=1;hop<=depth && !todo.empty();hop++){
            if(todo.size()>192){
                nth_element(todo.begin(),todo.begin()+192,todo.end(),[&](int a,int b){
                    return score[a]!=score[b]?score[a]>score[b]:a<b;
                });
                todo.resize(192);
            }
            changed.clear();
            for(int v:todo){
                float x=score[v];
                for(auto [w,y]:g[v]){
                    if(y<pass)break;
                    float z=min(x,y)-step;
                    if(z>score[w] && z>next[w] && z>=cut){
                        if(next[w]==0)changed.push_back(w);
                        next[w]=z;
                    }
                }
            }
            todo.clear();
            for(int w:changed){
                if(score[w]==0)touched.push_back(w);
                score[w]=next[w];next[w]=0;
                if(score[w]>=pass)todo.push_back(w);
            }
        }
        vector<Edge> out;
        for(int v:touched)if(v!=src)out.push_back({v,score[v]});
        sort(out.begin(),out.end(),higher);
        return out;
    }
};

Graph buildGraph(const vector<Seq>& db){
    int n=db.size();
    Options opt;
    Pack p(db,true),d(db,false);
    auto matches=scan(p,d,opt,3);
    Model model;
    vector<vector<float>> comp(n);
    #pragma omp parallel for
    for(int i=0;i<n;i++){
        comp[i]=model.comp(db[i]);
        float v=exp2f(7.f/max(40,db[i].size()));
        for(auto& a:comp[i])a*=v;
    }
    float offset=5;
    int radius=64;
    float len=1.f,ratio=3;
    #pragma omp parallel for schedule(dynamic,32)
    for(int k=0;k<(int)matches.size();k++){
        auto &m=matches[k];
        auto &a=db[m.u],&b=db[m.v];
        auto stat=model.calc(a,b,comp[m.u],comp[m.v],m.diag,radius);
        float x=a.size(),y=b.size();
        m.score=stat-offset-len*log2f(x*y/30000.f)-ratio*(fabsf(log2f(x/y))-.5f);
    }
    if(!getenv("LF_NO_PROFILES")){
        Profiler().refine(db,model,comp,matches);
    }
    Graph g(n);
    for(auto [i,j,s,diag]:matches)if(s>=21){
        g[i].push_back({j,s});g[j].push_back({i,s});
    }
    for(auto& v:g){
        sort(v.begin(),v.end(),higher);
        if(v.size()>600)v.resize(600);
    }
    return reinforce(g);
}
