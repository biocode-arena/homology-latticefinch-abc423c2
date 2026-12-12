#pragma once
// Refine weak pair scores with position-specific substitution odds.
#include "forward.h"
#include "index.h"

// Count expected residue pairings on a pair of homologs, by combining
// prefix and suffix likelihood sums in a band about the seed.
using Row = array<float,A>;
struct Frequencies {
    vector<Row> positions;
    void add(const Model& mod,const Seq& q,const Seq& t,const vector<float>& wq,
            const vector<float>& wt,int offset,double weight){
        constexpr int r=24,width=2*r+1;
        int n=q.size(),m=t.size();
        static thread_local vector<float> prefix;
        static thread_local vector<Model::Cell> col;
        prefix.resize(width*n);
        col.assign(m,{1,0});
        double total=0;
        for(int i=0;i<n;i++){
            int l=max(0,i+offset-r),h=min(m,i+offset+r+1);
            const double *row=mod.odds[q.a[i]];
            double ins=0,d=l>0 && l<=m?col[l-1].start:1;
            for(int j=l;j<h;j++){
                auto &c=col[j];
                double p=d*row[t.a[j]]*wq[i]*wt[j];
                prefix[i*width+j-i-offset+r]=p;
                d=c.start;
                c.start=1+p+ins+c.del;
                c.del=c.del*mod.ext+p*mod.op;
                ins=ins*mod.ext+p*mod.op;
                total+=p;
            }
            if(total>1e35)return;
        }
        if(total<1)return;
        col.assign(m,{1,0});
        double factor=weight/total;
        if(positions.empty())positions.resize(n);
        for(int i=n-1;i>=0;i--){
            int l=max(0,i+offset-r),h=min(m,i+offset+r+1);
            const double *row=mod.odds[q.a[i]];
            double ins=0,d=h<m && h>=0?col[h].start:1;
            for(int j=h-1;j>=l;j--){
                auto &c=col[j];
                double prob=prefix[i*width+j-i-offset+r]*d*factor;
                positions[i][t.a[j]]+=prob;
                double p=d*row[t.a[j]]*wq[i]*wt[j];
                d=c.start;
                c.start=1+p+ins+c.del;
                c.del=c.del*mod.ext+p*mod.op;
                ins=ins*mod.ext+p*mod.op;
            }
        }
    }
};
struct Profile {
    // Deltas from the base matrix. Two sites can each contribute up to
    // 45 percent of the mixture, keeping a positive base component.
    vector<Row> site;
    void build(const Model& model,const Seq& q,const Frequencies& freq,float smooth,float direct,float strength){
        if(freq.positions.empty())return;
        site.resize(q.size());
        for(int i=0;i<q.size();i++){
            auto &f=freq.positions[i];int a=q.a[i];
            float n=0;
            for(int b=0;b<20;b++)n+=f[b];
            float coeff=strength/(n+smooth);
            for(int b=0;b<A;b++){
                double val=0;
                for(int c=0;c<20;c++)val+=f[c]*model.odds[b][c];
                val=val*(1-direct)+(b<20?direct*f[b]*model.cont/bg[b]:0);
                site[i][b]=coeff*(val-n*model.odds[a][b]);
            }
        }
    }
};
struct Profiler{
    vector<Profile> profiles;
    struct Link {float score;int node,diag;};
    void init(const vector<Seq>& db,const Model& model,const vector<vector<float>>& comp, const vector<Match>& matches){
        int n=db.size();
        profiles.resize(n);
        vector<vector<Link>> links(n);
        float minscore=36;
        for(auto [i,j,s,d]:matches)if(s>=minscore && s<112){
            links[i].push_back({s,j,d});
            links[j].push_back({s,i,-d});
        }
        int top=8;
        float smooth=2.5,direct=.1,strength=.45;
        #pragma omp parallel for schedule(dynamic,8)
        for(int i=0;i<n;i++){
            auto& list=links[i];
            if(list.empty())continue;
            sort(list.begin(),list.end(),[](Link a, Link b){return a.score>b.score || (a.score==b.score && a.node<b.node);});
            Frequencies f;
            for(int k=0;k<min((int)list.size(),top);k++){
                auto [s,j,d]=list[k];
                f.add(model,db[i],db[j],comp[i],comp[j],d,min(1.f,.2f*(s-minscore+1)));
            }
            profiles[i].build(model,db[i],f,smooth,direct,strength);
        }
    }
    double evaluate(const Model& model,const Seq& q,const Seq& t,const vector<float>& qw,const vector<float>& tw,
            const Profile& p, const Profile& b, int d, int rad) const{
        static thread_local vector<Model::Cell> buf;
        buf.assign(t.size(),{1,0});
        double total=0;
        bool hasb=!b.site.empty();
        for(int i=max(0,-d-rad);i<min(q.size(),t.size()-d+rad);i++){
            int l=max(0,i+d-rad),h=min(t.size(),i+d+rad+1);
            int x=q.a[i];
            const double* raw=model.odds[x];
            const float* v=p.site[i].data();
            double ins=0,diag=l?buf[l-1].start:1;
            for(int j=l;j<h;j++){
                auto &c=buf[j];
                int a=t.a[j];
                double r=raw[a]+v[a]+(hasb?b.site[j][x]:0);
                double z=diag*r*qw[i]*tw[j];
                diag=c.start;
                c.start=1+z+ins+c.del;
                c.del=c.del*model.ext+z*model.op;
                ins=ins*model.ext+z*model.op;
                total+=z;
            }
            if(total>1e45)return 150;
        }
        return log2(total);
    }
    void refine(const vector<Seq>& db,const Model& model,const vector<vector<float>>& comp,vector<Match>& matches){
        init(db,model,comp,matches);
        float mix=.8,offset=5,cap=35;
        int radius=36;
        float len=1.f,ratio=3;
        #pragma omp parallel for schedule(dynamic,32)
        for(int k=0;k<(int)matches.size();k++){
            auto &m=matches[k];
            if(m.score<20 || m.score>cap)continue;
            int i=m.u,j=m.v,d=m.diag;
            if(profiles[i].site.empty()){swap(i,j);d=-d;}
            if(profiles[i].site.empty())continue;
            float x=db[i].size(),y=db[j].size();
            double s=evaluate(model,db[i],db[j],comp[i],comp[j],profiles[i],profiles[j],d,radius);
            float u=s-offset-len*log2f(x*y/30000.f)-ratio*(fabsf(log2f(x/y))-.5f);
            m.score+=mix*clamp(u-m.score,-15.f,30.f);
        }
    }
};
