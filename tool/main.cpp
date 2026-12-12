#include "stream.h"
#include <unordered_set>

// The reporting contract requires at least one hit even for very short
// input with no usable seed. Try full local alignment on a bounded sample.
void fallback(const vector<Seq>& q,const vector<Seq>& sample,vector<vector<Hit>>& hits){
    int best=-1,u=0,v=0;
    u64 work=0;
    for(int i=0;i<(int)q.size() && work<50000000;i++){
        for(int j=0;j<(int)sample.size() && work<50000000;j++){
            int x=alignLocal(q[i],sample[j]);
            if(x>best){best=x;u=i;v=j;}
            work+=u64(q[i].size())*sample[j].size();
        }
    }
    hits[u].push_back({best*.3852f+4.61f,sample[v].name});
}

int main(int argc,char** argv){
    if(argc!=5){
        fprintf(stderr,"usage: run.sh queries.faa database.faa output.tsv threads\n");
        return 1;
    }
    omp_set_num_threads(max(1,atoi(argv[4])));
    auto Q=Input(argv[1]).read();
    unordered_set<string> ids;
    Q.erase(remove_if(Q.begin(),Q.end(),[&](const Seq& q){
        return !ids.insert(q.name).second;
    }),Q.end());

    size_t block=16000000;
    if(const char* b=getenv("LF_BATCH"))block=clamp<size_t>(strtoull(b,nullptr,10),1,block);
    Input db(argv[2]);
    auto T=db.read(block);
    if(Q.empty() || T.empty())return 1;
    vector<Seq> sample(T.begin(),T.begin()+min<size_t>(256,T.size()));
    u64 letters=0,records=0;
    vector<vector<Hit>> hits(Q.size());
    u64 total=0;
    for(auto& q:Q)total+=q.size();
    for(auto& t:T)total+=t.size();
    if(db.pending.empty() && T.size()+Q.size()<50000 && total<=8000000){
        vector<Anchor> pool;
        pool.reserve(T.size());
        for(auto& t:T){
            letters+=t.size();
            pool.push_back({0,0,move(t)});
        }
        Neighborhood().search(Q,pool,hits,true,pool.size(),pool.size());
    }else {
        Streaming search(Q);
        while(!T.empty()){
            for(auto& t:T)letters+=t.size();
            records+=T.size();
            search.process(T,hits);
            T=db.read(block);
        }
        for(auto& h:hits){limit(h);sort(h.begin(),h.end(),better);}
        sort(search.pool.begin(),search.pool.end(),strong);
        Neighborhood().search(Q,search.pool,hits,false,records,search.qualified);
    }
    if(none_of(hits.begin(),hits.end(),[](auto& h){return !h.empty();}))fallback(Q,sample,hits);

    FILE* f=fopen(argv[3],"w");
    if(!f)return 1;
    for(int i=0;i<(int)Q.size();i++){
        auto& result=hits[i];
        sort(result.begin(),result.end(),better);
        unordered_set<string_view> written;
        for(auto& h:result){
            if(!written.insert(h.name).second)continue;
            double evalue=double(letters)*Q[i].size()*exp2(-double(h.bits));
            fprintf(f,"%s\t%s\t%.5g\t%.4f\n",Q[i].name.c_str(),h.name.c_str(),evalue,h.bits);
            if(written.size()==4000)break;
        }
    }
    bool error=ferror(f);
    return fclose(f)!=0 || error;
}
