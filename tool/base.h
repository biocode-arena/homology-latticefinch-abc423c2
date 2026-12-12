#pragma once
// FASTA records, alphabet, standard BLOSUM62 scores and result storage.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <stdexcept>
#include <omp.h>

using namespace std;
using AA = unsigned char;
using u32 = uint32_t;
using u64 = uint64_t;
constexpr int A=21;
const char *alphabet="ARNDCQEGHILKMFPSTWYVX";
const int8_t matrix62[A][A]={
{ 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0,-2},
{-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3,-2},
{-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3,-2},
{-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3,-2},
{ 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1,-2},
{-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2,-2},
{-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2,-2},
{ 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3,-2},
{-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3,-2},
{-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3,-2},
{-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1,-2},
{-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2,-2},
{-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1,-2},
{-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1,-2},
{-1,-2,-2,-1,-3,-1,-1,-2,-2,-4,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2,-2},
{ 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2,-2},
{ 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0,-2},
{-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3,-2},
{-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1,-2},
{ 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4,-2},
{-2,-2,-2,-2,-2,-2,-2,-2,-2,-2,-2,-2,-2,-2,-2,-2,-2,-2,-2,-2,-2}};
struct Seq {
    string name;
    vector<AA> a;
    int size() const {return int(a.size());}
};
struct Input {
    FILE *fp; char *line=nullptr; size_t cap=0;
    AA lut[256]; string pending;
    explicit Input(const char *path):fp(fopen(path,"r")){
        if(!fp) throw runtime_error("could not open "+string(path));
        memset(lut,20,sizeof(lut));
        for(int i=0;i<A;i++) lut[(AA)alphabet[i]]=lut[alphabet[i]+32]=i;
    }
    ~Input(){free(line); fclose(fp);}
    vector<Seq> read(size_t batch=SIZE_MAX){
        vector<Seq> records;
        size_t n=0;
        if(!pending.empty()) records.push_back({move(pending),{}});
        pending.clear();
        ssize_t len;
        while((len=getline(&line,&cap,fp))>0){
            if(line[0]=='>'){
                char *s=line+1; while(*s && *s<=32) s++;
                string id(s,strcspn(s," \n\r\t"));
                if(n>=batch){pending=move(id);break;}
                records.push_back({move(id),{}});
            }else if(!records.empty()){
                auto &a=records.back().a;
                size_t k=a.size();
                a.resize(k+len);
                for(int j=0;j<len;j++) if((AA)line[j]>32) a[k++]=lut[(AA)line[j]];
                n+=len;
                a.resize(k);
            }
        }
        return records;
    }
};
struct Hit {float bits;string name;};
bool better(const Hit& a,const Hit& b){return a.bits!=b.bits?a.bits>b.bits:a.name<b.name;}
void limit(vector<Hit>& h){
    if(h.size()>4000){nth_element(h.begin(),h.begin()+4000,h.end(),better);h.resize(4000);}
}
int alignLocal(const Seq& q,const Seq& t) {
    struct Cell {int h,f;};
    vector<Cell> row(t.size()+1);
    int best=0;
    for(AA x:q.a){
        int e=0,left=0,diag=0,j=0;
        for(AA y:t.a){
            Cell& c=row[++j];
            c.f=max(c.h-12,c.f-1);
            e=max(left-12,e-1);
            left=max({0,e,c.f,diag+matrix62[x][y]});
            diag=c.h;c.h=left;
            best=max(best,left);
        }
    }
    return best;
}
