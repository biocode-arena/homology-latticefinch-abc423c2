#pragma once
// Banded sum of alignment weights, in probability space with row rescaling.
#include "base.h"


const float bg[A]={.075,.052,.045,.054,.025,.034,.054,.074,.026,.068,.099,.058,.025,.047,.039,.057,.051,.013,.032,.072,0};
struct Model {
    double odds[A][A];
    double cont,op,ext;
    float bias;
    Model(){
        double scale=.395;
        double p=.025;
        cont=1-2*p-.005;
        ext=.72;
        op=p*(1-ext)/cont;
        bias=.32;
        for(int i=0;i<A;i++)for(int j=0;j<A;j++)odds[i][j]=exp2(matrix62[i][j]*scale);
        // Symmetric matrix scaling to give the chosen amino acid marginals.
        for(int k=0;k<16;k++){
            double v[A]{};
            for(int i=0;i<20;i++){
                for(int j=0;j<20;j++)v[i]+=odds[i][j]*bg[j];
                v[i]=1/sqrt(v[i]);
            }
            for(int i=0;i<20;i++)for(int j=0;j<20;j++)odds[i][j]*=v[i]*v[j];
        }
        for(int i=0;i<A;i++)for(int j=0;j<A;j++)odds[i][j]*=cont;
    }
    vector<float> comp(const Seq& s)const{
        vector<float> weights(s.size());
        const int span=30;
        for(int i=0;i<s.size();i++){
            double v=0;
            int l=max(0,i-span),r=min(s.size(),i+span+1);
            auto row=odds[s.a[i]];
            for(int j=l;j<r;j++)v+=row[s.a[j]];
            v=(v-row[s.a[i]])/cont;
            double ratio=(v+12)/(r-l-1+12);
            weights[i]=pow(max(0.9,ratio),-bias);
        }
        // A short high-scoring self match at a small lag indicates a
        // tandem repeat. Soften such runs rather than masking whole proteins.
        vector<int> peak(s.size());
        for(int lag=1;lag<=14;lag++){
            int val=0;
            for(int j=lag;j<s.size();j++){
                val+=matrix62[s.a[j]][s.a[j-lag]];
                if(j>=lag+16)val-=matrix62[s.a[j-16]][s.a[j-16-lag]];
                if(val>30 && j>=lag+6){
                    peak[j-6]=max(peak[j-6],val);
                    peak[j-lag-6]=max(peak[j-lag-6],val);
                }
            }
        }
        for(int i=0;i<s.size();i++)if(peak[i]>30){
            float f=exp2f(-.018f*(peak[i]-30));
            weights[i]*=f;
        }
        return weights;
    }
    // start is the sum entering a match on the next diagonal step,
    // including a fresh local start. A gap has a geometric length law.
    // del and the running ins hold the contributions of open gaps.
    struct Cell {double start,del;};
    double calc(const Seq& q,const Seq& t,const vector<float>& qw,const vector<float>& tw,int diag0=0,int radius=10000000)const{
        static thread_local vector<Cell> buf;
        int first=max(0,diag0-radius),last=min(t.size(),q.size()+diag0+radius);
        if(last<=first)return 0;
        buf.assign(last-first,{1,0});
        double tot=0,restart=1,scale=0;
        int stop=min(q.size(),t.size()-diag0+radius);
        for(int i=max(0,-diag0-radius);i<stop;i++){
            int l=max(0,i+diag0-radius),r=min(t.size(),i+diag0+radius+1);
            double ins=0,diag=(l>first?buf[l-first-1].start:restart),rowtot=0;
            const double *a=odds[q.a[i]];
            double f=qw[i];
            for(int j=l;j<r;j++){
                Cell &c=buf[j-first];
                double m=diag*a[t.a[j]]*f*tw[j];
                diag=c.start;
                c.start=restart+m+ins+c.del;
                c.del=c.del*ext+m*op;
                ins=ins*ext+m*op;
                rowtot+=m;
            }
            tot+=rowtot;
            if(tot>0x1p750){
                scale+=600;
                restart*=0x1p-600;
                tot*=0x1p-600;
                for(int j=l;j<r;j++){
                    buf[j-first].start*=0x1p-600;
                    buf[j-first].del*=0x1p-600;
                }
                // Columns to the right of the band have not yet been visited.
                for(int j=r;j<last;j++)buf[j-first].start=restart;
            }
        }
        return log2(tot)+scale;
    }
};
