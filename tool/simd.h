#pragma once
// Fast approximate seed verification and a saturating affine-gap filter.
#include "base.h"
// Approximate off-diagonal BLOSUM62 with two 16-entry tables on
// overlapping fields of the XOR. Add the remaining identity score separately.
const AA simcode[A]={54,71,101,96,119,69,68,43,93,60,59,70,58,29,14,49,123,87,25,56,127};
const AA group[A]={0,1,2,3,4,5,3,6,7,8,8,1,8,9,10,11,11,12,9,8,14};
const AA scoreLow[16]={3,4,3,3,5,3,3,3,2,1,2,1,2,2,2,2};
const AA scoreHigh[16]={4,3,0,4,2,2,0,3,2,4,1,1,0,2,2,2};

#ifdef __AVX2__
#include <immintrin.h>
using V = __m256i;
inline V load(const void* p) {return _mm256_loadu_si256((const V*)p);}
inline V bcast(int x) {return _mm256_set1_epi8(x);}
inline V vmax(V x,V y){return _mm256_max_epi8(x,y);}
inline int maxlane(V x){
    __m128i m = _mm_max_epi8(_mm256_castsi256_si128(x),_mm256_extracti128_si256(x,1));
    m=_mm_max_epi8(m,_mm_srli_si128(m,8));
    m=_mm_max_epi8(m,_mm_srli_si128(m,4));
    m=_mm_max_epi8(m,_mm_srli_si128(m,2));
    m=_mm_max_epi8(m,_mm_srli_si128(m,1));
    return _mm_extract_epi8(m,0);
}
inline V table16(const AA* v){return _mm256_broadcastsi128_si256(_mm_loadu_si128((const __m128i*)v));}
inline int context(V a,V b,V bonus) {
    V dif=_mm256_xor_si256(a,b);
    V x=_mm256_shuffle_epi8(table16(scoreLow),dif);
    V y=_mm256_shuffle_epi8(table16(scoreHigh),_mm256_and_si256(_mm256_srli_epi16(dif,3),bcast(15)));
    V z=_mm256_and_si256(_mm256_cmpeq_epi8(a,b),bonus);
    V v=_mm256_sad_epu8(_mm256_add_epi8(_mm256_add_epi8(x,y),z),bcast(0));
    v=_mm256_subs_epu16(v,_mm256_setr_epi64x(48,0,0,48));
    __m128i t=_mm_add_epi32(_mm256_castsi256_si128(v),_mm256_extracti128_si256(v,1));
    return _mm_cvtsi128_si32(t)+_mm_extract_epi32(t,2)-96;
}

struct Band32 {
    struct Sub {V lo,hi;};
    Sub sub[A];
    V carry;
    Band32(){
        for(int i=0;i<A;i++){
            AA tmp[32]{};
            memcpy(tmp,matrix62[i],A);
            sub[i]={table16(tmp),table16(tmp+16)};
        }
        carry=_mm256_setr_epi8(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16);
    }
    // Each new row moves one column to the right. This keeps diagonal
    // predecessors in the same lane. Horizontal gaps use a prefix maximum.
    static inline V dec(V a,int x){return _mm256_subs_epu8(a,bcast(x));}
    template<int D> static inline V spread(V a){
        return vmax(a,dec(_mm256_slli_si256(a,D),D));
    }
    int score(const AA* q,int n,const AA* t,int m,int d)const{
        V h=bcast(0),g=bcast(0),best=bcast(0);
        int end=min(n,m-d+16);
        for(int i=max(0,-d-15);i<end;i++){
            V v=load(t+(i+d-16));
            const auto& row=sub[q[i]];
            V a=_mm256_shuffle_epi8(row.lo,v),b=_mm256_shuffle_epi8(row.hi,v);
            V s=_mm256_blendv_epi8(a,b,_mm256_cmpgt_epi8(v,bcast(15)));
            V match=_mm256_adds_epi8(h,s);
            g=_mm256_alignr_epi8(_mm256_permute2x128_si256(g,g,0x81),g,1);
            h=vmax(match,g);
            best=vmax(best,h);
            V u=spread<8>(spread<4>(spread<2>(spread<1>(dec(h,11)))));
            V c=_mm256_permute2x128_si256(u,u,8);
            V f=dec(g,1);
            c=_mm256_subs_epu8(_mm256_shuffle_epi8(c,bcast(15)),carry);
            h=vmax(h,vmax(u,c));
            g=vmax(f,dec(h,12));
        }
        return maxlane(best);
    }
};
#else
// Scalar implementation of the same filters for CPUs without AVX2.
using V = const AA*;
inline V load(const AA* p){return p;}
inline int context(V a,V b,V bonus) {
    int part[4]={};
    for(int i=0;i<32;i++){
        AA x=a[i]^b[i];
        int s=(x&128?0:scoreLow[x&15])+scoreHigh[(x>>3)&15];
        part[i/8]+=s-6+(x==0?bonus[i]:0);
    }
    return max(0,part[0])+part[1]+part[2]+max(0,part[3]);
}
struct Band32 {
    int score(const AA* q,int n,const AA* t,int m,int d)const{
        int h[32]={},g[33]={},best=0;
        for(int i=max(0,-d-15);i<min(n,m-d+16);i++){
            int horizontal=0;
            for(int k=0;k<32;k++){
                int diag=h[k]+matrix62[q[i]][t[i+d-16+k]];
                h[k]=min(127,max({0,horizontal,g[k+1],diag}));
                g[k]=max(g[k+1]-1,h[k]-12);
                horizontal=max(horizontal-1,h[k]-12);
                best=max(best,h[k]);
            }
        }
        return best;
    }
};
#endif
