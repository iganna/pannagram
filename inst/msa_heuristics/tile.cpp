#include <immintrin.h>
#include <vector>
#include <algorithm>
#include <cstdint>
#include <cmath>
#include <cstdlib>
using namespace std;
// In an 8-row strip lane 7 is the top row, lane 0 the bottom.
// Step t covers (row r, column t-r), r=0..7. The previous vector
// supplies left, and shifting it by one lane supplies the upper cells.
// Codes are four bit planes per vector; ties must match split.cpp.
struct Trace {unsigned char u,l,ue,le;};
static thread_local vector<Trace> buffer;
extern "C" int vsolve(int m,int n,int*a,int*b,int w,double*S,double*A,double*B,int*out){
 try{
 const double neg=-1e100;
 int stride=n+7;
 size_t need=(size_t)((m+15)/16*2)*stride;
 if(buffer.size()<need)buffer.resize(need);
 vector<double> top(n+32,-A[0]),up(n+32,neg),cost(n+64,0);
 vector<int> col(n+64);
 top[0]=0;
 copy(B+1,B+n+1,cost.begin()+24);
 copy(b,b+n,col.begin()+24);
 const __m512d minus=_mm512_set1_pd(neg),edge=_mm512_set1_pd(-B[0]);

 constexpr int K=2;
 for(int base=0;base<m;base+=8*K){
    __m256i offset[K];__m512d fee[K],prev[K],diag[K],vert[K],horiz[K];
    for(int u=0;u<K;u++){
        int offsets[8];double prices[8];
        for(int r=0;r<8;r++){
            int id=min(m-1,base+8*u+r);
            offsets[7-r]=a[id]*w;prices[7-r]=A[id+1];
        }
        offset[u]=_mm256_loadu_si256((__m256i*)offsets);
        fee[u]=_mm512_loadu_pd(prices);
        prev[u]=edge;diag[u]=_mm512_set1_pd(u?-B[0]:top[0]);vert[u]=horiz[u]=minus;
    }
    top[0]=-B[0];
    Trace *trace=buffer.data()+size_t(base/8)*stride;
    auto step=[&](int t,auto boundary) __attribute__((always_inline)){
        __m512d htop=_mm512_set1_pd(top[t]),utop=_mm512_set1_pd(up[t]);
        #pragma GCC unroll 4
        for(int u=0;u<K;u++){
            int j=t-8*u;
            const auto above=_mm512_castsi512_pd(_mm512_alignr_epi64(_mm512_castpd_si512(htop),_mm512_castpd_si512(prev[u]),1));
            const auto oldup=_mm512_castsi512_pd(_mm512_alignr_epi64(_mm512_castpd_si512(utop),_mm512_castpd_si512(vert[u]),1));
            htop=prev[u];utop=vert[u];
            const auto ids=_mm256_add_epi32(offset[u],_mm256_loadu_si256((__m256i*)&col[j+8*K]));
            const auto v=_mm512_add_pd(diag[u],_mm512_i32gather_pd(ids,S,8));
            const auto openU=_mm512_sub_pd(above,_mm512_loadu_pd(&cost[j+8*K]));
            const auto openL=_mm512_sub_pd(prev[u],fee[u]);
            vert[u]=_mm512_max_pd(oldup,openU);
            horiz[u]=_mm512_max_pd(horiz[u],openL);
            auto h=_mm512_max_pd(v,vert[u]);
            if(!boundary||(j>=1&&j<=stride))
                trace[u*stride+j-1]={_mm512_cmp_pd_mask(vert[u],v,_CMP_GT_OQ),_mm512_cmp_pd_mask(horiz[u],h,_CMP_GT_OQ),
                    _mm512_cmp_pd_mask(oldup,openU,_CMP_GT_OQ),_mm512_cmp_pd_mask(horiz[u],openL,_CMP_GT_OQ)};
            prev[u]=_mm512_max_pd(h,horiz[u]);
            diag[u]=above;
            if(boundary&&j<=7){
                int valid=256-(256>>max(0,j));
                prev[u]=_mm512_mask_mov_pd(edge,valid,prev[u]);
                horiz[u]=_mm512_mask_mov_pd(minus,valid,horiz[u]);
                vert[u]=_mm512_mask_mov_pd(minus,valid,vert[u]);
            }
        }
        if(!boundary||t>=8*K){
            top[t-8*K+1]=_mm512_cvtsd_f64(prev[K-1]);
            up[t-8*K+1]=_mm512_cvtsd_f64(vert[K-1]);
        }
    };
    int t=1;
    for(;t<8*K;t++)step(t,true);
    for(;t<=stride;t++)step(t,false);
    for(;t<n+8*K;t++)step(t,true);
 }
 int i=m,j=n,k=0,state=0;
 while(i&&j){
    int r=(i-1)%8,mask=128>>r;
    auto c=buffer[size_t((i-1)/8)*stride+j+r-1];
    if(!state)state=(c.l&mask)?2:((c.u&mask)?1:0);
    if(state==1){--i;if(!(c.ue&mask))state=0;}
    else if(state==2){--j;if(!(c.le&mask))state=0;}
    else{out[2*k]=--i;out[2*k+1]=--j;++k;}
 }
 return k;
 }catch(...){return -1;}
}
