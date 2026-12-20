// Process eight consecutive columns. With nonnegative opening cost, reopening
// a horizontal gap from itself never improves it. Thus the horizontal state
// is an exclusive prefix maximum over (diagonal/vertical/local winner - cost).
#if defined(__x86_64__) && defined(__GNUC__)
#include <immintrin.h>
__attribute__((target("avx512f")))
static int scan8(Matrix *d,int i,Band r,const double *s,unsigned char *dst,
                 double *prev,double *cur,double *left,double *best){
    int j=r.lo;
    const __m512d gap=_mm512_set1_pd(d->cost),zero=_mm512_setzero_pd();
    const __m512i back=_mm512_set_epi64(6,5,4,3,2,1,0,7);
    __m512d diagonal=_mm512_set1_pd(*prev);
    __m512d carry=_mm512_set1_pd(*left);
    __m512d last=_mm512_set1_pd(*cur);
    __m512d record=_mm512_set1_pd(*best);
    for(;j+7<=r.hi;j+=8){
        __m512d old=_mm512_loadu_pd(d->h+j);
        __m512d above=_mm512_loadu_pd(d->up+j);
        __m512d open=_mm512_sub_pd(old,gap);
        __m512d up=_mm512_max_pd(above,open);
        _mm512_storeu_pd(d->up+j,up);
        __m512d diag=_mm512_mask_permutexvar_pd(diagonal,0xfe,back,old);
        diagonal=_mm512_permutexvar_pd(_mm512_set1_epi64(7),old);
        __m256i ids=_mm256_loadu_si256((const __m256i*)(d->b+j-1));
        __m512d hit=_mm512_add_pd(diag,_mm512_i32gather_pd(ids,s,8));
        __m512d local=_mm512_max_pd(hit,zero);
        __m512d base=_mm512_max_pd(up,local);
        __m512d prefix=_mm512_permutexvar_pd(back,base);
        prefix=_mm512_mask_mov_pd(prefix,1,last);
        __m512d from=_mm512_max_pd(_mm512_sub_pd(prefix,gap),carry);
        from=_mm512_mask_max_pd(from,0xfe,from,_mm512_permutexvar_pd(back,from));
        from=_mm512_mask_max_pd(from,0xfc,from,_mm512_permutexvar_pd(_mm512_set_epi64(5,4,3,2,1,0,7,6),from));
        from=_mm512_mask_max_pd(from,0xf0,from,_mm512_permutexvar_pd(_mm512_set_epi64(3,2,1,0,7,6,5,4),from));
        __m512d value=_mm512_max_pd(from,base);
        _mm512_storeu_pd(d->h+j,value);
        if(dst){
            __m512d prior=_mm512_mask_permutexvar_pd(last,0xfe,back,value);
            __m512i code=_mm512_maskz_set1_epi64(_mm512_cmp_pd_mask(hit,zero,_CMP_GT_OQ),1);
            code=_mm512_mask_set1_epi64(code,_mm512_cmp_pd_mask(up,local,_CMP_GT_OQ),2);
            code=_mm512_mask_set1_epi64(code,_mm512_cmp_pd_mask(from,base,_CMP_GT_OQ),3);
            code=_mm512_mask_add_epi64(code,_mm512_cmp_pd_mask(above,open,_CMP_GT_OQ),code,_mm512_set1_epi64(4));
            code=_mm512_mask_add_epi64(code,_mm512_cmp_pd_mask(from,_mm512_sub_pd(prior,gap),_CMP_GT_OQ),code,_mm512_set1_epi64(8));
            _mm512_mask_cvtepi64_storeu_epi8(dst+j-r.lo,0xff,code);
        }
        carry=_mm512_permutexvar_pd(_mm512_set1_epi64(7),from);
        last=_mm512_permutexvar_pd(_mm512_set1_epi64(7),value);
        if(_mm512_cmp_pd_mask(value,record,_CMP_GT_OQ)){
            *best=_mm512_reduce_max_pd(value);
            record=_mm512_set1_pd(*best);
            d->ei=i;d->ej=j+__builtin_ctz(_mm512_cmp_pd_mask(value,record,_CMP_EQ_OQ));
        }
    }
    *prev=_mm512_cvtsd_f64(diagonal);
    *cur=_mm512_cvtsd_f64(last);
    *left=_mm512_cvtsd_f64(carry);
    return j;
}
#endif
