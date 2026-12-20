// Local monotone chain. A run skipping any positive number of columns
// on one axis costs one opening. Bits 2 and 3 record gap extensions.
#include <stdlib.h>
#include <stdint.h>
double chain(int m,int n,const int *a,const int *b,int width,const double *scores,
             double cost,unsigned char *path,int *end) {
    double *h=calloc((size_t)n+1,sizeof(double)),*up=calloc((size_t)n+1,sizeof(double));
    if(!h||!up){free(h);free(up);return -1;}
    double best=0;
    for(int j=0;j<=n;j++)up[j]=-cost;
    for(int i=1;i<=m;i++){
        double left=-cost,prev=0;
        const double *s=scores+(size_t)a[i-1]*width;
        for(int j=1;j<=n;j++){
            unsigned char code=0;
            if(up[j]>h[j]-cost)code|=4;else up[j]=h[j]-cost;
            if(left>h[j-1]-cost)code|=8;else left=h[j-1]-cost;
            double v=prev+s[b[j-1]];
            prev=h[j];
            if(v>0)code|=1;else v=0;
            if(up[j]>v){v=up[j];code=(code&12)|2;}
            if(left>v){v=left;code=(code&12)|3;}
            h[j]=v;
            path[(size_t)(i-1)*n+j-1]=code;
            if(v>best){best=v;end[0]=i;end[1]=j;}
        }
    }
    free(h);free(up);return best;
}

#include <math.h>
#include <float.h>
#include <string.h>

// Every proposed chain is feasible. Hash collisions, repeats or poor seeds
// can only weaken the lower bound. No seed is required in the final path.
static double seed_bound(int m,int n,const int *a,const int *b,int w,
                         const double *s,double cost,const int *target,const int *canon) {
    int k=1;
    size_t size=2;
    while(size<(size_t)n*2) size*=2;
    while(k<31 && (UINT64_C(1)<<(2*k))<(uint64_t)n*n) k++;
    int *tab=calloc(size,sizeof(int));
    int *tails=malloc(((size_t)m+1)*sizeof(int));
    int *previous=malloc((size_t)m*sizeof(int));
    int *hit=malloc((size_t)m*sizeof(int));
    if(!tab||!tails||!previous||!hit){
        free(tab);free(tails);free(previous);free(hit);return 0;
    }
    uint64_t power=1,hash=0;
    const uint64_t base=1000003;
    for(int i=0;i<k;i++)power*=base;
    for(int j=0;j<n;j++){
        hash=hash*base+canon[b[j]]+1;
        if(j>=k)hash-=power*(canon[b[j-k]]+1);
        if(j+1>=k){
            size_t slot=(hash^(hash>>32))&(size-1);
            tab[slot]=tab[slot]?-1:j+1;
        }
    }
    // Longest increasing subsequence of unique word hits. Compress
    // overlapping words to disjoint anchors only after choosing the chain.
    int length=0;
    hash=0;
    for(int i=0;i<m;i++){
        hash=hash*base+target[a[i]]+1;
        if(i>=k)hash-=power*(target[a[i-k]]+1);
        int p=i-k+1;
        if(p<0)continue;
        int q=tab[(hash^(hash>>32))&(size-1)]-k;
        if(q<0)continue;
        int t=0;
        while(t<k && target[a[p+t]]==canon[b[q+t]])t++;
        if(t<k)continue;
        int l=0,r=length;
        while(l<r){
            int mid=l+(r-l)/2;
            if(hit[tails[mid]]<q)l=mid+1;else r=mid;
        }
        hit[p]=q;
        previous[p]=l?tails[l-1]:-1;
        tails[l]=p;
        if(l==length)length++;
    }
    for(int t=length-1;t>0;t--)tails[t-1]=previous[tails[t]];
    int x=0,y=0;
    double v=0,best=0;
    for(int i=0;i<=length;i++){
        int p=i==length?m:tails[i],q=i==length?n:hit[p];
        if(p<x||q<y)continue;
        while(x<p && y<q){
            v=fmax(0,v+s[(size_t)a[x++]*w+b[y++]]);
            if(v>best)best=v;
        }
        if(x<p||y<q)v=fmax(0,v-cost);
        x=p;y=q;
        if(i<length)for(int t=0;t<k;t++){
            v=fmax(0,v+s[(size_t)a[x++]*w+b[y++]]);
            if(v>best)best=v;
        }
    }
    free(tab);free(tails);free(previous);free(hit);
    return best;
}

typedef struct {
    int lo,hi;
    size_t offset;
    double *saved;
} Band;

typedef struct {
    int n,w,ei,ej;
    const int *a,*b;
    const double *s;
    double *h,*up,cost,best;
    Band *rows;
} Matrix;
#include "chain_scan.h"

// Cell order, priorities on ties and double operations match chain().
static void fill(Matrix *d,int first,int last,unsigned char *trace) {
    double *h=d->h,*up=d->up,cost=d->cost,best=d->best;
    for(int i=first;i<=last;i++){
        Band r=d->rows[i],prior=d->rows[i-1];
        const double *s=d->s+(size_t)d->a[i-1]*d->w;
        double prev=r.lo>prior.lo && r.lo-1<=prior.hi?h[r.lo-1]:0;
        double left=-cost,cur=0;
        for(int j=prior.hi+1;j<=r.hi;j++){
            h[j]=0;up[j]=-cost;
        }
        unsigned char *dst=trace?trace+r.offset:NULL;
        int j=r.lo;
#if defined(__x86_64__) && defined(__GNUC__)
        if(r.hi-r.lo>=15 && cost>=0 && __builtin_cpu_supports("avx512f"))
            j=scan8(d,i,r,s,dst,&prev,&cur,&left,&best);
#endif
        for(;j<=r.hi;j++){
            unsigned char code=0;
            if(up[j]>h[j]-cost)code|=4;else up[j]=h[j]-cost;
            if(left>cur-cost)code|=8;else left=cur-cost;
            double v=prev+s[d->b[j-1]];
            prev=h[j];
            if(v>0)code|=1;else v=0;
            if(up[j]>v){v=up[j];code=(code&12)|2;}
            if(left>v){v=left;code=(code&12)|3;}
            h[j]=cur=v;
            if(dst)dst[j-r.lo]=code;
            if(v>best){best=v;d->ei=i;d->ej=j;}
        }
    }
    d->best=best;
}

double bounded(int m,int n,const int *a,const int *b,int height,int w,
               const double *s,double cost,int *links,size_t *stats) {
    if(!m||!n)return 0;
    double answer=-1;
    double *x=calloc((size_t)m+1,sizeof(double)),*y=calloc((size_t)n+1,sizeof(double));
    double *ma=calloc(height,sizeof(double)),*mb=calloc(w,sizeof(double));
    int *target=calloc(height,sizeof(int)),*canon=calloc(w,sizeof(int));
    Band *rows=calloc((size_t)m+1,sizeof(Band));
    unsigned char *trace=NULL;
    Matrix d={.n=n,.w=w,.a=a,.b=b,.s=s,.cost=cost,.rows=rows,
              .h=calloc((size_t)n+1,sizeof(double)),.up=calloc((size_t)n+1,sizeof(double))};
    if(!x||!y||!ma||!mb||!target||!canon||!rows||!d.h||!d.up)goto done;
    for(int u=0;u<height;u++)for(int v=0;v<w;v++){
        double score=s[(size_t)u*w+v];
        if(score>ma[u]){ma[u]=score;target[u]=v;}
        if(score>mb[v]){mb[v]=score;canon[v]=u;}
    }
    for(int i=1;i<=m;i++)x[i]=x[i-1]+ma[a[i-1]];
    for(int j=1;j<=n;j++)y[j]=y[j-1]+mb[b[j-1]];
    for(int v=0;v<w;v++)canon[v]=target[canon[v]];
    double lb=seed_bound(m,n,a,b,w,s,cost,target,canon);
    // Also try any one long indel, in a linear scan of the two end diagonals.
    int len=m<n?m:n;
    double left=0,right=0;
    for(int i=0;i<len;i++){
        right=fmax(0,fmax(right,left-cost)+s[(size_t)a[m-len+i]*w+b[n-len+i]]);
        left=fmax(0,left+s[(size_t)a[i]*w+b[i]]);
        lb=fmax(lb,fmax(left,right));
    }
    // Guard both summation roundoff and equality at the boundary.
    lb-=32*DBL_EPSILON*((double)m+n+1)*(x[m]+y[n]+fabs(cost)+1);
    int lo=1,hi=0;
    size_t cells=0;
    rows[0].lo=1;
    for(int i=1;i<=m;i++){
        while(lo<=n && y[lo]+(x[m]-x[i])<lb)lo++;
        while(hi<n && x[i]+(y[n]-y[hi+1])>=lb)hi++;
        rows[i].lo=lo;rows[i].hi=hi;
        if(hi>=lo)cells+=hi-lo+1;
    }
    // Recompute one stripe at a time for large traces. Checkpoints store
    // both H and U, since a long deletion may span several stripes.
    int step=cells<=64*1024*1024?m:(int)ceil(sqrt(16.0*m));
    if(step>m)step=m;
    size_t peak=0,bytes=0;
    for(int first=1;first<=m;first+=step){
        int last=m-first<step?m:first+step-1;
        size_t used=0;
        for(int i=first;i<=last;i++){
            rows[i].offset=used;
            if(rows[i].hi>=rows[i].lo)used+=rows[i].hi-rows[i].lo+1;
        }
        if(used>peak)peak=used;
        if(step==m){
            trace=malloc(peak+1);
            if(!trace)goto done;
        }
        fill(&d,first,last,trace);
        if(last<m){
            Band *r=rows+last;
            size_t count=r->hi>=r->lo?r->hi-r->lo+1:0;
            r->saved=malloc((2*count+1)*sizeof(double));
            if(!r->saved)goto done;
            bytes+=2*count*sizeof(double);
            memcpy(r->saved,d.h+r->lo,count*sizeof(double));
            memcpy(r->saved+count,d.up+r->lo,count*sizeof(double));
        }
    }
    if(!trace)trace=malloc(peak+1);
    if(!trace)goto done;
    int i=d.ei,j=d.ej,state=0,num=0;
    size_t replay=0;
    while(i&&j){
        int start=((i-1)/step)*step;
        if(step<m){
            Band r=rows[start];
            if(start && r.hi>=r.lo){
                size_t count=r.hi-r.lo+1;
                memcpy(d.h+r.lo,r.saved,count*sizeof(double));
                memcpy(d.up+r.lo,r.saved+count,count*sizeof(double));
            }
            fill(&d,start+1,i,trace);
            replay+=rows[i].offset+rows[i].hi-rows[i].lo+1;
        }
        while(i>start && j){
            Band r=rows[i];
            if(j<r.lo||j>r.hi){i=0;break;}
            int code=trace[r.offset+j-r.lo];
            if(!state)state=code&3;
            if(!state){i=0;break;}
            if(state==1){links[2*num]=--i;links[2*num+1]=--j;num++;state=0;}
            else if(state==2){i--;if(!(code&4))state=0;}
            else{j--;if(!(code&8))state=0;}
        }
    }
    stats[0]=num;stats[1]=cells;stats[2]=peak+bytes;stats[3]=replay;
    answer=d.best;
done:
    if(rows)for(int i=0;i<=m;i++)free(rows[i].saved);
    free(rows);free(trace);free(d.h);free(d.up);
    free(ma);free(mb);free(x);free(y);free(target);free(canon);
    return answer;
}

// Each context is a base-4 number. Shift two bits rather than slicing
// a d-letter substring at every step of every Markov model.
double context_bits(const unsigned char *x,int n,int order){
    size_t classes=(size_t)1<<(2*order),key=0;
    uint64_t (*counts)[5]=calloc(classes,sizeof(*counts));
    if(!counts)return -1;
    double bits=log2((order+1)*(order+2))+2*order;
    for(int i=0;i<n;i++){
        unsigned v=x[i];
        if(i>=order){
            uint64_t *row=counts[key];
            bits+=log2((double)(row[4]+4)/(row[v]+1));
            row[v]+=2;
            row[4]+=2;
        }
        key=((key<<2)|v)&(classes-1);
    }
    free(counts);
    return bits;
}
