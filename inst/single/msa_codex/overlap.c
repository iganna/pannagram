// Alternative placements near a proposed copy register. Reuse the same DP
// recurrence as ordered, but keep only this hypothesis' diagonal corridor.
#include "chain.c"
double corridor(int m,int n,const int *a,const int *b,int w,const double *s,
                double cost,int delta,int radius,int *links,int *count){
    Band *rows=calloc((size_t)m+1,sizeof(Band));
    Matrix d={.n=n,.w=w,.a=a,.b=b,.s=s,.cost=cost,.rows=rows,
        .h=calloc((size_t)n+1,sizeof(double)),.up=calloc((size_t)n+1,sizeof(double))};
    unsigned char *trace=NULL;
    double score=-1;
    if(!rows||!d.h||!d.up)goto end;
    size_t size=0;
    rows[0].lo=1;
    for(int i=1;i<=m;i++){
        int l=i+delta-radius,r=i+delta+radius;
        rows[i].lo=l<1?1:l;
        rows[i].hi=r>n?n:(r<0?0:r);
        rows[i].offset=size;
        if(rows[i].lo<=rows[i].hi)size+=rows[i].hi-rows[i].lo+1;
    }
    trace=malloc(size+1);
    if(!trace)goto end;
    fill(&d,1,m,trace);
    int i=d.ei,j=d.ej,state=0,k=0;
    while(i&&j&&j>=rows[i].lo&&j<=rows[i].hi){
        int code=trace[rows[i].offset+j-rows[i].lo];
        if(!state)state=code&3;
        if(!state)break;
        if(state==1){links[2*k]=--i;links[2*k+1]=--j;k++;state=0;}
        else if(state==2){i--;if(!(code&4))state=0;}
        else{j--;if(!(code&8))state=0;}
    }
    *count=k;
    score=d.best;
end:
    free(d.h);free(d.up);free(rows);free(trace);
    return score;
}
