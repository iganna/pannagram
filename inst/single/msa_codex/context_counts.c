#include <stdlib.h>
#include <math.h>
// Packed base-4 context of length d. Each row tracks four symbols plus total.
int prefix_bits(const unsigned char *x,int n,int d,double *out){
    if(d<0 || d>10 || d>n)return -1;
    unsigned size=1u<<(2*d),mask=size-1;
    int (*counts)[5]=calloc(size,sizeof(*counts));
    if(!counts)return -1;
    unsigned key=0;
    for(int i=0;i<n;++i){
        if(x[i]>=4){free(counts);return -1;}
        if(i>=d){counts[key][x[i]]++;counts[key][4]++;}
        key=((key<<2)+x[i])&mask;
    }
    out[0]=0;
    key=0;
    for(int i=0;i<n;++i){
        out[i+1]=out[i]+(i<d?2.:log2((counts[key][4]+1.)/(counts[key][x[i]]-.5)));
        key=((key<<2)+x[i])&mask;
    }
    free(counts);
    return 0;
}
