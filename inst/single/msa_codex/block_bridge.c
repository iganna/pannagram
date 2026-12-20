#include "sparse.c"
// Refine the intervals between already paired conserved block cores.
int connect_blocks(int m,int n,const int *a,const int *b,int w,const double *s,
                   double gap,int rad,const int *blocks,int count,int *out,long long *cells){
    int u=0,v=0,t=0;
    for(int z=0;z<=count;z++){
        int i=z<count?blocks[3*z]:m,j=z<count?blocks[3*z+1]:n;
        int len=z<count?blocks[3*z+2]:0;
        if(i<u||j<v||len<0||i+len>m||j+len>n)return -2;
        int x=i-u,y=j-v;
        int delta=!z&&y>x?y-x:0;
        int r=bridge(x,y,a+u,b+v,w,s,gap,delta,rad,0,0,out+2*t,cells);
        if(r<0)return -1;
        for(int p=t;p<t+r;p++){out[2*p]+=u;out[2*p+1]+=v;}
        t+=r;
        for(int p=0;p<len;p++){out[2*t]=i+p;out[2*t+1]=j+p;t++;}
        u=i+len;v=j+len;
    }
    return t;
}
