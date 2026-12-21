// Compute both directional gap-run lists in one scan. A double gap
// advances neither sequence, so it leaves both counters unchanged.
void run_stats(const char *x,const char *y,int width,int *a,int *b,int *stats){
    int n=0,e=0,u=0,v=0,i=0,j=0;
    for(int k=0;k<width;k++){
        if(x[k]=='-'){u+=y[k]!='-';continue;}
        if(y[k]=='-'){v++;continue;}
        if(u){a[i++]=u;u=0;}
        if(v){b[j++]=v;v=0;}
        n++;e+=x[k]!=y[k];
    }
    if(u)a[i++]=u;
    if(v)b[j++]=v;
    stats[0]=n;stats[1]=e;stats[2]=i;stats[3]=j;
}
