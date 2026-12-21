// Anchor on locally unambiguous exact words. Compute only inter-anchor rectangles.
#include "overlap.c"
typedef struct { uint64_t word; int pos; } Hit;
static uint64_t bucket(uint64_t w,int bits){return (w*11400714819323198485ull)>>(64-bits);}
static void index_words(const int *x,int n,int k,int bits,Hit *hits,int *heads,int *next){
    uint64_t w=0,mask=(1ull<<(2*k))-1;
    for(int i=0;i<n;i++){
        w=((w<<2)|x[i])&mask;
        if(i+1<k)continue;
        int j=i+1-k,h=bucket(w,bits);
        hits[j]=(Hit){w,j};next[j]=heads[h];heads[h]=j;
    }
}
// The inner rectangle is global. Outer ends use the original local recurrence.
static int bridge(int m,int n,const int *a,const int *b,int w,const double *s,
        double gap,int delta,int rad,int outer,double base,int *out,long long *cells){
    if(!m||!n)return 0;
    if(outer || (long long)m*n>(long long)m*(2*rad+1)){
        int count=0;
        *cells+=(long long)m*(n<2*rad+1?n:2*rad+1);
        if(corridor(m,n,a,b,w,s,gap,delta,rad,out,&count)<0)return -1;
        for(int i=0;i<count/2;i++)for(int t=0;t<2;t++){
            int u=2*i+t,v=2*(count-1-i)+t,z=out[u];out[u]=out[v];out[v]=z;
        }
        return count;
    }
    *cells+=(long long)m*n;
    double *h=malloc((n+1)*sizeof(double)),*up=malloc((n+1)*sizeof(double));
    unsigned char *trace=malloc((size_t)m*n);
    int count=-1;
    if(!h||!up||!trace)goto done;
    for(int j=0;j<=n;j++){h[j]=j?base-gap:base;up[j]=-INFINITY;}
    for(int i=1;i<=m;i++){
        double prev=h[0],left=-INFINITY;h[0]=base-gap;
        for(int j=1;j<=n;j++){
            unsigned char code=1;
            if(up[j]>h[j]-gap)code|=4;else up[j]=h[j]-gap;
            if(left>h[j-1]-gap)code|=8;else left=h[j-1]-gap;
            double v=prev+s[a[i-1]*w+b[j-1]];prev=h[j];
            if(up[j]>v){v=up[j];code=(code&12)|2;}
            if(left>v){v=left;code=(code&12)|3;}
            trace[(size_t)(i-1)*n+j-1]=code;h[j]=v;
        }
    }
    count=0;
    int i=m,j=n,state=0;
    while(i&&j){
        int c=trace[(size_t)(i-1)*n+j-1];
        if(!state)state=c&3;
        if(state==1){out[2*count]=--i;out[2*count+1]=--j;count++;state=0;}
        else if(state==2){i--;if(!(c&4))state=0;}
        else {j--;if(!(c&8))state=0;}
    }
    for(i=0;i<count/2;i++)for(int t=0;t<2;t++){
        int u=2*i+t,v=2*(count-1-i)+t,z=out[u];out[u]=out[v];out[v]=z;
    }
done:free(h);free(up);free(trace);return count;
}
int sparse(int m,int n,const int *a,const int *b,int w,const double *s,double gap,
           int delta,int rad,const int *x,const int *y,int k,int *out,long long *stats){
    int bits=1;while((1ull<<bits)<(uint64_t)n)bits++;
    size_t size=1ull<<bits;
    int *heads=malloc(size*sizeof(int)),*next=malloc(n*sizeof(int)),*cursor=malloc(size*sizeof(int));
    Hit *hits=malloc(n*sizeof(Hit));
    int count=-1;
    if(!heads||!next||!hits||!cursor)goto done;
    memset(heads,255,size*sizeof(int));
    index_words(y,n,k,bits,hits,heads,next);
    memcpy(cursor,heads,size*sizeof(int));
    count=0;
    int u=0,v=0;
    uint64_t word=0,mask=(1ull<<(2*k))-1;
    // Scan backwards so a per-bucket cursor can discard out-of-band hits.
    int *seeds=malloc(m*sizeof(int));
    if(!seeds){count=-1;goto done;}
    for(int i=m-1;i>=0;i--){
        word=(word>>2)|((uint64_t)x[i]<<(2*(k-1)));
        seeds[i]=-1;
        if(i+k>m)continue;
        int h=bucket(word&mask,bits),p=cursor[h];
        while(p>=0&&p>i+delta+rad)p=next[p];
        cursor[h]=p;
        for(;p>=0&&p>=i+delta-rad;p=next[p])if(hits[p].word==word){
            if(seeds[i]>=0){seeds[i]=-1;break;}
            seeds[i]=p;
        }
    }
    int stop=0;double base=0;
    for(int i=0;i<=m;i++){
        int j=i==m?n:seeds[i];
        if(i<stop||j<v)continue;
        int begin=i,end=i;
        if(i<m){
            end=i+k;
            while(end<m&&j+end-i<n&&x[end]==y[j+end-i])end++;
            stop=end;
            // Keep a central core. Let the DP resolve ties at either boundary.
            int pad=(k-1)/2;
            begin+=pad;end-=pad;j+=pad;
        }
        int r=bridge(begin-u,j-v,a+u,b+v,w,s,gap,delta+u-v,rad,!u||i==m,base,out+2*count,stats);
        if(r<0){count=-1;break;}
        for(int t=count;t<count+r;t++){out[2*t]+=u;out[2*t+1]+=v;}
        for(int t=count;t<count+r;t++){
            int p=out[2*t],q=out[2*t+1];
            if(t){
                if(p>out[2*t-2]+1)base-=gap;
                if(q>out[2*t-1]+1)base-=gap;
            }
            base+=s[a[p]*w+b[q]];
        }
        count+=r;
        if(i==m)break;
        if(count){
            if(begin>out[2*count-2]+1)base-=gap;
            if(j>out[2*count-1]+1)base-=gap;
        }
        u=begin;v=j;
        while(u<end){
            base+=s[a[u]*w+b[v]];
            out[2*count]=u++;out[2*count+1]=v++;count++;stats[1]++;
        }
    }
    free(seeds);
done:free(heads);free(next);free(hits);free(cursor);return count;
}

// Same lexicographic splice rule as haplo.merge.
static void gains(int n,const int *p,int step,const int *a,const int *b,int w,
                  const double *s,double gap,double *tot){
    tot[0]=0;
    for(int t=0;t<n;t++){
        int i=p[0],j=p[1];
        tot[t+1]=tot[t]+s[a[i]*w+b[j]];
        if(t)tot[t+1]-=gap*((abs(i-p[-step])>1)+(abs(j-p[1-step])>1));
        if(t+1<n)p+=step;
    }
}
int splice_paths(int n,int m,const int *p,const int *q,const int *a,const int *b,
                 int w,const double *s,double gap,int *cut){
    double *f=malloc((n+1)*sizeof(double)),*r=malloc((m+1)*sizeof(double));
    if(!f||!r){free(f);free(r);return -1;}
    gains(n,p,2,a,b,w,s,gap,f);
    gains(m,m?q+2*(m-1):q,-2,a,b,w,s,gap,r);
    int x=f[n]>=r[m]?n:0,y=f[n]>=r[m]?m:0;
    double best=f[n]>=r[m]?f[n]:r[m];
    int u=0,top=0;
    for(int v=0;v<m;v++){
        int i=q[2*v],j=q[2*v+1];
        while(u<n&&p[2*u]<i&&p[2*u+1]<j){
            u++;if(!top||f[u]>=f[top])top=u;
        }
        if(!u)continue;
        for(int z=0;z<2;z++){
            int t=z?u:top;
            double val=f[t]+r[m-v]-gap*((i>p[2*t-2]+1)+(j>p[2*t-1]+1));
            if(val>best||(val==best&&(t>x||(t==x&&v>y)))){
                best=val;x=t;y=v;
            }
        }
    }
    cut[0]=x;cut[1]=y;
    free(f);free(r);return 0;
}
