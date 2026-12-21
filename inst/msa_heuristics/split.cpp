#include<vector>
#include<algorithm>
using namespace std;
// Global alignment. Skipping columns of B inserts a gap at cut i of A.
extern "C" int solve(int m,int n,int*a,int*b,int w,double*S,double*A,double*B,int*out){
 try{
 vector<double> h(n+1),up(n+1,-1e100);
 vector<unsigned char> trace((size_t)m*n);
 for(int j=1;j<=n;j++)h[j]=-A[0];
 for(int i=1;i<=m;i++){
    double diag=h[0],left=-1e100; h[0]=-B[0];
    for(int j=1;j<=n;j++){
        double v=diag+S[a[i-1]*w+b[j-1]];
        diag=h[j];
        unsigned char code=0;
        if(up[j]>diag-B[j])code|=4;else up[j]=diag-B[j];
        if(left>h[j-1]-A[i])code|=8;else left=h[j-1]-A[i];
        if(up[j]>v){v=up[j];code|=1;}
        if(left>v){v=left;code=(code&12)|2;}
        h[j]=v;trace[(size_t)(i-1)*n+j-1]=code;
    }
 }
 int i=m,j=n,k=0,state=0;
 while(i&&j){
    int code=trace[(size_t)(i-1)*n+j-1];
    if(!state)state=code&3;
    if(state==1){--i;if(!(code&4))state=0;}
    else if(state==2){--j;if(!(code&8))state=0;}
    else{out[2*k]=--i;out[2*k+1]=--j;++k;}
 }
 return k;
 }catch(...){return -1;}
}
