#include <algorithm>
#include <vector>
#include <unordered_map>
#include <cstdint>
#include <numeric>
#include <cmath>
using namespace std;
struct Block {int x,y,len;};
using Best=pair<double,int>;
using Word=uint64_t;
struct Occ {int first=-1,count=0;};
static vector<Word> words(const int *s,int n,int k){
    vector<Word> out;
    Word w=0,mask=(Word(1)<<(2*k))-1;
    for(int i=0;i<n;++i){
        w=((w<<2)|s[i])&mask;
        if(i>=k-1)out.push_back(w);
    }
    return out;
}
// Exact optimum over the generated non-overlapping candidate cores.
// Score = sum(core lengths) - gap * number of changes of diagonal.
static int chain(vector<Block>& v,int n,double gap,int *out,int span){
    // With nondecreasing d=y-x, disjoint x implies disjoint y.
    // The endpoints have offsets 0 and n-m.
    if(span>=0)v.erase(remove_if(v.begin(),v.end(),[span](Block b){
        return b.y<b.x || b.y-b.x>span;
    }),v.end());
    sort(v.begin(),v.end(),[](Block a,Block b){
        return a.x!=b.x?a.x<b.x:a.y<b.y;
    });
    vector<int> ends(v.size()),prev(v.size());
    iota(ends.begin(),ends.end(),0);
    sort(ends.begin(),ends.end(),[&](int a,int b){
        return v[a].x+v[a].len<v[b].x+v[b].len;
    });
    vector<Best> fen(n+1,{0,-1}),dp(v.size());
    unordered_map<int,Best> same;
    Best best={0,-1};
    size_t e=0;
    for(int i=0;i<(int)v.size();++i){
        auto b=v[i];
        while(e<ends.size()){
            int j=ends[e];auto a=v[j];
            if(a.x+a.len>b.x)break;
            ++e;
            for(int y=span<0?a.y+a.len:a.y-a.x+1;y<=n;y+=y&-y)fen[y]=max(fen[y],dp[j]);
            auto &z=same[a.y-a.x];z=max(z,dp[j]);
        }
        Best p={0,-1};
        for(int y=span<0?b.y:b.y-b.x+1;y;y-=y&-y)p=max(p,fen[y]);
        p.first-=gap;
        p=max(p,Best{0,-1});
        auto it=same.find(b.y-b.x);
        if(it!=same.end())p=max(p,it->second);
        prev[i]=p.second;
        dp[i]={p.first+b.len,i};best=max(best,dp[i]);
    }
    int t=0;
    for(int i=best.second;i!=-1;i=prev[i]){
        auto b=v[i];out[3*t]=b.x;out[3*t+1]=b.y;out[3*t+2]=b.len;t++;
    }
    return t;
}
static int solve(bool monotone,const int *x,int m,const int *y,int n,int k,double gap,int *out,int *size,int *alt=nullptr,int *count=nullptr){
    try{
        auto a=words(x,m,k),b=words(y,n,k);
        vector<int> next(b.size());
        // Exact keys, linear probing at load <= 1/2. Keep occurrence
        // lists in the same order as the single-chain implementation.
        size_t cap=2;
        while(cap<2*b.size())cap*=2;
        vector<Occ> heads(cap);
        vector<Word> keys(cap);
        auto lookup=[&](Word w)->Occ&{
            Word z=w*11400714819323198485ull;
            size_t slot=(z^(z>>32))&(cap-1);
            while(heads[slot].count && keys[slot]!=w)slot=(slot+1)&(cap-1);
            keys[slot]=w;
            return heads[slot];
        };
        for(int j=0;j<(int)b.size();++j){
            auto &h=lookup(b[j]);next[j]=h.first;h.first=j;++h.count;
        }
        vector<Block> v;
        // Limit enumeration of very high copy words. Extend each diagonal once.
        vector<int> covered(size_t(m)+n);
        for(int i=0;i<(int)a.size();++i){
            const auto &h=lookup(a[i]);
            if(h.count>k)continue;
            for(int j=h.first;j!=-1;j=next[j]){
                int &end=covered[m+j-i];
                if(i<end)continue;
                int l=0,r=k;
                while(i+l>0&&j+l>0&&x[i+l-1]==y[j+l-1])--l;
                while(i+r<m&&j+r<n&&x[i+r]==y[j+r])++r;
                end=i+r;
                int pad=(k-1)/2;
                v.push_back({i+l+pad,j+l+pad,r-l-2*pad});
            }
        }
        *size=v.size();
        int t=chain(v,n,gap,out,monotone?n-m:-1);
        // The unrestricted pass only sorts the cores. Reuse them directly.
        if(alt)*count=chain(v,n,gap,alt,n-m);
        return t;
    }catch(...){return -1;}
}
extern "C" int block_chain(const int *x,int m,const int *y,int n,int k,double gap,int *out,int *size){
    return solve(false,x,m,y,n,k,gap,out,size);
}
extern "C" int monotone_chain(const int *x,int m,const int *y,int n,int k,double gap,int *out,int *size){
    return solve(true,x,m,y,n,k,gap,out,size);
}

extern "C" int both_chains(const int *x,int m,const int *y,int n,int k,double gap,
                           int *out,int *size,int *alt,int *count){
    return solve(false,x,m,y,n,k,gap,out,size,alt,count);
}
