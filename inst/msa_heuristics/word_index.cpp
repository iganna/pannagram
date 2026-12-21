#include <cstdint>
#include <vector>
#include <algorithm>
#include <cstdlib>

// The two dictionaries contain distinct sorted DNA words.
extern "C" int intersect_words(const uint64_t *a,int n,const uint64_t *b,int m,
                               int *x,int *y){
    int i=0,j=0,t=0;
    while(i<n && j<m){
        if(a[i]<b[j]) ++i;
        else if(a[i]>b[j]) ++j;
        else {x[t]=i++;y[t++]=j++;}
    }
    return t;
}

struct Entry { uint64_t key=0; int first=-1,last=-1,other=-1; };
extern "C" int vote(const char *a,int n,const char *b,int m,int k,int right,int *result){
    try{
        size_t size=2;
        while(size<2ull*n)size*=2;
        std::vector<Entry> table(size);
        std::vector<size_t> order;
        const uint64_t mask=(uint64_t(1)<<(2*k))-1;
        for(int pass=0;pass<2;pass++){
            const char *s=pass?b:a;
            int len=pass?m:n;
            uint64_t key=0;
            for(int t=0;t<len;t++){
                // The two middle ASCII bits distinguish A,C,G,T.
                key=((key<<2)|((s[t]>>1)&3))&mask;
                if(t+1<k)continue;
                int p=t+1-k;
                size_t slot=((key^(key>>23))*11400714819323198485ull)&(size-1);
                while(table[slot].first!=-1 && table[slot].key!=key)
                    slot=(slot+1)&(size-1);
                Entry &e=table[slot];
                if(pass){
                    if(e.first!=-1 && (right||e.other==-1))e.other=p;
                }else{
                    if(e.first==-1){e.first=p;e.key=key;}
                    e.last=p;
                    order.push_back(slot);
                }
            }
        }
        // Dictionary insertion order breaks ties after distance to the end.
        std::vector<int> counts(n+m+1);
        std::vector<int> offsets;
        for(int i=0;i<int(order.size());++i){
            int p=right?i:int(order.size())-1-i;
            const auto &e=table[order[p]];
            if(e.other<0 || p!=(right?e.first:e.last))continue;
            int d=e.other-(right?e.last:e.first);
            if(!counts[n+d]++)offsets.push_back(d);
        }
        int end=right?m-n:0,best=end;
        int high=0;
        for(int d:offsets){
            int c=counts[n+d];
            if(c>high || (c==high && std::abs(d-end)<std::abs(best-end))){
                high=c;best=d;
            }
        }
        *result=best;
        return 0;
    }catch(...){return -1;}
}
