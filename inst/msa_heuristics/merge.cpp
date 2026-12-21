#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>
#include <numeric>
#include <stdexcept>
using namespace std;
extern "C" int vsolve(int,int,int*,int*,int,double*,double*,double*,int*);
using Bits=double(*)(const char*,int,int);
using Prefix=int(*)(const char*,int,int,double*);
using Point=pair<int,int>;
struct Span{int i,j,end;};
struct Context{
 Bits bits;
 Prefix prefix;
 unordered_map<string,vector<double>> memo;
 // Memoize large identical rectangles. Encode local profile ids in first
 // occurrence order with their score submatrix, so unrelated columns outside
 // this rectangle cannot prevent reuse. Compare exact bytes, not just hashes.
 unordered_map<string,vector<int>> cache;
 size_t bytes=0;
 int solve(int m,int n,int* a,int* b,int h,int w,double* scores,double* ca,double* cb,int* out){
    auto calc=[&](){return vsolve(m,n,a,b,w,scores,ca,cb,out);};
    if(int64_t(m)*n<200000)return calc();
    vector<int> left,right;
    string key;
    key.reserve(32+12*(m+n));
    auto append=[&](const void* src,size_t len){key.append((const char*)src,len);};
    append(&m,sizeof(m));append(&n,sizeof(n));
    auto encode=[&](int* seq,int len,int size,vector<int>& touched){
        vector<int> idx(size,-1);
        for(int i=0;i<len;i++){
            int id=seq[i];
            if(idx[id]<0){idx[id]=int(touched.size());touched.push_back(id);}
            key.push_back(char(idx[id]));
        }
    };
    encode(a,m,h,left);encode(b,n,w,right);
    if(left.size()>255||right.size()>255)return calc();
    append(ca,(m+1)*sizeof(double));append(cb,(n+1)*sizeof(double));
    for(int u:left)for(int v:right)append(scores+u*w+v,sizeof(double));
    auto hit=cache.find(key);
    if(hit!=cache.end()){
        const auto& vec=hit->second;
        copy(vec.begin(),vec.end(),out);
        return vec.size()/2;
    }
    int cnt=calc();
    if(cnt>=0&&bytes<96*1024*1024){
        bytes+=key.size()+2*cnt*sizeof(int);
        cache.emplace(move(key),vector<int>(out,out+2*cnt));
    }
    return cnt;
 }
 const vector<double>& predict(const string& s){
    auto slot=memo.try_emplace(s);
    auto& p=slot.first->second;
    if(slot.second){
        int n=s.size(),limit=ceil(log2(n)/2),d=0;
        double best=1e100;
        for(int t=0;t<=limit;t++){
            double b=bits(s.data(),n,t);
            if(b<best){d=t;best=b;}
        }
        p.resize(n+1);
        if(prefix(s.data(),n,d,p.data()))throw runtime_error("predict");
    }
    return p;
 }
};
struct Bucket{uint64_t key=~0ULL;int i=-1,j=-1;};
vector<Point> anchors(const string& x,const string& y,Context& ctx){
 int m=x.size(),n=y.size(),k=max(1,int(ceil(log2(double(m)*n)/2)));
 if(k>min(m,n))return {};
 size_t cap=4;
 while(cap<size_t(m+n)*2)cap*=2;
 vector<Bucket> table(cap);
 uint64_t mask=(1ULL<<(2*k))-1;
 auto index=[&](const string& s,bool first){
    uint64_t key=0;
    for(int i=0;i<int(s.size());i++){
        key=((key<<2)+s[i])&mask;
        if(i+1<k)continue;
        size_t z=((key*11400714819323198485ULL)>>(64-__builtin_ctzll(cap)));
        while(table[z].key!=~0ULL && table[z].key!=key)z=(z+1)&(cap-1);
        table[z].key=key;
        int& pos=first?table[z].i:table[z].j;
        pos=pos==-1?i+1-k:-2;
    }
 };
 index(x,true);index(y,false);
 vector<int> at(m,-1);
 for(auto &b:table)if(b.i>=0 && b.j>=0)at[b.i]=b.j;
 vector<Span> spans;
 double cost=log2(double(m)*n*min(m,n));
 bool possible=false;
 for(int i=0;i<m;i++)if(at[i]>=0){
    int j=at[i];
    if(!spans.empty()&&i<=spans.back().end&&i-j==spans.back().i-spans.back().j)
        spans.back().end=i+k;
    else spans.push_back({i,j,i+k});
    if(2*(spans.back().end-spans.back().i)>cost)possible=true;
 }
 if(!possible)return {};
 auto &px=ctx.predict(x),&py=ctx.predict(y);
 vector<int> ys;vector<double> w;
 double price=log2(double(m)*n);
 for(auto s:spans){
    int v=s.j+s.end-s.i;
    double gain=min(px[s.end]-px[s.i],py[v]-py[s.j])-price;
    if(gain>0){spans[w.size()]=s;w.push_back(gain);ys.push_back(v);}
 }
 int count=w.size();
 if(!count)return {};
 sort(ys.begin(),ys.end());
 ys.erase(unique(ys.begin(),ys.end()),ys.end());
 vector<int> pred(count),ends(count);
 iota(ends.begin(),ends.end(),0);
 sort(ends.begin(),ends.end(),[&](int a,int b){return spans[a].end<spans[b].end;});
 vector<pair<double,int>> tree(ys.size()+1,{0,-1});
 auto rank=[&](int j){return int(upper_bound(ys.begin(),ys.end(),j)-ys.begin());};
 int pos=0;
 for(int t=0;t<count;t++){
    while(pos<count&&spans[ends[pos]].end<=spans[t].i){
        int z=ends[pos++];auto &s=spans[z];
        for(int p=rank(s.j+s.end-s.i);p<int(tree.size());p+=p&-p)
            tree[p]=max(tree[p],make_pair(w[z],z));
    }
    pair<double,int> prev={0,-1};
    for(int p=rank(spans[t].j);p;p-=p&-p)prev=max(prev,tree[p]);
    pred[t]=prev.second; w[t]+=prev.first;
 }
 vector<Point> result;
 for(int z=max_element(w.begin(),w.end())-w.begin();z>=0;z=pred[z]){
    auto s=spans[z];int len=s.end-s.i;
    if(2*len>cost)result.emplace_back(s.i+len/2,s.j+len/2);
 }
 reverse(result.begin(),result.end());
 return result;
}
struct Profile{
 vector<int> id,positions,group;
 vector<array<int,4>> vocab;
 vector<double> fee;
 string cons;
 Profile(const vector<string>& rows,const vector<int>& g):group(g){
    int width=rows.front().size();
    vector<uint32_t> packed(width);
    uint32_t lookup[256]={};
    for(int c=0;c<4;c++)lookup["ACGT"[c]]=1U<<(8*c);
    for(int i:g){
        auto r=rows[i].data();
        for(int j=0;j<width;j++)packed[j]+=lookup[(unsigned char)r[j]];
    }
    unordered_map<uint32_t,int> ids;
    positions.reserve(width);id.reserve(width);cons.reserve(width);
    vector<char> symbols;
    for(int j=0;j<width;j++)if(packed[j]){
        auto p=ids.try_emplace(packed[j],int(vocab.size()));
        if(p.second){
            array<int,4> v{};
            for(int c=0;c<4;c++)v[c]=(packed[j]>>(8*c))&255;
            vocab.push_back(v);
            symbols.push_back(max_element(v.begin(),v.end())-v.begin());
        }
        positions.push_back(j);id.push_back(p.first->second);
        cons.push_back(symbols[id.back()]);
    }
    vector<int> support(id.size()+1);
    for(int i:g){
        const auto& r=rows[i];
        for(size_t j=1;j<id.size();j++)
            support[j]+=(r[positions[j-1]]!='-')&(r[positions[j]]!='-');
    }
    double denom=sqrt(double(g.size()));
    for(int c:support)fee.push_back(4*(1+1.25*c/denom));
 }
};
using Rows=vector<string>;
Rows merge_rows(const Rows& rows,const vector<int>& l,const vector<int>& r,Context& ctx){
 Profile a(rows,l),b(rows,r);
 int m=a.id.size(),n=b.id.size(),w=b.vocab.size();
 vector<double> scores;
 constexpr double ext=0.,penalty=2.;
 for(auto& x:a.vocab)for(auto& y:b.vocab){
    int s=0,t=0,h=0;
    for(int k=0;k<4;k++){s+=x[k];t+=y[k];h+=x[k]*y[k];}
    scores.push_back(ext+((1+penalty)*h-penalty*s*t)/(l.size()*r.size()));
 }
 auto score=[&](int i,int j){return scores[a.id[i]*w+b.id[j]];};
 auto diagonal=[&](int i,int j,int size){
    double loss=0;
    for(int k=0;k<size;k++){
        loss+=1+ext-score(i+k,j+k);
        if(loss>8)return false;
    }
    return true;
 };
 bool direct=m==n&&diagonal(0,0,m);
 auto cuts=direct?vector<Point>():anchors(a.cons,b.cons,ctx);
 vector<Point> links;
 links.reserve(min(m,n));
 int i=0,j=0;
 cuts.emplace_back(m,n);
 for(auto [p,q]:cuts){
    if(p>i&&q>j){
        if(p-i==q-j&&diagonal(i,j,p-i))
            for(int k=0;k<p-i;k++)links.emplace_back(i+k,j+k);
        else{
            vector<int> out(2*min(p-i,q-j));
            int cnt=ctx.solve(p-i,q-j,a.id.data()+i,b.id.data()+j,a.vocab.size(),w,scores.data(),a.fee.data()+i,b.fee.data()+j,out.data());
            if(cnt<0)throw bad_alloc();
            while(cnt-- >0)links.emplace_back(out[2*cnt]+i,out[2*cnt+1]+j);
        }
    }
    if(p<m)links.emplace_back(p,q);
    i=p+1;j=q+1;
 }
 bool flip=false;
 if(!direct&&cuts.size()==1&&!links.empty()){
    int u=-1,v=-1,breaks=0;
    double val=0;
    for(auto [x,y]:links){val+=score(x,y)-ext;breaks+=(x>u+1)+(y>v+1);u=x;v=y;}
    breaks+=(u<m-1)+(v<n-1);
    if(val<=0||(breaks>=2&&val*log(3.)<=(breaks-1)*log(double(max(m,n))))){
        links.clear();flip=n<m;
    }
 }
 int width=m+n-links.size();
 vector<int> ax(m),by(n);
 i=j=0;
 int col=0;
 links.emplace_back(m,n);
 for(auto [x,y]:links){
    if(flip)while(j<y)by[j++]=col++;
    while(i<x)ax[i++]=col++;
    while(j<y)by[j++]=col++;
    if(x<m){ax[i++]=by[j++]=col++;}
 }
 Rows result(rows.size(),string(width,'-'));
 auto emit=[&](const Profile& prof,const vector<int>& dest){
    for(int u:prof.group)
        for(size_t k=0;k<dest.size();k++)result[u][dest[k]]=rows[u][prof.positions[k]];
 };
 emit(a,ax);emit(b,by);
 return result;
}
static int64_t objective(const Rows& rows){
 vector<array<unsigned char,4>> counts(rows.front().size());
 int base[256]={};for(int c=0;c<4;c++)base["ACGT"[c]]=c;
 int64_t result=0;
 for(const auto& row:rows){
    bool prev=false;
    result+=4;
    for(size_t j=0;j<row.size();j++){
        bool valid=row[j]!='-';
        if(valid){
            counts[j][base[(unsigned char)row[j]]]++;
            if(!prev)result-=4;
        }
        prev=valid;
    }
 }
 for(const auto& a:counts){
    int n=0,s=0;
    for(int x:a){n+=x;s+=x*(x-1);}
    result+=3*s/2-n*(n-1);
 }
 return result;
}
extern "C" int refine(int n,int width,const char* data,int branches,const unsigned char* masks,
                     Bits bits,Prefix prefix,char* output,int* changes,int64_t* values){
 try{
    Context ctx{bits,prefix,{}};
    Rows rows;
    for(int i=0;i<n;i++)rows.emplace_back(data+size_t(i)*width,width);
    vector<pair<vector<int>,vector<int>>> tree(branches);
    for(int k=0;k<branches;k++)for(int i=0;i<n;i++)
        (masks[k*n+i]?tree[k].first:tree[k].second).push_back(i);
    auto score=objective(rows);
    values[0]=score;
    for(int step=0;step<3;step++){
        int accepted=0;
        for(auto& branch:tree){
            auto next=merge_rows(rows,branch.first,branch.second,ctx);
            if(next==rows)continue;
            auto val=objective(next);
            if(val>score){
                score=val; rows.swap(next); accepted++;
            }
        }
        values[step+1]=score;
        changes[step]=accepted;
        if(!accepted)break;
    }
    int w=rows.front().size();
    for(int i=0;i<n;i++)memcpy(output+size_t(i)*w,rows[i].data(),w);
    return w;
 }catch(...){return -1;}
}
