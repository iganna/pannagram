"""Unique-word chains propose a partition, never change the input strings."""
from math import ceil,log2
from bisect import bisect_right
from .ordered import _bits
from .ordered import chain

def unique(x,k):
    seen={}
    for i in range(len(x)-k+1):
        word=x[i:i+k]
        if 4 not in word:seen[word]=-1 if word in seen else i
    return seen

def surprise(x):
    """Cumulative leave-one-out predictive lengths for an exact match."""
    # Unknown symbols cannot participate in a seed.
    z=x.replace(bytes([4]),bytes([0]))
    d=min(range(ceil(log2(len(x))/2)+1),key=lambda d:_bits(z,len(z),d))
    counts={}
    for i in range(d,len(x)):
        row=counts.setdefault(x[i-d:i],[0,0,0,0,0,0])
        row[x[i]]+=1
        row[5]+=1
    bits=[2.0*i for i in range(d+1)]
    for i in range(d,len(x)):
        row=counts[x[i-d:i]]
        bits.append(bits[-1]+log2((row[5]+1)/(row[x[i]]-.5)))
    return bits

def blocks(x,y,info=False,*,predict=None):
    # Under uniform independent DNA, the expected number of chance seeds is <=1.
    k=max(1,ceil(log2(len(x)*len(y))/2))
    if k>min(len(x),len(y)):return []
    xi=unique(x,k)
    yi=unique(y,k)
    # Adjacent same-diagonal hits are represented by one maximal run.
    spans=[]
    for word,i in xi.items():
        j=yi.get(word,-1)
        if i<0 or j<0:continue
        if spans and i<=spans[-1][2] and i-j==spans[-1][0]-spans[-1][1]:
            spans[-1]=(spans[-1][0],spans[-1][1],i+k,j+k)
        else:spans.append((i,j,i+k,j+k))
    if info and spans:
        model=predict or surprise
        px,py=model(x),model(y)
        price=log2(len(x)*len(y))
        weights=[min(px[u]-px[i],py[v]-py[j])-price for i,j,u,v in spans]
        spans=[t for t,w in zip(spans,weights) if w>0]
        weights=[w for w in weights if w>0]
    if not spans:return []
    # Maximize nonoverlapping support with a charge for changing diagonals.
    # Each new run must pay for a new coordinate, in units of DNA letters.
    ends=sorted(range(len(spans)),key=lambda t:spans[t][2])
    ys=sorted({v for _,_,_,v in spans})
    tree=[(0,-1)]*(len(ys)+1)
    dp=[]
    pred=[]
    pos=0
    charge=log2(2*max(len(x),len(y)))/2
    for t,(i,j,u,v) in enumerate(spans):
        while pos<len(ends) and spans[ends[pos]][2]<=i:
            z=ends[pos]
            p=bisect_right(ys,spans[z][3])
            while p<len(tree):
                tree[p]=max(tree[p],(dp[z],z))
                p+=p&-p
            pos+=1
        p=bisect_right(ys,j)
        val,prev=0,-1
        while p:
            val,prev=max((val,prev),tree[p])
            p-=p&-p
        pred.append(prev)
        dp.append(val+(weights[t] if info else u-i-charge))
    z=max(range(len(dp)),key=dp.__getitem__)
    result=[]
    while z>=0:
        result.append(spans[z])
        z=pred[z]
    return result[::-1]

def propose(a,b,x,y,scores,gap):
    spans=blocks(x,y)
    if not spans:return chain(a,b,scores,gap)[1]
    result=[]
    i=j=0
    for p,q,u,v in spans+[(len(a),len(b),0,0)]:
        if p>i and q>j:
            # Between fixed runs an equal-length interval can only shift
            # off the diagonal by paying at least two gap openings.
            if i and u and p-i==q-j and sum(max(scores[a[r]])-scores[a[r]][b[j+r-i]]
                                            for r in range(i,p))<=2*gap:
                result.extend(zip(range(i,p),range(j,q)))
            else:
                links=chain(a[i:p],b[j:q],scores,gap)[1]
                result.extend((i+r,j+s) for r,s in links)
        if u:result.extend(zip(range(p,u),range(q,v)))
        i,j=u,v
    return result

def bridge(a,b,x,y,scores,gap,info=False,*,predict=None):
    """Align the gaps with the same boundary conditions as the original chain."""
    spans=blocks(x,y,info) if predict is None else blocks(x,y,info,predict=predict)
    if not spans:return chain(a,b,scores,gap)[1]
    if info:
        # Only the midpoint is fixed. Adjacent columns can slide at indels.
        spans=[(i+(u-i)//2,j+(u-i)//2,i+(u-i)//2+1,j+(u-i)//2+1) for i,j,u,v in spans]
    result=[]
    left=0
    i=j=0
    mx=max(0,max(map(max,scores)))
    # A virtual matching endpoint gains more than any unconstrained subpath.
    # Row and column get distinct symbols so the two ends cannot cross-match.
    h,w=len(scores),len(scores[0])
    table=[row+[-1.,-1.] for row in scores]+[[-1.]*(w+2) for _ in range(2)]
    for p,q,u,v in spans+[(len(a),len(b),0,0)]:
        right=int(bool(u))
        if p>i and q>j:
            if left and right and p-i==q-j and sum(max(scores[a[r]])-scores[a[r]][b[j+r-i]]
                                                  for r in range(i,p))<=2*gap:
                result.extend(zip(range(i,p),range(j,q)))
            else:
                gain=mx*min(p-i,q-j)+2*gap+1
                table[h][w]=table[h+1][w+1]=gain
                first=[h]*left+a[i:p]+[h+1]*right
                second=[w]*left+b[j:q]+[w+1]*right
                links=chain(first,second,table,gap)[1]
                if left:assert links[0]==(0,0)
                if right:assert links[-1]==(len(first)-1,len(second)-1)
                result.extend((i+r-left,j+s-left) for r,s in links[left:len(links)-right])
        if u:result.extend(zip(range(p,u),range(q,v)))
        i,j=u,v
        left=1
    return result
