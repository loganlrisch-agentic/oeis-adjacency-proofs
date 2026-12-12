# Rigorous certificate check: for the transfer-matrix state vectors x_n (n>=1),
# show y = x_{N+1} - sum_j c_j x_{N+1-j} == 0 exactly. Since y_{n+1} = M^T y_n,
# this implies the recurrence for the vector (hence for a(n)) for all n > N.
# Exactness: check mod many primes whose product exceeds 2*bound on |y| entries (CRT).
import json,re,sys,itertools,math
import numpy as np
fam=json.load(open('family.json'))
def parse(rec):
    rec=rec.strip().rstrip('.')
    N=None
    mm=re.search(r'for n\s*>\s*(\d+)',rec)
    if mm: N=int(mm.group(1)); rec=rec[:mm.start()]
    coeffs={}
    for sgn,c,j in re.findall(r'([+-]?)\s*(\d*)\s*\*?\s*a\(n-(\d+)\)',rec):
        v=int(c) if c else 1
        if sgn=='-': v=-v
        coeffs[int(j)]=coeffs.get(int(j),0)+v
    return coeffs,N
def primes_from(start,count):
    out=[];p=start
    while len(out)<count:
        p-=1
        if all(p%q for q in range(2,int(p**.5)+1)): out.append(p)
    return out
def build(m,k):
    rows=list(itertools.product(range(m+1),repeat=k))
    R=len(rows); arr=np.array(rows,dtype=np.int64)
    h=np.array([sum(1 for j in range(k-1) if r[j]+r[j+1]==m) for r in rows],dtype=np.int64)
    V=np.zeros((R,R),dtype=np.int64)
    for j in range(k): V+= (arr[:,j][:,None]+arr[:,j][None,:]==m)
    S=V+h[None,:]   # violations added when going r -> r'
    A0=(S==0).astype(np.int64); A1=(S==1).astype(np.int64)
    return R,h,A0,A1
def check(d,maxR=2500):
    if not d['rec']: return 'no recurrence listed'
    coeffs,N=parse(d['rec']); dd=max(coeffs); 
    if N is None: N=dd
    m,k=d['m'],d['k']
    if (m+1)**k>maxR: return 'skipped (state space %d)'%((m+1)**k)
    R,h,A0,A1=build(m,k)
    L=N+1
    bound_bits=math.log2(sum(abs(c) for c in coeffs.values())+1)+L*math.log2(R*2)+2
    ps=primes_from(1<<20,int(bound_bits/19)+2)
    # also sanity: compare a(n) with OEIS data mod first prime
    for p in ps:
        x0=np.zeros(R,dtype=np.int64); x1=np.zeros(R,dtype=np.int64)
        x0[h==0]=1; x1[h==1]=1
        X=[(x0.copy(),x1.copy())]
        for n in range(2,L+1):
            n0=(x0@A0)%p; n1=(x0@A1+x1@A0)%p; x0,x1=n0,n1; X.append((x0.copy(),x1.copy()))
        if p==ps[0]:
            seq=d['seq']
            for n in range(1,min(L,len(seq))+1):
                a=(X[n-1][1].sum() if d['mode']=='exact' else X[n-1][0].sum()+X[n-1][1].sum())%p
                if a!=seq[n-1]%p: return 'MODEL MISMATCH at n=%d'%n
        y0=X[L-1][0].copy(); y1=X[L-1][1].copy()
        for j,c in coeffs.items():
            y0=(y0-c*X[L-1-j][0])%p; y1=(y1-c*X[L-1-j][1])%p
        if d['mode']=='exact':
            # only the v=1 count is observed, but v=0 part feeds it; require both zero
            pass
        if y0.any() or y1.any(): return 'vector identity FAILS (mod %d)'%p
    return 'PROVED (order %d, from n>%d, %d primes)'%(dd,N,len(ps))
if __name__=='__main__':
  for d in fam:
    if '--only' in sys.argv and d['A'] not in sys.argv: continue
    print(d['A'],'m=%d k=%d %s'%(d['m'],d['k'],d['mode']),'->',check(d),flush=True)
