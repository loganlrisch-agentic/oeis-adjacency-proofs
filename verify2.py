# Symmetry-lumped, exact verification.
#  Step 1: vector identity y_{N+1}=0 on lumped states (mod primes, CRT-sized)  -> proof.
#  Step 2 (fallback): exact big-int scalar check t(n)=f.y_n = 0 for n=N+1..N+D_L, D_L = lumped dimension;
#          t is annihilated by the char. poly of the lumped matrix (Cayley-Hamilton), so t == 0 -> proof.
import json,re,sys,itertools,math,time
import numpy as np
from verify import parse, primes_from
fam=json.load(open('family.json'))
TGT={'A268750':(1,2)}  # binary arrays, pairs totalling two
def setup(vmax,t,k):
    vals=range(vmax+1)
    G=[]
    for phi in itertools.permutations(vals):
        if all(((a+b==t)==(phi[a]+phi[b]==t)) for a in vals for b in vals): G.append(phi)
    rows=list(itertools.product(vals,repeat=k))
    canon={}
    for r in rows:
        c=min(min(tuple(phi[x] for x in rr) for phi in G) for rr in (r,r[::-1]))
        canon[r]=c
    reps=sorted(set(canon.values())); idx={c:i for i,c in enumerate(reps)}
    size={}
    for r in rows: size[canon[r]]=size.get(canon[r],0)+1
    h=lambda r: sum(1 for j in range(k-1) if r[j]+r[j+1]==t)
    O=len(reps)
    # lumped transitions: L_s[O][O'] = #{r in O : violations(r->rep(O')) == s}
    L0=np.zeros((O,O),dtype=object); L1=np.zeros((O,O),dtype=object)
    members={}
    for r in rows: members.setdefault(canon[r],[]).append(r)
    for j,rp in enumerate(reps):
        hp=h(rp)
        for r in rows:
            s=hp+sum(1 for q in range(k) if r[q]+rp[q]==t)
            if s==0: L0[idx[canon[r]],j]+=1
            elif s==1: L1[idx[canon[r]],j]+=1
    sz=np.array([size[c] for c in reps],dtype=object)
    hr=np.array([h(c) for c in reps])
    return O,L0,L1,sz,hr
def run(d):
    if not d['rec']: return 'no recurrence listed'
    coeffs,N=parse(d['rec']); dd=max(coeffs); N=dd if N is None else N
    vmax,t=TGT.get(d['T'],(d['m'],d['m'])); k=d['k']
    if (vmax+1)**k>20000: return 'skipped (too large)'
    t0=time.time(); O,L0,L1,sz,hr=setup(vmax,t,k)
    # per-element values (G-invariant vectors)
    x0=np.array([1 if v==0 else 0 for v in hr],dtype=object); x1=np.array([1 if v==1 else 0 for v in hr],dtype=object)
    def step(x0,x1): return (x0@L0, x0@L1+x1@L0)
    def obs(x0,x1): return int((x1*sz).sum()) if d['mode']=='exact' else int(((x0+x1)*sz).sum())
    X=[(x0,x1)]; seq=d['seq']
    DL=2*O; L=N+1; need=L+DL
    if obs(*X[0])!=seq[0]: return 'MODEL MISMATCH at n=1'
    def extend(upto):
        while len(X)<upto:
            X.append(step(*X[-1])); n=len(X)
            if n<=len(seq) and obs(*X[-1])!=seq[n-1]: raise Exception('MODEL MISMATCH at n=%d'%n)
    extend(L)
    def y(n):  # y_n = x_n - sum c_j x_{n-j}
        a0,a1=X[n-1]
        for j,c in coeffs.items(): a0=a0-c*X[n-1-j][0]; a1=a1-c*X[n-1-j][1]
        return a0,a1
    y0,y1=y(L)
    if not any(y0) and not any(y1): return 'PROVED via vector identity (lumped dim %d, %.0fs)'%(DL,time.time()-t0)
    if DL>700: return 'vector identity fails; observability check too large (lumped dim %d) - numerically verified only'%DL
    extend(need)
    for n in range(L,L+DL):
        if obs(*y(n))!=0: return 'recurrence FAILS at n=%d (!)'%n
    return 'PROVED via observability (lumped dim %d, checked n=%d..%d exactly, %.0fs)'%(DL,L,L+DL-1,time.time()-t0)
for d in fam:
    if len(sys.argv)>1 and d['A'] not in sys.argv[1:]: continue
    print(d['A'],d['T'],'k=%d'%d['k'],d['mode'],'->',run(d),flush=True)
