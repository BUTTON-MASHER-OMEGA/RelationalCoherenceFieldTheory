"""RCFT SIM17.8 | exact finite audit | Python 3.10+ | standard library.
P0 chosen CD projection. P1 supplied arithmetic and exploratory rules.
P2 retrospective comparison only. Matrices act on columns, rightmost first.
"""
import json, hashlib
from itertools import product, combinations, permutations
from collections import Counter, defaultdict
from functools import cache
from pathlib import Path
from fractions import Fraction as Rat

V=tuple(range(8))
N=V[1:]
Z=tuple(range(16))
P=list(combinations(V,2))
E=list(product(V,V))
one=(1,)*8
def check(ok,msg):
    if not ok: raise AssertionError(msg)

def clean(x):
    if isinstance(x,dict): return {str(k):clean(v) for k,v in x.items()}
    if isinstance(x,(set,frozenset)): return sorted(map(clean,x))
    if isinstance(x,(tuple,list)): return list(map(clean,x))
    return x
def encode(x):
    return json.dumps(clean(x),sort_keys=True,separators=(',',':'))
def digest(x):
    return hashlib.sha256(encode(x).encode()).hexdigest()

@cache
def cd(i,j,n=16):
    if not i or not j: return 1
    k=n//2
    if i<k: return cd(i,j,k) if j<k else cd(j-k,i,k)
    if j<k: return -cd(i-k,j,k)
    return (1 if j!=k else -1)*cd(j-k,i-k,k)
def dot(t,x): return (t&x).bit_count()%2
def chi(t): return tuple((-1)**dot(t,x) for x in V)
def plane(i,j): return frozenset((0,i,j,i^j))
def image(q,H): return frozenset(q[i] for i in H)
def comp(q,r): return tuple(q[i] for i in r)
def shift(v): return tuple(i^v for i in V)
def mat(f): return tuple(tuple(f(i,j) for j in V) for i in V)
def perm(q,s=one): return mat(lambda i,j:s[j]*int(i==q[j]))
def tr(A): return tuple(zip(*A))
def plus(A,B,k=1): return mat(lambda i,j:A[i][j]+k*B[i][j])
def scale(k,A): return mat(lambda i,j:k*A[i][j])
def mul(A,B):
    C=tr(B)
    return tuple(tuple(sum(x*y for x,y in zip(r,c)) for c in C) for r in A)
def conj(g,A): return mul(mul(g,A),tr(g))
def grade(H): return perm(V,[1 if x in H else -1 for x in V])
I=perm(V)
O=scale(0,I)
T=[perm(shift(v)) for v in V]
R=[perm(shift(v),[cd(x,v) for x in V]) for v in V]
L=[perm(shift(v),[cd(v,x) for x in V]) for v in V]
W={(v,t):perm(shift(v),chi(t)) for v,t in E}
labels={A:k for k,A in W.items()}
def rank(rows):
    # Exact fraction-free elimination, one pivot per leading column.
    piv={}
    for row in rows:
        r=list(row)
        for j in range(len(r)):
            if not r[j]: continue
            if j not in piv:
                piv[j]=r
                break
            p=piv[j]
            r=[p[j]*a-r[j]*b for a,b in zip(r,p)]
    return len(piv)
def solve(ops):
    # Unknown skew entries A_ij in lexicographic pair order.
    # g^T A g = epsilon A, g e_i = s_i e_q(i).
    piv={}
    basis=[]
    for q,s,eps in ops:
        for k,(i,j) in enumerate(P):
            u,v=q[i],q[j]
            row=[0]*28
            row[k]=-eps
            row[P.index(tuple(sorted((u,v))))]+=s[i]*s[j]*(1 if u<v else -1)
            r=row[:]
            for h,p in piv.items():
                if r[h]: r=[x-r[h]*y for x,y in zip(r,p)]
            if not any(r): continue
            h=next(i for i,x in enumerate(r) if x)
            piv[h]=[Rat(x,r[h]) for x in r]
            basis.append(row)
    null=[]
    for k in range(28):
        if k in piv: continue
        v=[0]*28
        v[k]=1
        for h,p in reversed(list(piv.items())):
            v[h]=-sum(x*y for x,y in zip(v,p))
        null.append(list(map(str,v)))
    return dict(dim=len(null),pivots=list(piv),rows=basis,null=null)

def poly(A,B):
    # Pfaffian expansion along row zero. Index k means alpha^(n-k) beta^k.
    def pf(S):
        if not S: return [1]
        i=S[0]
        out=[0]*(len(S)//2+1)
        for j in range(1,len(S)):
            u=S[j]
            if not (A[i][u] or B[i][u]): continue
            for k,x in enumerate(pf(S[1:j]+S[j+1:])):
                x*=(-1)**(j+1)
                out[k]+=A[i][u]*x
                out[k+1]+=B[i][u]*x
        return out
    p=pf(V)
    det=[sum(x*y for i,x in enumerate(p) for j,y in enumerate(p) if i+j==k)
         for k in range(9)]
    return p,det

def audit():
    out={}
    # A. Signed products e_i e_j = cd(i,j) e_(i XOR j).
    table=[[cd(i,j) for j in Z] for i in Z]
    blocks=[{i^j for i in Z for j in Z if i//8==a and j//8==b and i^j<8}
            for a,b in product(range(2),repeat=2)]
    check(list(map(len,blocks))==[8,0,0,8] and
          all(cd(i,j)==cd(i,j,8) for i,j in E),'projection')
    S=sorted([frozenset(map(int,w)) for w in
              '0145 0246 0347 0127 0136 0235 0567'.split()],key=sorted)
    z=frozenset(V)
    code={z,frozenset(),*S,*(z-H for H in S)}
    words=code-{frozenset()}
    lines={frozenset((u,v,u^v)) for u,v in combinations(words,2)}
    check(len(code)==16 and len(lines)==35 and all(l<=words for l in lines),'PG')
    # Represent each quotient point by its support containing zero.
    quotient={frozenset((u,v,z^(u^v))) for u,v in combinations(S,2)}
    check(len(quotient)==7 and all(l<=set(S) for l in quotient),'quotient')
    roots={tuple(k*int(i==j) for j in V) for i in V for k in (-2,2)}
    for H in code:
        if len(H)==4:
            for signs in product((-1,1),repeat=4):
                f=dict(zip(sorted(H),signs))
                roots.add(tuple(f.get(i,0) for i in V))
    def rootclass(r,H):
        J=[i for i in H if r[i]]
        if not J: return 'complement'
        if sum(r[i]**2 for i in J)==4: return 'internal'
        if len(J)==2: return 'pair'+str(min(sorted(J),sorted(H-set(J))))
        raise AssertionError('glue')
    parts=[[H,[rootclass(r,H) for r in sorted(roots)]] for H in S]
    check(all(sorted(Counter(c).values())==[24,24,64,64,64] for H,c in parts),'roots')
    fano=[]
    trials=[]
    for a in combinations(N,3):
        H=frozenset((0,*a))
        bad=next(((i,j) for i,j in product(H,repeat=2) if i^j not in H),None)
        assoc=next(((i,j,k) for i,j,k in product(H,repeat=3)
                    if cd(i,j)*cd(i^j,k)!=cd(j,k)*cd(i,j^k)),None)
        trials.append([H,bad,assoc])
        if not bad and not assoc: fano.append(H)
    rich=[H for H in fano if H in S]
    plain=[H for H in fano if H not in S]
    d,=frozenset.intersection(*rich)-{0}
    check((len(plain),d)==(4,4) and frozenset(rich) in quotient,'rich line')
    def auto(q,s):
        return all(cd(i,j)*s[i^j]==s[i]*s[j]*cd(q[i],q[j])
                   for i in range(len(q)) for j in range(len(q)))
    GL=[(0,)+p for p in permutations(N)]
    GL=[q for q in GL if all(q[i^j]==q[i]^q[j] for i,j in E)]
    lifts={q:[(1,)+s for s in product((-1,1),repeat=7) if auto(q,(1,)+s)] for q in GL}
    Q=[q for q in GL if all(image(q,H) in S for H in S)]
    G=[(q,s) for q in Q for s in lifts[q]]
    def action(q,X): return tuple(X.index(image(q,H)) for H in X)
    kernel=[q for q in Q if action(q,rich)==(0,1,2)]
    check((len(GL),sum(map(len,lifts.values())),len(Q),len(G),len(kernel))==
          (168,1344,24,192,4) and all(comp(q,q)==V for q in kernel),'groups')
    # Swap 0,d before reading a support as an affine hyperplane.
    swap=tuple(x^d if x in (0,d) else x for x in V)
    def dualpoint(H):
        U=image(swap,H)
        return next(t for t in V if all(dot(t,x)==((x in U)^(0 in U)) for x in V))
    dual={(q,t):next(u for u in V if all(dot(u,q[x])==dot(t,x) for x in V))
          for q,t in product(Q,V)}
    check(all(dualpoint(image(q,H))==dual[q,dualpoint(H)] for q,H in product(Q,S))
          and all(dualpoint(H^K)==dualpoint(H)^dualpoint(K) for H,K in product(code,repeat=2))
          and {x for x in V if all(not dot(dualpoint(H),x) for H in rich)}=={0,d},'dual')
    def transported(q,s,v,t):
        # Normalize the sign of column zero after conjugation.
        return next(u for u in V if all(chi(u)[q[x]]==s[v]*s[x]*s[x^v]*chi(t)[x] for x in V))
    shear={q:[transported(q,lifts[q][0],v,0) for v in V] for q in Q}
    def rho(q,k):
        v,t=k
        return q[v],dual[q,t]^shear[q][v]
    check(all(transported(q,s,v,t)==rho(q,(v,t))[1] for q,s in G for v,t in E)
          and all(rho(q,rho(r,k))==rho(comp(q,r),k) for q,r,k in product(Q,Q,E))
          and all(dot(*rho(q,k))==dot(*k) for q,k in product(Q,E)),'cocycle')
    def section(group):
        # Nine binary unknowns B. Eliminate [B(qv)+q^-T B(v) | f_q(v)].
        rows=[]
        piv={}
        def B(k,x): return ((x>>(k//3))&1)<<(k%3)
        for q,v,j in product(group,V,range(3)):
            row=sum((((B(k,q[v])^dual[q,B(k,v)])>>j)&1)<<k for k in range(9))
            row|=((shear[q][v]>>j)&1)<<9
            w=1<<len(rows)
            rows.append(row)
            while row:
                h=(row&-row).bit_length()-1
                if h not in piv:
                    piv[h]=(row,w)
                    break
                row^=piv[h][0]
                w^=piv[h][1]
        ids=[i for i in range(len(rows)) if piv[9][1]>>i&1]
        check(sum(1 for i in ids if rows[i]&512)%2==1 and
              all(sum(rows[i]>>j&1 for i in ids)%2==0 for j in range(9)),'certificate')
        return dict(group=group,rows=rows,pivots=list(piv),inconsistent=ids,
                    ranks=[len(piv)-1,len(piv)])
    sec=[section(Q)]+[section([q for q in Q if image(q,H)==H]) for H in rich]
    check([r['ranks'] for r in sec]==[[8,9]]+[[7,8]]*3,'sections')
    check(all(isinstance(x,int) for row in table for x in row),'integer signs')
    check(all(R[v]==perm(shift(v),[cd(x,v,8) for x in V]) for v in V),'induced R')
    out['A']=dict(signs=table,blocks=blocks,arithmetic=S,code=code,lines=lines,
        quotient=quotient,dualpoints=[dualpoint(H) for H in S],roots=sorted(roots),
        classes=parts,trials=trials,rich=rich,plain=plain,d=d,Q=Q,G=G,kernel=kernel,
        actions=[(action(q,rich),action(q,plain)) for q in Q],shear=shear,
        shearRanks=Counter(len(set(f)).bit_length()-1 for f in shear.values()),sections=sec)

    # B. Orthogonal operator basis and signed axis.
    orbits=sorted({frozenset(rho(q,k) for q in Q) for k in E},key=min)
    skew=[k for k in E if dot(*k)]
    sizes=[sorted(len(o) for o in orbits if dot(*min(o))==u) for u in (0,1)]
    check(sizes==[[1,3,4,4,12,12],[1,3,6,6,12]],'orbits')
    check(all(tr(A)==scale((-1)**dot(*k),A) and mul(A,A)==scale((-1)**dot(*k),I)
              for k,A in W.items()) and all(sum(A[i][j]*B[i][j] for i,j in E)==8*(A==B)
              for A,B in product(W.values(),repeat=2)),'basis')
    def gm(g,h):
        q,s=g
        r,t=h
        return comp(q,r),tuple(t[i]*s[r[i]] for i in V)
    squares={gm(g,g) for g in G}
    while True:
        more={gm(g,h) for g,h in product(squares,repeat=2)}
        if more==squares: break
        squares=more
    def parity(q):
        a=action(q,plain)
        return (-1)**sum(x>y for x,y in combinations(a,2))
    chars=[[s[d]**i*parity(q)**j for q,s in G] for i,j in product(range(2),repeat=2)]
    check(len(squares)==48 and len(set(map(tuple,chars)))==4,'characters')
    for c in chars:
        f=dict(zip(G,c))
        check(all(f[gm(g,h)]==f[g]*f[h] for g,h in product(G,repeat=2)),'character law')
    spaces=[solve([(q,s,e) for (q,s),e in zip(G,c)]) for c in chars]
    X,Y=L[d],R[d]
    sx=tuple(X[i^d][i] for i in V)
    sy=tuple(Y[i^d][i] for i in V)
    axis=[(shift(d),sx,1)]
    spaces.extend([solve(axis),solve([(shift(d),tuple(e*a for a in sx),1) for e in (-1,1)])])
    check([u['dim'] for u in spaces]==[0,0,2,0,16,16] and chars[2].count(1)==96
          and Y==W[d,d] and rank([sx,sy])==2,'relative spaces')
    check(all(conj(perm(q,s),A)==scale(s[d],A) for q,s in G for A in (X,Y)),'axis')
    U=[x for x in V if sx[x]==sy[x]]
    pf,det=poly(X,Y)
    # On U the coefficient is alpha+beta, elsewhere alpha-beta.
    # Both squares must equal 1 for normalization, hence alpha*beta=0.
    check(U==[0,d] and det==[1,-4,4,4,-10,4,4,-4,1] and
          plus(mul(X,Y),mul(Y,X))==scale(-2,grade(U)),'polynomial')
    ham=[mul(scale(-1,Y),W[k]) for k in E if k not in skew]
    common=solve([(shift(d),sy,1)])
    check(all(plus(mul(tr(A),Y),mul(Y,A))==O for A in ham)
          and common['dim']==16,'Hamiltonian')
    check(all(conj(perm(q,s),op[v])==scale(s[v],op[q[v]])
              for q,s in G for v in N for op in (R,L)),'multiplication covariance')
    out['B']=dict(W=W,orbits=orbits,sizes=sizes,stabilizers={k:[q for q in Q if rho(q,k)==k] for k in E},
        signs=[[s[v] for v in V] for q,s in G],squares=squares,characters=chars,spaces=spaces,
        L=L,R=R,agree=U,pf=pf,det=det,normalized=[X,Y,scale(-1,X),scale(-1,Y)],
        Hamiltonian=ham,common=common)

    # C. Ranks on all 11 distinct supports. Generic axis support is constant
    # off the two singular lines, since every column has at most one entry.
    sectors=rich+plain+[H for H in S if H not in rich]
    def block(A,H):
        J=z-H
        def sub(B,C): return rank([[A[i][j] for j in sorted(C)] for i in sorted(B)])
        B=conj(grade(H),A)
        return [sub(H,H),sub(J,J),sub(H,J),rank(A),
                'zero' if A==O else '+' if B==A else '-' if B==scale(-1,A) else 'mixed']
    forms={k:W[k] for k in skew}
    forms.update(generic=plus(X,Y,2),equal=plus(X,Y),opposite=plus(X,Y,-1),origin=O)
    rows=[]
    for H in sectors:
        ranks={k:block(A,H) for k,A in forms.items()}
        check(all(ranks[v,t][0]==sum(x^v in H for x in H) for v,t in skew),'internal')
        if H in rich: check(ranks['generic']==[4,4,0,8,'+'],'axis no-go')
        eig=[4-rank([plus(I,T[d],e)[i] for i in sorted(J)]) for J in (z-H,H) for e in (1,-1)]
        if H in S: check(eig==([2]*4 if H in rich else [0]*4),'eigenspaces')
        rows.append(dict(H=H,grading=grade(H),member=auto(V,tuple(grade(H)[i][i] for i in V)),
                         ranks=ranks,eig=eig))
    classes=defaultdict(list)
    for i,j in P: classes[tuple(int((i in H)!=(j in H)) for H in S)].append((i,j))
    check(len(classes)==7 and all(len(set(sum(a,())))==8 for a in classes.values()),'matchings')
    out['C']=dict(rows=rows,classes=classes,counts={k:[sum(A[i][j]!=0 for i,j in pairs)
                  for pairs in classes.values()] for k,A in forms.items()})

    # D. Test both products, both orders, and nonincident controls.
    tests=[]
    for side,ops in [('R',R),('L',L)]:
        family=set()
        for v,H in product(N,[z]+sectors):
            D=grade(H)
            A,B=mul(ops[v],D),mul(D,ops[v])
            if H in fano or H==z:
                e=1 if v in H else -1
                check(A==scale(e,B) and tr(A)==scale(-e,A) and mul(A,A)==scale(-e,I),'grade')
                if e==1: family.add(A)
            tests.append([side,v,H,A,B,rank(A),labels.get(A),labels.get(B),tr(A)==scale(-1,A),mul(A,A)])
        check(len(family)==28 and sum(A in labels for A in family)==(28 if side=='R' else 0),'family')
    def pairform(i,j):
        return mul(R[i^j],grade(plane(i,j)) if i*j else I)
    link={}
    for line in lines:
        if z in line: continue
        i,j=sorted(z-frozenset.union(*line))
        link[i,j]=(line,labels[pairform(i,j)])
    check(len(link)==28 and {k for l,k in link.values()}==set(skew),'line bijection')
    for (i,j),(line,k) in link.items():
        for q,s in G:
            ij=tuple(sorted((q[i],q[j])))
            check(link[ij]==(frozenset(image(q,H) for H in line),rho(q,k))
                  and conj(perm(q,s),W[k])==scale(s[i^j],pairform(*ij)),'line transport')
    phi={}
    for H,J in permutations(plain,2):
        v,=(H&J)-{0}
        phi[plain.index(H),plain.index(J)]=labels[mul(R[v],grade(H))]
    orbit=set(phi.values())
    check(len(orbit)==12 and frozenset(orbit) in orbits,'plain orbit')
    for (i,j),k in phi.items():
        for q,s in G:
            p=action(q,plain)
            check(conj(perm(q,s),W[k])==scale(s[k[0]],W[phi[p[i],p[j]]]),'plain transport')
    # A transitive equivariant map is fixed by the image of one ordered pair.
    maps=sorted(k for k in orbit if all(rho(q,k)==k for q in Q if action(q,plain)[:2]==(0,1)))
    def ker(t): return frozenset(x for x in V if not dot(t,x))
    failures={k:[q for q in Q if image(q,ker(k[1]))!=ker(rho(q,k)[1])] for k in skew}
    out['D']=dict(tests=tests,linePairs=link,ordered=phi,possibleImages=maps,
                  kernelFailures=failures,transports=len(G)*len(link))

    # E. Enumerate edge sets before applying any operational conditions.
    def edges(q): return frozenset(tuple(sorted((i,q[i]))) for i in V)
    def move(q,e): return frozenset(tuple(sorted((q[i],q[j]))) for i,j in e)
    def cross(H,e): return sum((i in H)!=(j in H) for i,j in e)
    C={}
    rejected=Counter()
    for q,a,b in product(Q,N,N):
        m=tuple(x^a for x in q)
        if any(m[i]==i or m[m[i]]!=i for i in V):
            rejected['involution']+=1
            continue
        if edges(m)&edges(shift(b)):
            rejected['overlap']+=1
            continue
        walk=[0]
        for j in V:
            x=walk[-1]
            walk.append(x^b if j%2 else m[x])
        if len(set(walk[:8]))!=8 or walk[-1]:
            rejected['connectivity']+=1
            continue
        e=edges(m)|edges(shift(b))
        h=b^q[b]
        check(e not in C and q[a]==a and comp(q,q)==V and
              all(walk[i]^walk[(i+4)%8]==h for i in V),'half-turn')
        H=plane(b,h)
        F=mul(R[b],grade(H))
        k=labels[F]
        pair=tuple(sorted((h,h^b)))
        check(link[pair][1]==k and F==pairform(*pair),'factorization')
        c=[cross(J,e) for J in rich]
        nd=sum(i^j==d for i,j in e)
        check(sum(c)==2*(8-nd) and ((H in plain)==(nd==2)==(sorted(c)==[2,4,6])),'cuts')
        A=plus(perm(m),T[b])
        B=plus(mul(A,A),I,-2)
        rev=bool(dot(k[1],h))
        check(conj(T[h],F)==scale(-1 if rev else 1,F)
              and mul(B,B)==scale(2,plus(I,T[h])) and rank(B)==4
              and (mul(mul(B,F),B)==O)==rev,'isotropy')
        C[e]=dict(id=len(C),q=q,a=a,b=b,h=h,m=m,walk=walk,edges=e,pair=pair,
            plane=H,label=k,F=F,A=A,B=B,reverses=rev,richCuts=c,nd=nd,
            cuts=[cross(J,e) for J in S],matchingImages=[[image(m,J),image(shift(b),J)] for J in S],
            left=mul(L[b],grade(H)),ungraded=R[b],branch=0 if a==d else 2 if h==d else 1)
    def ids(es): return sorted(C[e]['id'] for e in es)
    def fibers(es):
        f=defaultdict(list)
        for e in es: f[C[e]['label']].append(e)
        return f
    def inverse(es): return {k:ids(v) for k,v in fibers(es).items()}
    branches=[[e for e in C if C[e]['branch']==i] for i in range(3)]
    for es,n in zip(branches,[12,12,6]):
        check(len(es)==24 and {move(q,es[0]) for q in Q}==set(es)
              and len(fibers(es))==n and all(len(v)==24//n for v in fibers(es).values()),'branch')
    for e,r in C.items():
        for q in Q:
            u=C[move(q,e)]
            check(u['label']==rho(q,r['label']) and u['h']==q[r['h']],'cycle covariance')
    cuts=Counter(tuple(r['richCuts']) for r in C.values())
    check(len(C)==72 and len(cuts)==9 and set(cuts.values())=={8} and
          len(fibers(C))==18 and all(len(v)==4 for v in fibers(C).values()),'population')
    out['E']=dict(cycles=list(C.values()),rejected=rejected,cuts=cuts,inverse=inverse(C),
                  branches=[inverse(es) for es in branches])

    # F. Keep unsigned graph transport distinct from signed conjugation.
    anchored=branches[0]
    exchanges=[]
    hist=Counter()
    for k,es in sorted(fibers(anchored).items()):
        e,f=sorted(es,key=lambda x:not C[x]['reverses'])
        r,u=C[e],C[f]
        check(r['reverses'] and not u['reverses'] and r['h']^u['h']==k[0],'fiber')
        q,=[q for q in Q if move(q,e)==f]
        data=[]
        for s in lifts[q]:
            g=perm(q,s)
            neg=sorted(tuple(sorted((q[i],q[j]))) for i,j in e if s[i]!=s[j])
            data.append(dict(sign=s,form=conj(g,r['F'])==r['F'],axis=conj(g,T[d])==T[d],
                             exact=conj(g,r['A'])==u['A'],negative=neg))
        counts=(sum(x['form'] for x in data),sum(x['form'] and x['axis'] for x in data),
                sum(x['exact'] for x in data))
        hist[counts]+=1
        exchanges.append(dict(label=k,reverse=r['id'],preserve=u['id'],q=q,lifts=data,
            fixedF=[i for i,(p,s) in enumerate(G) if rho(p,k)==k and s[k[0]]==1]))
    check(hist=={(4,2,0):6,(4,0,0):6},'exchange')
    axis=mul(T[d],Y)
    U=frozenset(i for i in V if axis[i][i]==1)
    keep=[(q,s) for q,s in G if conj(perm(q,s),T[d])==T[d]]
    check(U in plain and axis==grade(U) and len(keep)==24 and
          all(image(q,U)==U for q,s in keep),'positive axis')
    same=[e for e in anchored if C[e]['plane']==U]
    selected=[e for e in same if C[e]['reverses']]
    pure=[q for q,s in G if s==one]
    # On a connected positive graph, s_i*s_j=1 along every edge forces
    # constant signs. The unit is fixed, so exact transport requires s=+1.
    for e,r in C.items():
        for q in pure:
            u=C[move(q,e)]
            check((e==move(q,e))==(q==V) and all(conj(perm(q),r[k])==u[k] for k in ('A','F'))
                  and conj(perm(q),T[r['h']])==T[u['h']],'positive action')
    check([len(same),len(selected),len(pure)]==[6,3,3] and
          {move(q,selected[0]) for q in pure}==set(selected),'conditional orbit')
    check(all(comp(comp(q,q),q)==V for q in pure),'C3')
    out['F']=dict(exchanges=exchanges,hist=hist,axis=U,keep=keep,pure=pure,
        stages=[ids(es) for es in (C,anchored,same,selected)],
        ablation=[[i,j,k,ids(e for e,r in C.items() if (not i or r['a']==d)
                   and (not j or r['plane']==U) and (not k or r['reverses']))]
                   for i,j,k in product((0,1),repeat=3)])

    # G. Test every diagonal lift, including the exchange witnesses.
    parent=[]
    for q,s in G:
        p=q+tuple(x+8 for x in q)
        parent.append([auto(p,s+s),all((i<8)==(p[i]<8) for i in Z)])
    check(all(all(x) for x in parent),'parent lifts')
    for r in C.values():
        v=r['b']
        local=perm(shift(v),[cd(x,v,8) for x in V])
        check(mul(local,grade(r['plane']))==r['F'],'8D comparison')
    out['G']=dict(lifts=parent,products=len(G)*256,equal8D=len(C),
                  additional_exclusions=0,scope='first block and diagonal lifts only')
    return out

def held(out):
    # H. SIM14.0 canonical [0 I;-I 0] and canonical-to-graph representative.
    cv=(0,4,1,5,7,3,6,2)
    rep=(0,1,4,5,2,3,6,7)
    old=['0123','0145','0167','0247','0256','0346','0357','1246',
         '1257','1347','1356','2345','2367','4567']
    check({image(cv,map(int,w)) for w in old}=={H for H in out['A']['code'] if len(H)==4},'support conversion')
    ops=[(1,0,3,2,5,4,7,6),(7,6,5,4,3,2,1,0),(2,3,0,1,6,7,4,5)]
    dirs=[next(v for v in V if T[v]==conj(perm(cv),perm(p))) for p in ops]
    canonical=perm(shift(4),(-1,)*4+(1,)*4)
    basis=perm(comp(cv,rep))
    omega=conj(basis,canonical)
    check(dirs==[4,2,1] and conj(tr(basis),omega)==canonical,'directions')
    edges=[(0,1),(0,2),(1,3),(2,4),(3,5),(4,6),(5,7),(6,7)]
    e=frozenset(tuple(sorted((cv[i],cv[j]))) for i,j in edges)
    r,=[r for r in out['E']['cycles'] if r['edges']==e]
    F=r['F']
    table=[]
    for H in out['A']['arithmetic']:
        table.append([sorted(H),*[sum(x^v in H for x in H) for v in dirs],
                      sum((x in H)!=(y in H) for x,y in e)])
    k=r['label']
    bad=out['D']['kernelFailures'][k]
    swap=(0,1,3,2,4,5,7,6)
    check(k==(1,3) and r['id'] in out['F']['stages'][-1] and F==scale(-1,omega)
          and len(bad)==18 and swap in bad and R[1]==W[1,7] and grade(r['plane'])==W[0,4],'frozen')
    check(r['h']==dirs[1] and r['b']==dirs[2] and out['A']['d']==dirs[0],'joint match')
    return dict(directions=dirs,record=r,omega=omega,exact=F==omega,opposite=F==scale(-1,omega),
        matching=all(abs(F[i][j])==abs(omega[i][j]) for i,j in E),columns=[tr(F),tr(omega)],
        sectors=table,kernelFailures=bad,worked='R1 Gamma_0123 = T1 D7 D4 = T1 D3 = -Omega')

def run(compare=True):
    out=audit()
    seal=digest(out)
    log=[]
    def say(*x):
        log.append(' '.join(map(str,x)))
        print(log[-1])
    say('SIM17.8 | P0 chosen projection | P1 supplied arithmetic | exact')
    for k,u in out.items():
        if k=='A': say(k,'PASS d',u['d'],'PG lines',len(u['lines']),'section ranks',[s['ranks'] for s in u['sections']])
        if k=='B': say(k,'PASS orbits',u['sizes'],'spaces',[s['dim'] for s in u['spaces']],'Pf',u['pf'],'det',u['det'])
        if k=='C': say(k,'PASS supports',len(u['rows']),'first generic ranks',u['rows'][0]['ranks']['generic'])
        if k=='D': say(k,'PASS projective pairs',len(u['linePairs']),'transports',u['transports'],'maps',u['possibleImages'])
        if k=='E': say(k,'PASS cycles',len(u['cycles']),'labels',len(u['inverse']),'rich cuts',dict(u['cuts']))
        if k=='F': say(k,'PASS lifts',dict(u['hist']),'conditional stages',list(map(len,u['stages'])))
        if k=='G': say(k,'PASS',u['products'],'parent products | additional exclusions',u['additional_exclusions'])
    for i in out['F']['stages'][-1]:
        r=out['E']['cycles'][i]
        say('Survivor',i,'b,h,t',r['b'],r['h'],r['label'][1],'edges',sorted(r['edges']))
    say('A-G SHA256',seal)
    if compare:
        H=held(out)
        check(digest(out)==seal,'upstream mutation')
        out['H']=H
        say('H PASS retrospective',H['worked'],'exact',H['exact'],'matching',H['matching'])
        for row in H['sectors']: say('support, p,h,s ranks, cuts',row)
        for j,(x,y) in enumerate(zip(*H['columns'])): say('column',j,'F',x,'Omega',y)
    say('OPEN | unique labeled OPS, independent orientation and parent necessity')
    report=dict(sim='SIM17.8',version=1,upstream_sha256=seal,gates=out,summary=log)
    packet=encode(report)
    output='\n'.join(log)+'\n'
    for name,text in [('Truth_Packet.json',packet),('Test_Output.txt',output)]:
        try: Path('SIM17.8_'+name).write_text(text,encoding='utf-8')
        except OSError as err: print('Use print(PACKET) or print(LOG)',err)
    return packet,output

if __name__=='__main__':
    PACKET,LOG=run()






"""

RESLUTS:

SIM17.8 | P0 chosen projection | P1 supplied arithmetic | exact
A PASS d 4 PG lines 35 section ranks [[8, 9], [7, 8], [7, 8], [7, 8]]
B PASS orbits [[1, 3, 4, 4, 12, 12], [1, 3, 6, 6, 12]] spaces [0, 0, 2, 0, 16, 16] Pf [-1, 2, 0, -2, 1] det [1, -4, 4, 4, -10, 4, 4, -4, 1]
C PASS supports 11 first generic ranks [4, 4, 0, 8, '+']
D PASS projective pairs 28 transports 5376 maps [(1, 1), (1, 3)]
E PASS cycles 72 labels 18 rich cuts {(4, 2, 6): 8, (4, 6, 2): 8, (4, 4, 8): 8, (4, 8, 4): 8, (2, 6, 4): 8, (6, 2, 4): 8, (2, 4, 6): 8, (6, 4, 2): 8, (8, 4, 4): 8}
F PASS lifts {(4, 2, 0): 6, (4, 0, 0): 6} conditional stages [72, 24, 6, 3]
G PASS 49152 parent products | additional exclusions 0
Survivor 1 b,h,t 3 1 1 edges [(0, 3), (0, 4), (1, 2), (1, 5), (2, 7), (3, 6), (4, 7), (5, 6)]
Survivor 25 b,h,t 2 3 2 edges [(0, 2), (0, 4), (1, 3), (1, 6), (2, 5), (3, 7), (4, 6), (5, 7)]
Survivor 32 b,h,t 1 2 3 edges [(0, 1), (0, 4), (1, 7), (2, 3), (2, 6), (3, 5), (4, 5), (6, 7)]
A-G SHA256 fccc660c925bd48aa72eb151edefb2510c0f1b88d5a74c49b36b7dc1c8d7c360
H PASS retrospective R1 Gamma_0123 = T1 D7 D4 = T1 D3 = -Omega exact False matching True
support, p,h,s ranks, cuts [[0, 1, 2, 7], 0, 2, 2, 4]
support, p,h,s ranks, cuts [[0, 1, 3, 6], 0, 2, 2, 6]
support, p,h,s ranks, cuts [[0, 1, 4, 5], 4, 0, 4, 2]
support, p,h,s ranks, cuts [[0, 2, 3, 5], 0, 2, 2, 4]
support, p,h,s ranks, cuts [[0, 2, 4, 6], 4, 4, 0, 4]
support, p,h,s ranks, cuts [[0, 3, 4, 7], 4, 0, 0, 6]
support, p,h,s ranks, cuts [[0, 5, 6, 7], 0, 2, 2, 6]
column 0 F (0, 1, 0, 0, 0, 0, 0, 0) Omega (0, -1, 0, 0, 0, 0, 0, 0)
column 1 F (-1, 0, 0, 0, 0, 0, 0, 0) Omega (1, 0, 0, 0, 0, 0, 0, 0)
column 2 F (0, 0, 0, -1, 0, 0, 0, 0) Omega (0, 0, 0, 1, 0, 0, 0, 0)
column 3 F (0, 0, 1, 0, 0, 0, 0, 0) Omega (0, 0, -1, 0, 0, 0, 0, 0)
column 4 F (0, 0, 0, 0, 0, 1, 0, 0) Omega (0, 0, 0, 0, 0, -1, 0, 0)
column 5 F (0, 0, 0, 0, -1, 0, 0, 0) Omega (0, 0, 0, 0, 1, 0, 0, 0)
column 6 F (0, 0, 0, 0, 0, 0, 0, -1) Omega (0, 0, 0, 0, 0, 0, 0, 1)
column 7 F (0, 0, 0, 0, 0, 0, 1, 0) Omega (0, 0, 0, 0, 0, 0, -1, 0)
OPEN | unique labeled OPS, independent orientation and parent necessity

"""
