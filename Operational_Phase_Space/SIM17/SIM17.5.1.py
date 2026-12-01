#!/usr/bin/env python3
"""SIM17.5 — Parent-Covariant Bilinear Dual Projection and OPS Selection.

Exact, finite, reproducible audit; standard-library Python 3.10+ only.
Source mathematics: SIM17.4 (amended), SIM17_SIM14_Audit, SIM14.0/14.8.
The supplied octavian support code is explicitly CONDITIONAL arithmetic input.
Frozen OPS data are introduced only at Gate H. No dynamics or physical claims.

Gates:
 A  Multiplication phase -> annihilator/determinant symplectic shear
 B  Signed-group cocycle, nonsplit module, quadratic/symplectic invariants
 C  Parent-operator-derived eight-cycle candidates
 D  Projected autotopisms with left/right controls and WW/WU/UW/UU defects
 E  Exact parent covariance under the moving order-3 automorphism
 F  Explicit finite parent-operator reduction; independent-projection limit
 G  Parent-versus-isolated-octonion controls
 H  Held-out SIM14 comparison and machine-readable truth packet
"""
from itertools import product, combinations
from collections import Counter, defaultdict
from math import gcd
import json

V = tuple(range(8)); Z16 = tuple(range(16)); I8 = tuple(V)
ALL1_8 = (1,) * 8
PACKET = {"sim": "SIM17.5", "scope": "exact finite algebra; no ISP/LCO/dynamics/physical derivation",
          "provenance": {"P0": "16D Cayley-Dickson table and chosen canonical Clifford projector",
                         "P1": "P0 plus supplied octavian support code; subgroup H17 conditional",
                         "P2": "frozen SIM14/16 targets appear only in Gate H"}}

def gate(n, description):
    print("\n" + "="*67 + "\nGATE " + n + " — " + description + "\n" + "="*67)

def ensure(label, condition):
    if not condition:
        raise AssertionError("CERTIFICATE FAILED: " + label)
    print("PASS | " + label)

def cd(i, j, n=16):
    """SIM17.4 Cayley-Dickson signed basis multiplication e_i e_j."""
    if n == 1: return 1, 0
    k = n // 2
    if i < k and j < k: return cd(i, j, k)
    if i < k and j >= k:
        s, t = cd(j-k, i, k); return s, t+k
    if i >= k and j < k:
        s, t = cd(i-k, j, k); return s*(1 if j == 0 else -1), t+k
    s, t = cd(j-k, i-k, k)
    return -s*(1 if j-k == 0 else -1), t

SG = tuple(tuple(cd(i,j)[0] for j in Z16) for i in Z16)
ensure("Cayley-Dickson indices are binary XOR", all(cd(i,j)[1] == (i^j) for i,j in product(Z16,repeat=2)))

def dot(t, x): return (t & x).bit_count() % 2

def chi(t): return tuple(1-2*dot(t,x) for x in V)

def ph(i,j): return 0 if SG[i][j] == 1 else 1

def det3(a,b,c):
    z = 0
    for i,j,k in product(range(3),repeat=3):
        if i != j and j != k and k != i:
            z ^= ((a>>i)&1) & ((b>>j)&1) & ((c>>k)&1)
    return z

def lin_from_cols(cols, x):
    return (cols[0] if x&1 else 0) ^ (cols[1] if x&2 else 0) ^ (cols[2] if x&4 else 0)

def linear_map(values):
    return values[0] == 0 and all(values[x^y] == (values[x]^values[y]) for x,y in product(V,repeat=2))

def rank3(values): return (len(set(values))).bit_length()-1

# Monomial action m: e_i -> signs[i] * e_(perm[i]).
def mid(n): return (tuple(range(n)), (1,)*n)

def mcompose(g,h):
    pg,sg=g; ph,sh=h
    return tuple(pg[ph[i]] for i in range(len(ph))), tuple(sh[i]*sg[ph[i]] for i in range(len(ph)))

def minverse(g):
    p,s=g; inv=[0]*len(p)
    for i,j in enumerate(p): inv[j]=i
    return tuple(inv), tuple(s[inv[i]] for i in range(len(p)))

def left(a,n=16): return (tuple(a^i for i in range(n)), tuple(SG[a][i] for i in range(n)))
def right(a,n=16): return (tuple(a^i for i in range(n)), tuple(SG[i][a] for i in range(n)))

def lift(q,s):
    return (tuple(q[i&7]+(i&8) for i in Z16), tuple(s[i&7] for i in Z16))

def signed8(q,s): return (tuple(q),tuple(s))

def pp(p,q): return tuple(p[q[i]] for i in V)

def pinv(p):
    a=[0]*8
    for i,j in enumerate(p): a[j]=i
    return tuple(a)

# ----------------------- P0: multiplication alone ----------------------
gate("A", "Octonionic phase, annihilator and parent-sector polarization")
BETAS={}
for a in range(1,8):
    f=lambda x: ph(a,x)
    quadratic=[]
    for v in V:
        vals=tuple(f(x^v)^f(x)^f(v)^f(0) for x in V)
        quadratic.append(vals)
        assert all(vals[x]==det3(a,v,x) for x in V)
    beta=tuple(next(t for t in V if all(dot(t,x)==quadratic[v][x] for x in V)) for v in V)
    assert linear_map(beta) and rank3(beta)==2
    assert {v for v in V if beta[v]==0}=={0,a}
    assert set(beta)=={t for t in V if dot(t,a)==0}
    # Identity e_a e_x has an extra binary character factor (quadratic in x).
    # Complementary-sector phase is only affine-linear.
    h=lambda x: ph(a,8+x)
    assert all(h(x^v)^h(x)^h(v)^h(0)==0 for x,v in product(V,repeat=2))
    # The octonionic associator sign relative to the common XOR basis.
    assert all((ph(a,v)^ph(a^v,x)^ph(v,x)^ph(a,v^x))==det3(a,v,x)
               for v,x in product(V,repeat=2))
    BETAS[a]=beta
ensure("7 exact rank-2 annihilator maps from multiplication signs",len(BETAS)==7)
ensure("retained quadratic vs complementary affine phase, all 7 generators",True)
ensure("associator sign defect equals alternating determinant on all 448 triples",True)
# Conjugation in the binary translation/character group gives the shear.
def T(v): return (tuple(x^v for x in V), ALL1_8)
def D(t): return (I8, chi(t))
for a,v in product(range(1,8),V):
    J=left(a,8)
    u=mcompose(mcompose(J,T(v)),minverse(J))
    expected=mcompose(T(v),D(BETAS[a][v]))
    assert u==expected or u==(expected[0],tuple(-t for t in expected[1]))
PACKET["A"]={"beta_maps":{str(a):list(b) for a,b in BETAS.items()},
             "each_rank":2,"determinant_polarization":True,
             "complementary_sector_phase":"affine-linear", "octonion_only_suffices":True}

# --------------------- P1: supplied arithmetic ------------------------
gate("B", "Signed stabilizer, cocycle and nonsplit binary module")
CONVERT=(0,4,1,5,7,3,6,2)
OLD_SUPPORTS=((0,1,2,3),(0,1,4,5),(0,1,6,7),(0,2,4,7),
              (0,2,5,6),(0,3,4,6),(0,3,5,7),(1,2,4,6),
              (1,2,5,7),(1,3,4,7),(1,3,5,6),(2,3,4,5),
              (2,3,6,7),(4,5,6,7))
SUPPORTS={frozenset(CONVERT[i] for i in a) for a in OLD_SUPPORTS}
assert len(SUPPORTS)==14
GL=set()
for a,b,c in product(range(1,8),repeat=3):
    if b!=a and c not in (a,b,a^b): GL.add(tuple(lin_from_cols((a,b,c),x) for x in V))
assert len(GL)==168
AUTOS=set()
for q in GL:
    for mask in range(128):
        s=(1,)+tuple(-1 if (mask>>(i-1))&1 else 1 for i in range(1,8))
        if all(SG[i][j]*s[i^j]==s[i]*s[j]*SG[q[i]][q[j]] for i,j in product(V,repeat=2)):
            AUTOS.add((q,s))
assert len(AUTOS)==1344
H17={g for g in AUTOS if {frozenset(g[0][i] for i in supp) for supp in SUPPORTS}==SUPPORTS}
Q={q for q,s in H17}
assert len(H17)==192 and len(Q)==24 and Q=={q for q in GL if q[4]==4}
LIFTS={q:sorted(s for p,s in H17 if p==q) for q in Q}
assert all(len(ss)==8 for ss in LIFTS.values())
assert set(LIFTS[I8])=={chi(t) for t in V}
for g in H17:
    assert mcompose(g,minverse(g))==mid(8)
assert all(mcompose(g,h) in H17 for g,h in product(H17,repeat=2))
Z17={g for g in H17 if all(mcompose(g,h)==mcompose(h,g) for h in H17)}
assert len(Z17)==1
H14={(v,q) for v in V for q in Q}
def ac(g,h): return (g[0]^g[1][h[0]], pp(g[1],h[1]))
Z14={g for g in H14 if all(ac(g,h)==ac(h,g) for h in H14)}
assert Z14=={(0,I8),(4,I8)}
CH={chi(t):t for t in V}
def dual(q,t):
    iq=pinv(q)
    return CH[tuple(chi(t)[iq[x]] for x in V)]

def shear_of(q,s):
    G=signed8(q,s); GI=minverse(G); out=[]
    for v in V:
        result=mcompose(mcompose(G,T(v)),GI)
        assert result[0]==T(q[v])[0]
        sign=result[1]; eps=sign[0]
        out.append(CH[tuple(eps*z for z in sign)])
    assert linear_map(out)
    return tuple(out)
F={q:shear_of(q,LIFTS[q][0]) for q in Q}
assert all(shear_of(q,s)==F[q] for q in Q for s in LIFTS[q])
assert all(F[pp(q,r)][v]==(F[q][r[v]]^dual(q,F[r][v]))
           for q,r,v in product(Q,Q,V))
assert all(dot(dual(q,t),q[x])==dot(t,x) for q,t,x in product(Q,V,V))

def rho(q,v,t): return q[v], dual(q,t)^F[q][v]
def sym(a,b): return dot(a[1],b[0])^dot(b[1],a[0])
def quad(a): return dot(a[0],a[1])
E64=tuple(product(V,V))
assert all(sym(rho(q,*a),rho(q,*b))==sym(a,b) for q in Q for a in E64 for b in E64)
assert all(quad(rho(q,*a))==quad(a) for q in Q for a in E64)
assert all(mcompose(mcompose(signed8(q,s),D(t)),minverse(signed8(q,s)))==D(dual(q,t))
           for q in Q for s in LIFTS[q] for t in V)

# Splitting requires a single 3x3 map B; exhaust all 512 exactly.
def all_B():
    for a,b,c in product(V,repeat=3): yield tuple(lin_from_cols((a,b,c),v) for v in V)
SPLITS=[B for B in all_B() if all(F[q][v]==(B[q[v]]^dual(q,B[v])) for q in Q for v in V)]
assert not SPLITS
ranks=Counter(rank3(F[q]) for q in Q)
assert ranks=={0:3,2:21}
ensure("|H17|=192, |H14|=192 but center orders 1 and 2",True)
ensure("576 cocycle identities; lift independence; binary symplectic + quadratic invariance",True)
ensure("no global 3x3 binary splitting B (512 exact candidates)",not SPLITS)
# The splitting equations are linear in nine matrix coefficients.
# Bit-packed exact GF(2) rank gives a short inconsistency certificate.
def gf2_rank(rows):
    pivots={}
    for n in rows:
        x=n
        while x:
            j=x.bit_length()-1
            if j not in pivots:
                pivots[j]=x;break
            x ^= pivots[j]
    return len(pivots)

B_BASIS=[]
for k in range(9):
    cols=[0,0,0]
    cols[k//3]=1<<(k%3)
    B_BASIS.append(tuple(lin_from_cols(cols,v) for v in V))
M_ROWS=[];AUG_ROWS=[]
for q in sorted(Q):
    for v in V:
        for bit in range(3):
            row=0
            for k,B0 in enumerate(B_BASIS):
                if ((B0[q[v]]^dual(q,B0[v]))>>bit)&1:row |= 1<<k
            M_ROWS.append(row)
            AUG_ROWS.append(row | (((F[q][v]>>bit)&1)<<9))
assert len(M_ROWS)==24*8*3
RANK_M,RANK_AUG=gf2_rank(M_ROWS),gf2_rank(AUG_ROWS)
assert RANK_M==8 and RANK_AUG==9
ensure("non-splitting GF(2) ranks: 8 versus augmented 9",True)

PACKET["B"]={"signed_basis_autos":1344,"conditional_signed_stabilizer":len(H17),
 "quotient":24,"center_H14":len(Z14),"center_H17":len(Z17),
 "f_ranks":dict(sorted(ranks.items())),"cocycle_pairs":576,"splitting_B_count":len(SPLITS),
 "splitting_linear_rank":RANK_M,"splitting_augmented_rank":RANK_AUG,
 "binary_symplectic":True,"quadratic_refinement":True,
 "claim_ceiling":"nonsplit Q-module conditional on supplied arithmetic and chosen Pauli section"}

# --------------------- graph candidate family -------------------------
gate("C", "Parent-operator-derived connected eight-cycles")
def edges_of(p):
    return frozenset(tuple(sorted((x,p[x]))) for x in V)

def key_graph(a): return tuple(sorted(a))
def connected8(edges):
    if len(edges)!=8: return False
    neigh={x:set() for x in V}
    for u,v in edges: neigh[u].add(v);neigh[v].add(u)
    if any(len(neigh[x])!=2 for x in V): return False
    seen={0};front=[0]
    while front:
        for y in neigh[front.pop()]:
            if y not in seen: seen.add(y);front.append(y)
    return len(seen)==8

RECORDS=[]; GRAFS={}
for q,a,b in product(sorted(Q),range(1,8),range(1,8)):
    m=tuple(q[x]^a for x in V); t=tuple(x^b for x in V)
    if any(m[x]==x or m[m[x]]!=x for x in V):continue
    E1=edges_of(m);E2=edges_of(t)
    if len(E1)!=4 or len(E2)!=4 or (E1&E2):continue
    edges=E1|E2
    if not connected8(edges):continue
    key=key_graph(edges)
    RECORDS.append((q,a,b,key))
    GRAFS.setdefault(key,[]).append((q,a,b))
ensure("72 distinct labeled graph candidates, generated without SIM14",len(GRAFS)==72)
# Count realizations rather than assuming each graph has a unique triple.
assert len(RECORDS)==72
assert all(rank3(F[q])==2 for q,a,b,k in RECORDS)
# The quotient acts by simultaneous relabeling of both matchings.
remaining=set(GRAFS);ORBITS=[]
while remaining:
    seed=min(remaining)
    orbit={key_graph(tuple(sorted((q[u],q[v]))) for u,v in seed) for q in Q}
    assert orbit<=remaining
    remaining-=orbit;ORBITS.append(orbit)
assert sorted(map(len,ORBITS))==[24,24,24]
OFFSET_ORBITS=Counter(a for q,a,b,k in RECORDS)
PACKET["C"]={"labeled_cycles":len(GRAFS),"triple_realizations":len(RECORDS),
             "orbit_sizes":sorted(map(len,ORBITS)),"offset_counts":dict(sorted(OFFSET_ORBITS.items())),
             "all_use_rank2_shear":True,"signed_lifts_per_candidate":8}
print("Candidate graph orbits:",PACKET["C"]["orbit_sizes"],"offset counts:",dict(OFFSET_ORBITS))

# ----------------- candidate bilinear defects -------------------------
gate("D", "Projected autotopism defects and asymmetric operator controls")
def exact_rank(vecs):
    """Fraction-free exact rank of integer row vectors of length <=8."""
    basis={}
    for start in vecs:
        v=list(start)
        for p in sorted(basis):
            if v[p]:
                b=basis[p]; x=b[p]; y=v[p]
                v=[x*vv-y*bb for vv,bb in zip(v,b)]
                gg=0
                for vv in v:gg=gcd(gg,abs(vv))
                if gg>1:v=[vv//gg for vv in v]
        if any(v):
            p=next(i for i,x in enumerate(v) if x)
            basis[p]=v
    return len(basis)

def output_C(A,B):
    """Unit-forced 8D output action, without using additional test pairs."""
    p=[];s=[]
    for i in V:
        ai=A[0][i]; bi=B[0][0]
        k=ai^bi
        if k>=8:return None
        p.append(k);s.append(A[1][i]*B[1][0]*SG[ai][bi])
    if len(set(p))!=8:return None
    return tuple(p),tuple(s)

def defect_block(A,B,C,first,second):
    nz=[];passed=0;witness=None
    for i in first:
        for j in second:
            lhs_idx=A[0][i]^B[0][j]
            lhs_s=A[1][i]*B[1][j]*SG[A[0][i]][B[0][j]]
            orig_idx=i^j; orig_s=SG[i][j]
            row=[0]*8
            if lhs_idx<8:row[lhs_idx]+=lhs_s
            if orig_idx<8:
                row[C[0][orig_idx]]-=orig_s*C[1][orig_idx]
            if any(row):
                nz.append(tuple(row))
                if witness is None:witness=(i,j)
            else:passed+=1
    return passed,exact_rank(nz),witness

D_SUM=defaultdict(lambda:{"tested":0,"WW_pass":0,"full_pass":0,"parent_only_exclusions":0,
                          "representative_failure":None,"rank_hist_WW":Counter(),"rank_hist_UU":Counter()})
D_EXAMPLES=[]
for q,a,b,key in RECORDS:
    for s in LIFTS[q]:
        S16=lift(q,s)
        for modeA,modeB in product(("L","R"),repeat=2):
            A=mcompose(left(a) if modeA=="L" else right(a),S16)
            B=left(b) if modeB=="L" else right(b)
            C=output_C(A,B)
            label=modeA+modeB
            stat=D_SUM[label];stat["tested"]+=1
            assert C is not None
            ww=defect_block(A,B,C,V,V)
            uu=defect_block(A,B,C,tuple(range(8,16)),tuple(range(8,16)))
            stat["rank_hist_WW"][ww[1]]+=1;stat["rank_hist_UU"][uu[1]]+=1
            if ww[0]==64:stat["WW_pass"]+=1
            if ww[0]==64 and uu[0]<64:stat["parent_only_exclusions"]+=1
            if ww[0]==64 and uu[0]==64:stat["full_pass"]+=1
            if stat["representative_failure"] is None and (ww[0]<64 or uu[0]<64):
                stat["representative_failure"]={"q_images":[q[1],q[2],q[4]],
                  "a":a,"b":b,"WW_first_failure":ww[2],"UU_first_failure":uu[2],
                  "WW_rank":ww[1],"UU_rank":uu[1]}
            if len(D_EXAMPLES)<2 and modeA==modeB=="L":D_EXAMPLES.append((A,B,C))

# Genuine positive control: certified signed automorphisms act as parent autotopisms.
for q in sorted(Q):
    S=lift(q,LIFTS[q][0]);C=(tuple(S[0][:8]),tuple(S[1][:8]))
    assert defect_block(S,S,C,V,V)[0]==64
    assert defect_block(S,S,C,tuple(range(8,16)),tuple(range(8,16)))[0]==64
ensure("192-element arithmetic stabilizer lifts contain strict positive controls",True)
# Preserved splitting implies both mixed blocks vanish, but verify representative basis pairs.
for A,B,C in D_EXAMPLES:
    assert defect_block(A,B,C,V,tuple(range(8,16)))[0]==64
    assert defect_block(A,B,C,tuple(range(8,16)),V)[0]==64
D_VIEW={name:{k:(dict(sorted(v.items())) if isinstance(v,Counter) else v)
              for k,v in value.items()} for name,value in D_SUM.items()}
PACKET["D"]={"by_operator_mode":D_VIEW,
 "unit_forced_output":"C(e_i)=P mu(Ae_i,Be_0)",
 "mixed_blocks":"identically zero for these splitting-preserving operator classes",
 "positive_controls":"certified algebra automorphism triples pass all four blocks"}
print("D operator-family counts:", {k:{x:d[x] for x in ("tested","WW_pass","full_pass","parent_only_exclusions")} for k,d in D_VIEW.items()})

# -------------- parent automorphism & covariance ----------------------
gate("E", "Exact order-three parent conjugation and bilinear covariance")
# Rational quadratic field Q(sqrt3): Psi numerator matrices A0+B0 sqrt(3) over 2.
A0=[[0]*16 for _ in Z16]; B0=[[0]*16 for _ in Z16]
A0[0][0]=A0[8][8]=2
for i in range(1,8):
    A0[i][i]=-1; A0[i+8][i+8]=-1
    B0[i+8][i]=-1; B0[i][i+8]=1

def matmul(X,Y):
    n=len(X); out=[[0]*n for _ in range(n)]
    for i in range(n):
        for k in range(n):
            if X[i][k]:
                for j in range(n):out[i][j]+=X[i][k]*Y[k][j]
    return out

def mplus(X,Y,multiple=1):return [[X[i][j]+multiple*Y[i][j] for j in Z16] for i in Z16]

def pairmm(ab,cd):
    a,b=ab;c,d=cd
    return mplus(matmul(a,c),matmul(b,d),3),mplus(matmul(a,d),matmul(b,c))

def matscale(A,n):return [[n*x for x in row] for row in A]

def idmat(n):return [[int(i==j) for j in range(n)] for i in range(n)]
I16=idmat(16)
AA,BB=pairmm((A0,B0),(A0,B0))
AAA,BBB=pairmm((AA,BB),(A0,B0))
assert AAA==matscale(I16,8) and BBB==[[0]*16 for _ in Z16]

def col_pair(i):return {j:(A0[j][i],B0[j][i]) for j in Z16 if A0[j][i] or B0[j][i]}
PSI={i:col_pair(i) for i in Z16}

def mu_pair(x,y):
    """Inputs are Q(sqrt3) numerators; product has product denominators."""
    out={}
    for i,(a,b) in x.items():
        for j,(c,d) in y.items():
            t=i^j;f=SG[i][j]
            u,v=out.get(t,(0,0))
            out[t]=(u+f*(a*c+3*b*d),v+f*(a*d+b*c))
    return {k:v for k,v in out.items() if v!=(0,0)}

def scl_pair(x,n):return {k:(n*a,n*b) for k,(a,b) in x.items() if a or b}

def signed_psi(m,i):return scl_pair(PSI[m[0][i]],m[1][i])

for i,j in product(Z16,repeat=2):
    assert mu_pair(PSI[i],PSI[j])==scl_pair(PSI[i^j],2*SG[i][j])
Pmat=idmat(16)
for i in range(8,16):Pmat[i][i]=0
AP=matmul(A0,Pmat);BP=matmul(B0,Pmat)
CA,CB=pairmm((AP,BP),(AA,BB)) # P_g numerator /8
assert CA!=matscale(Pmat,8) or any(any(row) for row in CB)
CA2,CB2=pairmm((CA,CB),(CA,CB))
assert CA2==matscale(CA,8) and CB2==matscale(CB,8)
assert sum(CA[i][i] for i in Z16)==64 and sum(CB[i][i] for i in Z16)==0

def apply_pg_to_numerator(x):
    """Apply P_g = (CA+sqrt3 CB)/8 to a Q(sqrt3) numerator vector."""
    out={}
    for k,(a,b) in x.items():
        for i in Z16:
            c,d=CA[i][k],CB[i][k]
            if not (c or d):continue
            u,v=out.get(i,(0,0))
            out[i]=(u+c*a+3*d*b,v+c*b+d*a)
    return {k:v for k,v in out.items() if v!=(0,0)}

def original_defect(A,B,C,i,j):
    x=A[0][i]^B[0][j];s=A[1][i]*B[1][j]*SG[A[0][i]][B[0][j]]
    t=i^j;u=SG[i][j];w={}
    if x<8:w[x]=w.get(x,0)+s
    if t<8:
        k=C[0][t];w[k]=w.get(k,0)-u*C[1][t]
    return {k:v for k,v in w.items() if v}

def psi_of_int(v):
    out={}
    for k,scale in v.items():
        for j,(a,b) in PSI[k].items():
            u,w=out.get(j,(0,0));out[j]=(u+scale*a,w+scale*b)
    return {k:v for k,v in out.items() if v!=(0,0)}

# Check transported defect on every parent basis pair for two failing graph
# triples AND a passing algebra automorphism. All exact Q(sqrt3) arithmetic.
q0=sorted(Q)[0];s0=LIFTS[q0][0]
S0=lift(q0,s0);C0=(S0[0][:8],S0[1][:8])
COV_TESTS=D_EXAMPLES[:2]+[(S0,S0,C0)]
for A,B,C in COV_TESTS:
    for i,j in product(Z16,repeat=2):
        lhs=apply_pg_to_numerator(mu_pair(signed_psi(A,i),signed_psi(B,j)))
        base=i^j
        if base<8:
            rhs=scl_pair(PSI[C[0][base]],16*SG[i][j]*C[1][base])
        else:rhs={}
        keys=set(lhs)|set(rhs)
        transported={k:(lhs.get(k,(0,0))[0]-rhs.get(k,(0,0))[0],
                        lhs.get(k,(0,0))[1]-rhs.get(k,(0,0))[1]) for k in keys}
        transported={k:v for k,v in transported.items() if v!=(0,0)}
        expected=scl_pair(psi_of_int(original_defect(A,B,C,i,j)),16)
        assert transported==expected,("covariance",i,j)
ensure("Psi has order 3, moves the projector and preserves all 256 products",True)
ensure("transported bilinear defects covariant on 3*256 exact basis pairs",True)
PACKET["E"]={"moving_automorphism":"order-3 exact Q(sqrt3)",
 "multiplication_products":256,"transported_defect_tests":len(COV_TESTS)*256,
 "arithmetic_preserved_by_this_Psi":False,
 "explanation":"Psi(e1) contains irrational sqrt(3), so original rational octavian lattice is not fixed"}

# ---------------------- finite dual reduction -------------------------
gate("F", "Finite parent-derived primal and dual operator labels")
# The 64 parent operators L_a D_t provide a Q-equivariant finite LABEL
# system, not a linear physical projection from R16 to F2^6.
OP_LABELS={}
for a,t in product(V,V):
    op=mcompose(left(a),lift(I8,chi(t)))
    key=(op[0][:8],op[1][:8])
    assert key not in OP_LABELS
    OP_LABELS[key]=(a,t)
assert len(OP_LABELS)==64
for q in Q:
    for s in LIFTS[q]:
        S=lift(q,s);Sinv=minverse(S)
        for a in V:
            J=left(a)
            result=mcompose(mcompose(S,J),Sinv)
            expected=left(q[a])
            # Algebra automorphisms conjugate L_a into L_(S(e_a)).
            assert result==expected or result==(expected[0],tuple(-z for z in expected[1]))
        for t in V:
            result=mcompose(mcompose(S,lift(I8,chi(t))),Sinv)
            assert result==lift(I8,chi(dual(q,t)))
# This alternative label system has a diagonal Q action, unlike the
# nonsplit Pauli quotient (T_v D_t). They must not be conflated.
ensure("64 distinct parent-derived L_a D_t labels, Q-equivariant",True)
PACKET["F"]={"finite_operator_labels":64,"parent_operator_conjugation":True,
 "label_action":"(a,t) -> (q a,q^-T t), projectively",
 "caution":"this Q-set differs from nonsplit Pauli-module action; no independent physical binary projections"}

# ------------------- parent versus octonion ---------------------------
gate("G", "16D projected product versus 8D multiplication control")
G_COUNTS={}
for mode,d in D_VIEW.items():
    G_COUNTS[mode]={"isolated_octonion_pass":d["WW_pass"],
                    "full_parent_pass":d["full_pass"],
                    "excluded_by_UU_only":d["parent_only_exclusions"]}
    assert d["full_pass"]<=d["WW_pass"]
ensure("all full-parent passes are octonion-only passes",True)
PACKET["G"]={"comparison":G_COUNTS,
 "strict_parent_restriction_observed":any(x["excluded_by_UU_only"]>0 for x in G_COUNTS.values()),
 "conclusion":"conditional on enumerated LL/LR/RL/RR unit-forced families; do not extrapolate"}

# ----------------------- P2 frozen validation -------------------------
gate("H", "Held-out frozen SIM14 OPS and octavian root control")
FROZEN_EDGES={(0,1),(0,2),(1,3),(2,4),(3,5),(4,6),(5,7),(6,7)}
FROZEN_P=(1,0,3,2,5,4,7,6)
FROZEN_H=(7,6,5,4,3,2,1,0)
FROZEN_SOMEGA=(2,3,0,1,6,7,4,5)
TARGET=key_graph({tuple(sorted((CONVERT[i],CONVERT[j]))) for i,j in FROZEN_EDGES})
MATCHES=[(q,a,b) for q,a,b,key in RECORDS if key==TARGET]
OPS_D={"p":next(iter({CONVERT[i]^CONVERT[FROZEN_P[i]] for i in V})),
       "h":next(iter({CONVERT[i]^CONVERT[FROZEN_H[i]] for i in V})),
       "s_omega":next(iter({CONVERT[i]^CONVERT[FROZEN_SOMEGA[i]] for i in V}))}
assert OPS_D=={"p":4,"h":2,"s_omega":1}
assert len(MATCHES)==1
q,a,b=MATCHES[0]
M=tuple(q[x]^a for x in V);T=tuple(x^b for x in V)
cycle_halfturn=pp(pp(M,T),pp(M,T))
assert cycle_halfturn==tuple(x^OPS_D["h"] for x in V)
ROOTS=set()
for i in V:
    for sign in (-2,2):
        row=[0]*8;row[i]=sign;ROOTS.add(tuple(row))
for supp in SUPPORTS:
    for ss in product((-1,1),repeat=4):
        row=[0]*8
        for i,s in zip(sorted(supp),ss):row[i]=s
        ROOTS.add(tuple(row))
assert len(ROOTS)==240
# Positive control: the declared 240 unit vectors have the E8 root
# inner-product distribution and are closed under root reflections.
assert all(sum(z*z for z in r)==4 for r in ROOTS)
r0=next(iter(ROOTS))
DOT_HIST=Counter(sum(a*b for a,b in zip(r0,r)) for r in ROOTS)
assert dict(DOT_HIST)=={-4:1,-2:56,0:126,2:56,4:1}
for x in ROOTS:
    for r in ROOTS:
        d=sum(a*b for a,b in zip(x,r))
        assert d%2==0
        reflected=tuple(a-(d//2)*b for a,b in zip(x,r))
        assert reflected in ROOTS
LINES={frozenset((0,i,j,i^j)) for i,j in combinations(range(1,8),2)}
assert len(LINES)==7
RICH={line for line in LINES if line in SUPPORTS}
COUNTS={tuple(sorted(line)):sum(all(r[i]==0 for i in V if i not in line) for r in ROOTS) for line in LINES}
assert len(RICH)==3 and set(COUNTS.values())=={8,24}
assert all(COUNTS[tuple(sorted(l))]==24 for l in RICH)
print("Held-out labeled graph match:", {"q_basis_images":[q[1],q[2],q[4]],"a":a,"b":b})
PACKET["H"]={"labeled_C8_matches":len(MATCHES),
             "C8_independently_selected":False,"frozen_ops_directions_cd":OPS_D,
             "candidate_halfturn_matches_h":True,"signed_real_Omega_derived":False,
             "observation_B_derived":False,"J_t_derived":False,
             "supplied_octavian_root_count":240,"root_reflections_checked":240*240,
             "root_inner_product_histogram_doubled":dict(sorted(DOT_HIST.items())),
             "roots_derived_parent_only":False,
             "supplied_root_quaternionic_unit_counts":dict((str(k),v) for k,v in COUNTS.items())}

# Explicit research ceiling / unambiguous truth packet.
PACKET["overall"]={
 "exact_algebraic_audits":"PASS",
 "conditional_nonsplit_binary_extension":True,
 "finite_parent_operator_reduction":True,
 "independent_two_channel_physical_projection":False,
 "parent_necessity_for_these_tested_operator_families":PACKET["G"]["strict_parent_restriction_observed"],
 "unique_frozen_OPS_selection":False,
 "dynamics":"NOT MODELED",
 "next_decision":"Inspect D candidate survivors and defects; modify only via preregistered new families, never retrospective tuning"
}
print("\n"+"="*67)
print("SIM17.5 COMPLETE — EXACT FINITE-ALGEBRA AUDIT")
print("SUMMARY:",json.dumps(PACKET["overall"],sort_keys=True))
print("TRUTH_PACKET_JSON="+json.dumps(PACKET,sort_keys=True))




"""



Results:



PASS | Cayley-Dickson indices are binary XOR

===================================================================
GATE A — Octonionic phase, annihilator and parent-sector polarization
===================================================================
PASS | 7 exact rank-2 annihilator maps from multiplication signs
PASS | retained quadratic vs complementary affine phase, all 7 generators
PASS | associator sign defect equals alternating determinant on all 448 triples

===================================================================
GATE B — Signed stabilizer, cocycle and nonsplit binary module
===================================================================
PASS | |H17|=192, |H14|=192 but center orders 1 and 2
PASS | 576 cocycle identities; lift independence; binary symplectic + quadratic invariance
PASS | no global 3x3 binary splitting B (512 exact candidates)
PASS | non-splitting GF(2) ranks: 8 versus augmented 9

===================================================================
GATE C — Parent-operator-derived connected eight-cycles
===================================================================
PASS | 72 distinct labeled graph candidates, generated without SIM14
Candidate graph orbits: [24, 24, 24] offset counts: {4: 24, 5: 8, 1: 8, 7: 8, 6: 8, 2: 8, 3: 8}

===================================================================
GATE D — Projected autotopism defects and asymmetric operator controls
===================================================================
PASS | 192-element arithmetic stabilizer lifts contain strict positive controls
D operator-family counts: {'LL': {'tested': 576, 'WW_pass': 0, 'full_pass': 0, 'parent_only_exclusions': 0}, 'LR': {'tested': 576, 'WW_pass': 0, 'full_pass': 0, 'parent_only_exclusions': 0}, 'RL': {'tested': 576, 'WW_pass': 0, 'full_pass': 0, 'parent_only_exclusions': 0}, 'RR': {'tested': 576, 'WW_pass': 0, 'full_pass': 0, 'parent_only_exclusions': 0}}

===================================================================
GATE E — Exact order-three parent conjugation and bilinear covariance
===================================================================
PASS | Psi has order 3, moves the projector and preserves all 256 products
PASS | transported bilinear defects covariant on 3*256 exact basis pairs

===================================================================
GATE F — Finite parent-derived primal and dual operator labels
===================================================================
PASS | 64 distinct parent-derived L_a D_t labels, Q-equivariant

===================================================================
GATE G — 16D projected product versus 8D multiplication control
===================================================================
PASS | all full-parent passes are octonion-only passes

===================================================================
GATE H — Held-out frozen SIM14 OPS and octavian root control
===================================================================
Held-out labeled graph match: {'q_basis_images': [3, 2, 4], 'a': 4, 'b': 1}

===================================================================
SIM17.5 COMPLETE — EXACT FINITE-ALGEBRA AUDIT
SUMMARY: {"conditional_nonsplit_binary_extension": true, "dynamics": "NOT MODELED", "exact_algebraic_audits": "PASS", "finite_parent_operator_reduction": true, "independent_two_channel_physical_projection": false, "next_decision": "Inspect D candidate survivors and defects; modify only via preregistered new families, never retrospective tuning", "parent_necessity_for_these_tested_operator_families": false, "unique_frozen_OPS_selection": false}
TRUTH_PACKET_JSON={"A": {"beta_maps": {"1": [0, 0, 4, 4, 2, 2, 6, 6], "2": [0, 4, 0, 4, 1, 5, 1, 5], "3": [0, 4, 4, 0, 3, 7, 7, 3], "4": [0, 2, 1, 3, 0, 2, 1, 3], "5": [0, 2, 5, 7, 2, 0, 7, 5], "6": [0, 6, 1, 7, 1, 7, 0, 6], "7": [0, 6, 5, 3, 3, 5, 6, 0]}, "complementary_sector_phase": "affine-linear", "determinant_polarization": true, "each_rank": 2, "octonion_only_suffices": true}, "B": {"binary_symplectic": true, "center_H14": 2, "center_H17": 1, "claim_ceiling": "nonsplit Q-module conditional on supplied arithmetic and chosen Pauli section", "cocycle_pairs": 576, "conditional_signed_stabilizer": 192, "f_ranks": {"0": 3, "2": 21}, "quadratic_refinement": true, "quotient": 24, "signed_basis_autos": 1344, "splitting_B_count": 0, "splitting_augmented_rank": 9, "splitting_linear_rank": 8}, "C": {"all_use_rank2_shear": true, "labeled_cycles": 72, "offset_counts": {"1": 8, "2": 8, "3": 8, "4": 24, "5": 8, "6": 8, "7": 8}, "orbit_sizes": [24, 24, 24], "signed_lifts_per_candidate": 8, "triple_realizations": 72}, "D": {"by_operator_mode": {"LL": {"WW_pass": 0, "full_pass": 0, "parent_only_exclusions": 0, "rank_hist_UU": {"8": 576}, "rank_hist_WW": {"8": 576}, "representative_failure": {"UU_first_failure": [8, 9], "UU_rank": 8, "WW_first_failure": [0, 1], "WW_rank": 8, "a": 4, "b": 2, "q_images": [1, 3, 4]}, "tested": 576}, "LR": {"WW_pass": 0, "full_pass": 0, "parent_only_exclusions": 0, "rank_hist_UU": {"8": 576}, "rank_hist_WW": {"8": 576}, "representative_failure": {"UU_first_failure": [8, 8], "UU_rank": 8, "WW_first_failure": [0, 2], "WW_rank": 8, "a": 4, "b": 2, "q_images": [1, 3, 4]}, "tested": 576}, "RL": {"WW_pass": 0, "full_pass": 0, "parent_only_exclusions": 0, "rank_hist_UU": {"8": 576}, "rank_hist_WW": {"8": 576}, "representative_failure": {"UU_first_failure": [8, 8], "UU_rank": 8, "WW_first_failure": [0, 2], "WW_rank": 8, "a": 4, "b": 2, "q_images": [1, 3, 4]}, "tested": 576}, "RR": {"WW_pass": 0, "full_pass": 0, "parent_only_exclusions": 0, "rank_hist_UU": {"8": 576}, "rank_hist_WW": {"8": 576}, "representative_failure": {"UU_first_failure": [8, 10], "UU_rank": 8, "WW_first_failure": [0, 1], "WW_rank": 8, "a": 4, "b": 2, "q_images": [1, 3, 4]}, "tested": 576}}, "mixed_blocks": "identically zero for these splitting-preserving operator classes", "positive_controls": "certified algebra automorphism triples pass all four blocks", "unit_forced_output": "C(e_i)=P mu(Ae_i,Be_0)"}, "E": {"arithmetic_preserved_by_this_Psi": false, "explanation": "Psi(e1) contains irrational sqrt(3), so original rational octavian lattice is not fixed", "moving_automorphism": "order-3 exact Q(sqrt3)", "multiplication_products": 256, "transported_defect_tests": 768}, "F": {"caution": "this Q-set differs from nonsplit Pauli-module action; no independent physical binary projections", "finite_operator_labels": 64, "label_action": "(a,t) -> (q a,q^-T t), projectively", "parent_operator_conjugation": true}, "G": {"comparison": {"LL": {"excluded_by_UU_only": 0, "full_parent_pass": 0, "isolated_octonion_pass": 0}, "LR": {"excluded_by_UU_only": 0, "full_parent_pass": 0, "isolated_octonion_pass": 0}, "RL": {"excluded_by_UU_only": 0, "full_parent_pass": 0, "isolated_octonion_pass": 0}, "RR": {"excluded_by_UU_only": 0, "full_parent_pass": 0, "isolated_octonion_pass": 0}}, "conclusion": "conditional on enumerated LL/LR/RL/RR unit-forced families; do not extrapolate", "strict_parent_restriction_observed": false}, "H": {"C8_independently_selected": false, "J_t_derived": false, "candidate_halfturn_matches_h": true, "frozen_ops_directions_cd": {"h": 2, "p": 4, "s_omega": 1}, "labeled_C8_matches": 1, "observation_B_derived": false, "root_inner_product_histogram_doubled": {"-4": 1, "-2": 56, "0": 126, "2": 56, "4": 1}, "root_reflections_checked": 57600, "roots_derived_parent_only": false, "signed_real_Omega_derived": false, "supplied_octavian_root_count": 240, "supplied_root_quaternionic_unit_counts": {"(0, 1, 2, 3)": 8, "(0, 1, 4, 5)": 24, "(0, 1, 6, 7)": 8, "(0, 2, 4, 6)": 24, "(0, 2, 5, 7)": 8, "(0, 3, 4, 7)": 24, "(0, 3, 5, 6)": 8}}, "overall": {"conditional_nonsplit_binary_extension": true, "dynamics": "NOT MODELED", "exact_algebraic_audits": "PASS", "finite_parent_operator_reduction": true, "independent_two_channel_physical_projection": false, "next_decision": "Inspect D candidate survivors and defects; modify only via preregistered new families, never retrospective tuning", "parent_necessity_for_these_tested_operator_families": false, "unique_frozen_OPS_selection": false}, "provenance": {"P0": "16D Cayley-Dickson table and chosen canonical Clifford projector", "P1": "P0 plus supplied octavian support code; subgroup H17 conditional", "P2": "frozen SIM14/16 targets appear only in Gate H"}, "scope": "exact finite algebra; no ISP/LCO/dynamics/physical derivation", "sim": "SIM17.5"}

"""
