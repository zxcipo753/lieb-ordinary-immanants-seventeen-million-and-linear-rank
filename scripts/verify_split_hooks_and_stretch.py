#!/usr/bin/env python3
import cmath
import itertools as it
import math
import random
from fractions import Fraction as F
from functools import lru_cache

def check(ok, msg):
    if not ok:
        raise RuntimeError(msg)

prod = math.prod
cb = math.comb
fac = math.factorial

def up(a, i):
    return prod(a+j for j in range(i))

def dn(a, i):
    return prod(a-j for j in range(i))

def U(q, b, r, i):
    return F(up(r,i)*dn(q+b-2,i), dn(q,i)*dn(2*q+r+b-2,i))

def parts(n, cap=None):
    if not n:
        yield ()
        return
    for a in range(min(n, n if cap is None else cap), 0, -1):
        for p in parts(n-a, a):
            yield (a,)+p

def subs_in_box(r,b):
    for g in it.combinations_with_replacement(range(b+1),r):
        yield tuple(x for x in reversed(g) if x)

def spectral():
    check(2**12*7**14 < 9**9*5**10, "stretch certificate")
    check(F(2**8)*F(9,4)**9*F(1,4)/F(5,4)**10 *
          F(7,2)**14/F(9,2)**18 == F(2**12*7**14, 9**9*5**10),
          "integral evaluation")
    check(U(8,8,6,8)==F(cb(13,8)*cb(14,8),cb(28,8))>1, "obstruction")
    check(U(4,4,3,4)==F(225,715) and
          F(cb(6,4)*cb(7,4),cb(4,4)*cb(10,4))==F(5,2), "ratio convention")
    for r in range(1,5):
        for b in range(1,6):
            for q in range(max(b,r+1),max(b,r+1)+3):
                best = F(1)
                for g in subs_in_box(r,b):
                    # Interlacing row lengths left after removal.
                    choices = [range((g+(0,))[j+1], x+1) for j,x in enumerate(g)]
                    for a in it.product(*choices):
                        c = [v-j for j,x in enumerate(g) for v in range(a[j],x)]
                        i = len(c)
                        def lam(z):
                            return F(prod(z+2*q-1+s for s in c),up(z,i))
                        rat = lam(-q)/lam(r)
                        check(abs(rat)<=U(q,b,r,i), "content bound")
                        best = max(best,rat)
                check(best==max(1,U(q,b,r,b//2*2)), "exact endpoint")
                if b>=2:
                    for i in range(b):
                        a = F(r+i,2*q+r+b-2-i)*(1+F(b-2,q-i))
                        check(U(q,b,r,i+1)==a*U(q,b,r,i), "factor")
    for b in range(2,101):
        q=(5*b+3)//4
        check(U(q,b,b,b)<1, "finite stretch")
    # Order-three boundary polynomials (enough distinct points for degree).
    for x in range(-3,5):
        check(4*x**3-(3*x-1)**2==(1-x)**2*(4*x-1), "n=3 discriminant")
        check(-2*(4*x-1)*(5*x-1)+4*(1-x)*(5*x-1)-10*(1-x)*(4*x-1)
              ==4*(-5*x*x-2*x+1), "n=3 derivative")
    check(5*F(2,7)**2+2*F(2,7)-1<0<5*F(3,10)**2+2*F(3,10)-1,
          "sharp root isolation")
    for k in range(2,101):
        check(F((2*k+1)*(k+1)**k,4*(k+1)*(k//2+1)*k**k)<F(3,4),
              "hook coefficient")

def par(seq):
    return (-1)**sum(a>b for i,a in enumerate(seq) for b in seq[i+1:])

def cycles(pi):
    seen=set()
    ans=[]
    for i in range(len(pi)):
        if i not in seen:
            x=i
            s=[]
            while x not in seen:
                s.append(x)
                seen.add(x)
                x=pi[x]
            ans.append(tuple(s))
    return ans

def typ(pi):
    return tuple(sorted(map(len,cycles(pi)),reverse=True))

@lru_cache(None)
def chi(sh, ty):
    # Alternant coefficient recursion: remove one power sum.
    if not ty:
        return int(not sh)
    h=len(sh)
    a=[x+h-1-j for j,x in enumerate(sh)]
    ans=0
    for j in range(h):
        b=a[:]
        b[j]-=ty[0]
        if b[j]<0 or len(set(b))!=h:
            continue
        sign=(-1)**sum(u<v for i,u in enumerate(b) for v in b[i+1:])
        b.sort(reverse=True)
        nu=tuple(v-h+1+i for i,v in enumerate(b) if v-h+1+i)
        ans+=sign*chi(nu,ty[1:])
    return ans

def dim(sh):
    return chi(sh,(1,)*sum(sh))

def cells(nu,be):
    return [j-i for i,x in enumerate(nu)
            for j in range(be[i] if i<len(be) else 0,x)]

def horiz(nu,be):
    if len(nu)<len(be):
        return False
    return all(x>=(be[i] if i<len(be) else 0)>=(nu+(0,))[i+1]
               for i,x in enumerate(nu))

def jm():
    # Trace of each swapped block sandwich independently in every irrep.
    for n in range(2,7):
        for q in range(1,n):
            t=n-q
            amax=min(t,q)
            sw=[]
            for j in range(amax+1):
                s=list(range(n))
                for i in range(j):
                    s[i],s[t+i]=s[t+i],s[i]
                sw.append(s)
            for be in parts(t):
                accum=[{} for j in sw]
                for p in it.permutations(range(t)):
                    v=chi(be,typ(p))
                    for u in it.permutations(range(t,n)):
                        perm=p+u
                        for j,s in enumerate(sw):
                            ct=typ(tuple(perm[i] for i in s))
                            accum[j][ct]=accum[j].get(ct,0)+v
                for nu in parts(n):
                    tr=[sum(v*chi(nu,c) for c,v in tab.items()) for tab in accum]
                    ok=horiz(nu,be)
                    check(tr[0]==fac(t)*fac(q)*int(ok),"Pieri trace")
                    for z in (-q,len(be),3):
                        val=sum(F(cb(t,j)*dn(q,j),up(z,j))*v for j,v in enumerate(tr))
                        goal=(tr[0]*F(prod(z+c for c in cells(nu,be)), up(z,q))
                              if ok else 0)
                        check(val==goal,"JM endpoint")
                        if ok and z==-q and q>=be[0]:
                            check(bool(val)==(nu==(q,)+be),"isolator")
                        if ok and z>0 and z==len(be):
                            check(val>=0 and bool(val)==(len(nu)<=z),"height exit")

# Exact Gaussian numbers. Coordinates stay integers or Fractions.
class G:
    __slots__=('real','imag')
    def __init__(self,a=0,b=0):
        self.real=a
        self.imag=b
    def __add__(self,o):
        if isinstance(o,G):
            return G(self.real+o.real,self.imag+o.imag)
        return G(self.real+o,self.imag)
    __radd__=__add__
    def __neg__(self):
        return G(-self.real,-self.imag)
    def __sub__(self,o):
        return self+(-o)
    def __rsub__(self,o):
        return o+(-self)
    def __mul__(self,o):
        if isinstance(o,G):
            return G(self.real*o.real-self.imag*o.imag,
                     self.real*o.imag+self.imag*o.real)
        return G(self.real*o,self.imag*o)
    __rmul__=__mul__
    def conjugate(self):
        return G(self.real,-self.imag)

def norm(x):
    return x.real*x.real+x.imag*x.imag

def inner(x,y):
    return sum(a.conjugate()*b for a,b in zip(x,y))

def gram(v):
    return [[inner(a,b) for b in v] for a in v]

def shifted(A,t):
    return [[x+(t if i==j else 0) for j,x in enumerate(row)]
            for i,row in enumerate(A)]

def sub(A,i,j):
    return [[A[a][b] for b in j] for a in i]

def pm(M,det=False):
    n=len(M)
    tab=[0]*(1<<n)
    tab[0]=1
    for s in range(1,1<<n):
        i=s.bit_count()-1
        bits=s
        v=0
        while bits:
            low=bits & -bits
            j=low.bit_length()-1
            a=tab[s-low]*M[i][j]
            v=v-a if det and ((s>>(j+1)).bit_count()%2) else v+a
            bits-=low
        tab[s]=v
    return tab[-1]

@lru_cache(None)
def inds(n):
    k=n//2
    res=[]
    for L in it.combinations(range(n),k):
        R=tuple(j for j in range(n) if j not in L)
        res.append((L,R,par(R+L)))
    return res

def wedge_trace(pi):
    ans=0
    for L,R,e in inds(len(pi)):
        js=tuple(pi[i] for i in L)
        if any(i in L for i in js):
            continue
        s=next(i for i in R if i not in js)
        ans+=e*(-1)**R.index(s)*par(js)
    return ans

def hook_char(ty,k):
    # [t^k] of prod(1-(-t)^j)/(1+t)
    a=[1]+[0]*k
    for j in ty:
        for i in range(k,j-1,-1):
            a[i]-=(-1)**j*a[i-j]
    return sum((-1)**(k-i)*v for i,v in enumerate(a))

@lru_cache(None)
def perms(n):
    odd=n%2 and n>=3
    if odd:
        unit=wedge_trace(tuple(list(range(1,n))+[0]))
        check(abs(unit)==n,"base cycle split trace")
    res=[]
    for pi in it.permutations(range(n)):
        cs=cycles(pi)
        ct=tuple(sorted(map(len,cs),reverse=True))
        T=(unit*par(cs[0]) if odd and len(cs)==1 else 0)
        if odd:
            check(T==wedge_trace(pi),"signed class vs Hodge trace")
        res.append((pi,ct,T))
    for sh in parts(n):
        check(sum(chi(sh,ct)**2 for _,ct,_ in res)==fac(n),"character norm")
        if len(sh)>1 and all(j==1 for j in sh[1:]):
            k=len(sh)-1
            check(dim(sh)==cb(n-1,k),"hook dim")
            for ct in set(c for _,c,_ in res):
                check(chi(sh,ct)==hook_char(ct,k),"hook char")
    return res

def trial(A,exact):
    n=len(A)
    ix=tuple(range(n))
    diag=[A[j][j].real for j in ix]
    dd=prod(diag)
    pA=pm(A).real
    # A separate absolute scale for tests involving signed sums.
    base=max(1,abs(pA),abs(dd))
    def same(a,b,msg,scale=1):
        d=a-b
        if exact:
            check(d.real==0 and d.imag==0,msg)
        else:
            check(abs(d)<=2e-8*max(base*scale,abs(a),abs(b),1),msg)
    def le(a,b,msg,scale=1):
        if exact:
            check(a<=b,msg)
        else:
            check(a<=b+2e-8*max(base*scale,abs(a),abs(b),1),msg)

    g={}
    split=0
    for pi,ct,T in perms(n):
        x=prod(A[i][j] for i,j in enumerate(pi))
        g[ct]=g.get(ct,0)+x
        if T:
            split+=T*x
    same(sum(g.values()),pA,"permutation vs subset permanent")
    ims={}
    for sh in parts(n):
        raw=sum(v*chi(sh,c) for c,v in g.items())
        same(raw.imag,0,"real immanant",dim(sh))
        ims[sh]=raw.real*F(1,dim(sh))
    for sh,val in ims.items():
        if len(sh)==1:
            continue
        q=sh[0]
        be=sh[1:]
        b=be[0]
        r=len(be)
        if q<r+1 or U(q,b,r,b//2*2)>1:
            continue
        mix=0
        tot=0
        for nu,y in ims.items():
            if horiz(nu,be):
                w=F(dim(nu)*prod(r+c for c in cells(nu,be)),
                    cb(n,q)*dim(be)*up(r,q))
                check(w>=0 and (not w or len(nu)<=r),"weight support")
                mix+=w*y
                tot+=w
        check(tot==1,"probability normalization")
        le(val,mix,"ordinary exit on Gram")
        le(mix,pA,"ordinary endpoint dominance")
    if n%2==0 or n<3:
        return
    k=n//2
    m=k+1
    f=cb(n-1,k)
    ik=ims[(m,)+(1,)*k]
    if k==1:
        z=A[0][1]*A[1][2]*A[2][0]
        s0=sum(diag[3-i-j]*norm(A[i][j]) for i,j in it.combinations(ix,2))
        same(pA-ik,s0+3*z.real,"n=3 gap")
        same(norm(split),n*f*f*3*z.imag**2,"n=3 delta",base*n*f*f)
    ds=0
    bs=0
    cs=0
    xs=0
    ys=0
    form=0
    for L,R,e in inds(n):
        H=sub(A,R,R)
        M=sub(A,L,R)
        p=[]
        d=[]
        for j in range(m):
            V=[row[:j]+row[j+1:] for row in M]
            p.append(pm(V))
            d.append((-1)**j*pm(V,True))
        def quad(x,y):
            return sum(x[i].conjugate()*H[i][j]*y[j]
                       for i in range(m) for j in range(m))
        B=quad(d,d)
        C=quad(p,p)
        a=quad(p,d)
        form+=e*a
        same(B.imag,0,"real fermionic cut")
        same(C.imag,0,"real permanent cut")
        B=B.real
        C=C.real
        bs+=B
        cs+=C
        le(norm(a),B*C,"cut CS",base)
        Al=sub(A,L,L)
        pl=pm(Al).real
        pr=pm(H).real
        dl=pm(Al,True).real
        ds+=dl*pr
        xs+=(pl-dl)*pr
        ys+=pA-pl*pr
        le(C,pA-pl*pr,"top cut")
        if L==tuple(range(k)):
            bord=([H[j]+[M[i][j].conjugate() for i in range(k)] for j in range(m)]
                  +[row+[0]*k for row in M])
            same(B,(-1)**k*pm(bord,True),"bordered det identity")
            # Group the literal permanent sum by its number of cross slots.
            cuts=[0]*(k+1)
            for pi,ct,T in perms(n):
                jj=sum(pi[i] in R for i in L)
                cuts[jj]+=prod(A[i][j] for i,j in enumerate(pi))
            same(cuts[-1],C,"literal top cut")
            same(cuts[0],pl*pr,"literal bottom cut")
            for v in cuts:
                same(v.imag,0,"real cross count")
                le(0,v.real,"nonnegative cut")
        if dd:
            # dd * sum of normalized cross squared entries (no division).
            cross=sum(norm(A[i][j])*prod(diag[t] for t in ix if t!=i and t!=j)
                      for i in L for j in R)
            le(B,F(m**k,k**(k+1))*cross,"adjugate estimate")
    same(form,split,"signed deleted-minor identity",cb(n,k)*n)
    N=cb(n,k)
    iprev=ims[(m+1,)+(1,)*(k-1)]
    same(n*ds,N*(m*ik+k*iprev),"mean hook identity",N*n)
    le(N*ik,ds,"mean hook ordering",N)
    same(xs+ys,N*pA-ds,"budget decomposition",N)
    if k>=2:
        le(bs,F(m**(k+1),k**k*(k//2+1))*xs,"matching budget",N)
        le(cs,ys,"cut budget",N)
        gap=pA-F(1,N)*ds
        le(norm(split),F(n*n*f*f*m**k,4*m*(k//2+1)*k**k)*gap**2,
           "quantitative split theorem",base*n*f*f)
    le(norm(split),n*f*f*(pA-ik)**2,"split dominance squared",base*n*f*f)
    le(ik,pA,"nonnegative ordinary deficit")

def tests():
    rng=random.Random(1465301)
    # perms() stores only permutations through order seven.
    for n in (3,4,5,6,7):
        for rank in sorted(set((1,2,3,n-1))):
            v=[[G(rng.randrange(-2,3),rng.randrange(-2,3)) for _ in range(rank)]
               for _ in range(n)]
            A=gram(v)
            trial(A,True)
            if rank==2:
                trial(shifted(A,1),True)
        # Exact circulant Gram, plus a zero-row test.
        row=[G(rng.randrange(-2,3),rng.randrange(-2,3)) for _ in range(n)]
        trial(gram([row[j:]+row[:j] for j in range(n)]),True)
        trial(gram([[G(int(i!=0))] for i in range(n)]),True)
        trial([[G(int(i==j)) for j in range(n)] for i in range(n)],True)
        for rank in sorted(set((1,2,3,n-1,n))):
            v=[[complex(rng.gauss(0,1),rng.gauss(0,1)) for _ in range(rank)]
               for _ in range(n)]
            v=[[z/math.sqrt(inner(a,a).real) for z in a] for a in v]
            A=gram(v)
            trial(A,False)
            trial(shifted(A,1e-9),False)
        for r in (1,2,n-1,n):
            spec=[(0.2+rng.random()) if j<r else 0. for j in range(n)]
            rng.shuffle(spec)
            A=[[sum(v*cmath.exp(2j*math.pi*(j-i)*a/n) for a,v in enumerate(spec))
                /sum(spec) for j in range(n)] for i in range(n)]
            trial(A,False)
            trial(shifted(A,1e-7),False)
    # Rank-one phases, and the complex n=3 determinant boundary.
    w=cmath.exp(2j*math.pi/3)
    trial(gram([[1],[w],[w*w]]),False)
    xs=(math.sqrt(6)-1)/5
    cs=(3*xs-1)/(2*xs**1.5)
    for phi in (-2*math.pi/9,math.acos(cs)/3,math.pi/3,0.17):
        r=-0.5/min(math.cos(phi+2*j*math.pi/3) for j in range(3))
        for mult in (1.,1.-1e-10,0.01):
            z=r*mult*cmath.exp(1j*phi)
            trial([[1,z,z.conjugate()],[z.conjugate(),1,z],[z,z.conjugate(),1]],
                  False)
    gap=3*xs+3*xs**1.5*cs
    ratio=math.sqrt(3)*xs**1.5*math.sqrt(1-cs**2)/gap
    check(abs(ratio-(1-xs)*math.sqrt(4*xs-1)/(math.sqrt(3)*(5*xs-1)))<1e-12,
          "sharp circulant")
    print("all checks passed")

if __name__=="__main__":
    spectral()
    jm()
    tests()
