from fractions import Fraction as F
from math import factorial as fac, comb, isqrt, prod
from itertools import permutations, combinations
from functools import lru_cache
from collections import Counter

def ck(ok, what):
    if not ok:
        raise RuntimeError(str(what))

def fall(x, k):
    return prod(x-j for j in range(k))

def rise(x, k):
    return prod(x+j for j in range(k))

def hb(n):
    return sum((F(1,j) for j in range(1,n+1)), F(0))

# Enclosures for logs. First reduce to [1,2], then use the atanh series.
def ls(x):
    t = (x-1)/(x+1)
    k = 24
    v = 2*sum((t**(2*j+1)/(2*j+1) for j in range(k)), F(0))
    err = 2*t**(2*k+1)/((2*k+1)*(1-t*t))
    return v, v+err

@lru_cache(None)
def lint(x):
    x = F(x)
    ck(x > 0, 'log domain')
    u = 0
    while x < 1:
        x *= 2
        u -= 1
    while x > 2:
        x /= 2
        u += 1
    a,b = ls(x)
    c,d = ls(F(2))
    return a+min(u*c,u*d), b+max(u*c,u*d)

# Interval for sum of c*ln(x); allow a zero coefficient at x=0.
def logs(terms):
    lo = hi = F(0)
    for c,x in terms:
        if not c:
            continue
        a,b = lint(x)
        lo += min(c*a,c*b)
        hi += max(c*a,c*b)
    return lo,hi

def Gterms(s):
    a = F(1,4)
    return [(-(1-s),1-s), (-(a+s),a+s), (a,a),
            (3+a,3+a), (-(3+a-s),3+a-s), (-2,2), (2-s,2-s)]

def constants():
    ck(logs(Gterms(F(1)))[0] > F(-6,1000), 'G1')
    ck(logs(Gterms(F(499,500)))[0] > F(7,1000), 'G499')
    a,s = F(1,4), F(33,100)
    ck(logs([(-(1-s),1-s), (-(a+s),a+s), (a,a)])[0] > F(23,100),
       'reserve')
    H = F(42,1000)
    ck(logs([(1+H,1+H),(-H,H)])[1] < F(18,100), 'hook price')
    ck((F(26,5)*(F(6,1000)+lint(2)[1]/400)+F(1,2000))/F(499,500)
       < H, 'mean price')
    ck(1+lint(500)[1] < F(15,1000)*500, 'missing columns')
    ck(lint(F(151,100))[1] < F(1,2), 'marking ratio')
    ck(F(499,500)/(F(499,500)-F(1,3)) < F(151,100), 'single factor')
    ck(lint(400)[1]/400 < F(16,1000), 'sector count')
    ck(lint(401)[0] > F(48,10), 'small-q gain')
    ck(lint(2)[1] < F(18,1000)*400, 'half reserve')
    ck(hb(64) < lint(F(64*9,5))[0], 'harmonic upper bound')
    ck(lint(F(15,2))[0] > 2, 'exp(2)')
    x = F(14,9)
    ck((3*x-2)**4 < F(8,5)**2*x**7, 'hook maximum')
    for q in range(4,400):
        num = prod((q-j)*(13*q-8-4*j) for j in range(q))
        den = prod((q+4*j)*(2*q-2-j) for j in range(q))
        ck(num >= den, ('small-q raw',q))

def rank_boxes():
    # tabulate factorials used repeatedly by (11)
    facts = [1]
    for k in range(1,1801):
        facts.append(k*facts[-1])
    for s in range(14,22):
        cap = 4*(s-1)
        base = prod(facts[j] for j in range(s))
        for n in range(s*s,s*cap+1):
            ex = n-s*s
            den = 1
            for i in range(1,s+1):
                take = min(ex,cap-s)
                ex -= take
                den *= facts[s+take+s-i]
            L = facts[n]*base//den
            D = max(20,isqrt(n))
            ck(L**2*comb(n+D-1,n)*5**n >= (9*D)**n,
               ('rank core',s,n,D))
        for m in range(s,cap+1):
            n = s*m
            f = facts[n]*base//prod(facts[m+j] for j in range(s))
            ck(f*f*comb(n+m-1,n)*5**n >= (9*m)**n,
               ('rank rectangle',s,m))

@lru_cache(None)
def parts(n, cap=None):
    if n == 0:
        return ((),)
    if cap is None:
        cap = n
    return tuple((j,)+p for j in range(min(n,cap),0,-1)
                 for p in parts(n-j,j))

def col(p,j):
    return sum(a>=j for a in p)

@lru_cache(None)
def dim(p):
    return fac(sum(p))//prod(a-j+col(p,j)-i+1 for i,a in enumerate(p,1)
                             for j in range(1,a+1))

def horiz(p,h):
    return (len(h)<=len(p) and
            all(a >= (h[i] if i<len(h) else 0) >=
                (p[i+1] if i+1<len(p) else 0) for i,a in enumerate(p)))

def weight(p,k):
    t = sum(p)
    return F(comb(t,k)*sum(dim(h) for h in parts(t-k) if horiz(p,h)),
             dim(p))

def symbolic():
    for q in range(2,10):
        for t in range(1,10):
            for p in parts(t):
                b = p[0]
                if b>q or len(p)>=q:
                    continue
                U = prod(1+F(col(p,j)-1,b-j+1) for j in range(1,b+1))
                ck(weight(p,b)==U, ('hook',p))
                for i in range(1,b+1):
                    ck(weight(p,i)<=comb(b,i)*U, ('W',p,i))
                    for h in parts(t-i):
                        if not horiz(p,h):
                            continue
                        cs = [j-col(p,j) for j in range(1,b+1)
                              if col(p,j)>col(h,j)]
                        ck(len(cs)==i,'strip')
                        # Numerator polynomial in the basis (z+k)^(over i-k).
                        coef = {}
                        def pol(z):
                            return prod(z+2*q-1+c for c in cs)
                        for k in range(i,-1,-1):
                            z = 1-k
                            coef[k] = F(pol(z)-sum(coef[m]*rise(z+m,i-m)
                                                  for m in range(k+1,i+1)),
                                        fac(i-k))
                            ck(coef[k]>=0,'positive transpose moment')
                        ck(coef[0]==1 and coef[i]==prod(2*q-i+c for c in cs),
                           'last pole')
                        ck(F(coef[i],fall(q,i)) >= abs(F(pol(-q),rise(-q,i))),
                           'sector cover')
                        for z in [F(-q), F(2,3), F(len(p))]:
                            ck(F(pol(z),rise(z,i)) ==
                               sum(F(coef[k],rise(z,k)) for k in coef),
                               'sector expansion')
                        for r in {len(p),q-1}:
                            L = abs(F(pol(r)*rise(-q,i),rise(r,i)*pol(-q)))
                            L0 = F(fall(q,i),rise(r,i))*prod(
                                F(3*q+r-2-j,2*q-2-j) for j in range(i))
                            ck(L>=L0, 'content order')
                            if q>=4*r:
                                ck(L>=1,'small width comparison')

# Gaussian integer arithmetic
one = (1,0)
def mul(a,b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]

def gram(rows):
    return [[(sum(a*c+b*d for (a,b),(c,d) in zip(x,y)),
              sum(a*d-b*c for (a,b),(c,d) in zip(x,y)))
             for y in rows] for x in rows]

def term(A,s):
    v = one
    for i,j in enumerate(s):
        v = mul(v,A[i][j])
    return v

def cycles(s):
    seen = set()
    out = []
    for i in range(len(s)):
        if i not in seen:
            k = 0
            while i not in seen:
                seen.add(i)
                k += 1
                i = s[i]
            out.append(k)
    return tuple(sorted(out))

def parity(p):
    return (-1)**sum(v>w for i,v in enumerate(p) for w in p[i+1:])

@lru_cache(None)
def chi(p,cy):
    # coefficient of x^(p+staircase) in Delta * power sums
    h = len(p)
    target = tuple(v+h-i-1 for i,v in enumerate(p))
    dd = Counter()
    for perm in permutations(range(h)):
        dd[tuple(h-1-j for j in perm)] += parity(perm)
    for k in cy:
        ee = Counter()
        for a,c in dd.items():
            for j in range(h):
                if a[j]+k <= target[j]:
                    u = a[:j]+(a[j]+k,)+a[j+1:]
                    ee[u] += c
        dd = ee
    return dd[target]

def imm(A,p):
    a = b = 0
    for s in permutations(range(len(A))):
        c = chi(p,cycles(s))
        if c:
            u,v = term(A,s)
            a += c*u
            b += c*v
    ck(b==0, 'nonreal immanant')
    return F(a,dim(p))

def principal(A,S):
    return [[A[i][j] for j in S] for i in S]

def det(A):
    u = v = 0
    for s in permutations(range(len(A))):
        a,b = term(A,s)
        u += parity(s)*a
        v += parity(s)*b
    ck(v==0, 'nonreal determinant')
    return u

def inputs(n,D,tag):
    # first D rows unit triangular => certified rank D, including D=n
    rows = []
    for i in range(n):
        row = []
        for j in range(D):
            if i==j:
                z = one
            elif i<j:
                z = (0,0)
            else:
                z = ((2*i+j+tag+i*j)%3-1,(i+2*j+tag*i+1)%5-2)
            row.append(z)
        if not any(x!=(0,0) for x in row):
            row[0] = one
        rows.append(row)
    return gram(rows)

def matrix_checks():
    for n in (4,5,6):
        for D in sorted({1,2,3,n}):
            A = inputs(n,D,1)
            per = imm(A,(n,))
            diag = prod(A[i][i][0] for i in range(n))
            ck(per*(9*D)**n >= rise(D,n)*5**n*diag, 'sphere bound')
            for p in parts(n):
                I = imm(A,p)
                ck(0<=I<=per and I*dim(p)**2<=fac(n)*diag, 'projection')
                if len(p)>D:
                    ck(I==0, 'rank vanish')
                if len(p)==D:
                    h = tuple(a-1 for a in p if a>1)
                    ss = F(0)
                    for S in combinations(range(n),D):
                        T = [i for i in range(n) if i not in S]
                        ss += det(principal(A,S))*imm(principal(A,T),h)
                    ck(I==F(dim(h),dim(p))*ss, ('column',n,D,p))
            ck(det(principal(A,range(D)))>0, 'rank witness')
            if D<n:
                ck(det(A)==0, 'singularity')

def marked_matrix(t,q,D,tag):
    # Exact unnormalized product expectations for central long projector
    # and symmetric short projector. Their common positive projector
    # normalization is omitted. In the sum the averaged swaps commute
    # with the two projectors, so they need only be applied once.
    n = t+q
    A = inputs(n,D,tag)
    @lru_cache(None)
    def cached(s):
        return term(A,s)
    for p in parts(t):
        b = p[0]
        if b>q:
            continue
        group = []
        for a in permutations(range(t)):
            ch = chi(p,cycles(a))
            if ch:
                for c in permutations(range(t,n)):
                    group.append((a+c,ch))
        B = []
        for k in range(min(t,q)+1):
            re = im = 0
            for S in combinations(range(t),k):
                for T in permutations(range(t,n),k):
                    sw = list(range(n))
                    for i,j in zip(S,T):
                        sw[i],sw[j] = j,i
                    for a,ch in group:
                        zz = tuple(sw[j] for j in a)
                        x,y = cached(zz)
                        re += ch*x
                        im += ch*y
            ck(im==0 and re>=0, 'swap overlap')
            B.append(F(re,fall(q,k)))
        for k in range(len(B)):
            if k>b:
                ck(B[k]==0, 'too many marks')
            else:
                for l in range(k+1):
                    ck(B[k]*comb(k,l)<=comb(q,l)*weight(p,k)*B[l],
                       ('product price',t,q,D,p,k,l))
        for r in range(len(p),q//4+1):
            ck(sum((F(fall(q,k),rise(r,k))-(-1)**k)*v
                   for k,v in enumerate(B))>=0, 'height comparison')
    cached.cache_clear()

def main():
    constants()
    rank_boxes()
    symbolic()
    matrix_checks()
    for t,q in [(2,3),(3,4),(4,4)]:
        for D in (2,t+q):
            marked_matrix(t,q,D,2)
    print('Finite certificates and algebra/Gram checks passed.')

if __name__=='__main__':
    main()
