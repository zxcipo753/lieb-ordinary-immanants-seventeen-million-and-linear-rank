from fractions import Fraction as Q
from math import factorial as fac, comb, prod, isqrt, lcm
from itertools import permutations, combinations, product
from functools import lru_cache

def ck(ok, msg):
    if not ok:
        raise RuntimeError(msg)

def parts(n, cap=None):
    if n == 0:
        yield ()
        return
    for i in range(min(n, cap if cap is not None else n), 0, -1):
        for t in parts(n-i, i):
            yield (i,) + t

def cols(lam):
    return tuple(sum(t > j for t in lam) for j in range(max(lam, default=0)))

def hooks(lam):
    col = cols(lam)
    return tuple(lam[i]-j + col[j]-i-1
                 for i in range(len(lam)) for j in range(lam[i]))

@lru_cache(None)
def dim(lam):
    a, b = fac(sum(lam)), prod(hooks(lam))
    ck(a % b == 0, "hook division")
    return a//b

def contents(lam):
    return [j-i for i, w in enumerate(lam) for j in range(w)]

def cfac(lam):
    return prod(Q(fac(w), w**w) for w in lam if w)

def mult(lam):
    return fac(sum(lam))//prod(map(fac, lam))

@lru_cache(None)
def chi(lam, nontriv):
    if not nontriv:
        return dim(lam)
    h = len(lam)
    b = [w+h-i-1 for i, w in enumerate(lam)]
    ans = 0
    for i in range(h):
        c = b[:]
        c[i] -= nontriv[0]
        if c[i] < 0 or len(set(c)) != h:
            continue
        inv = sum(v > c[i] for v in c[i+1:])
        c.sort(reverse=True)
        d = [v-h+j+1 for j, v in enumerate(c)]
        ck(min(d) >= 0, "alternant")
        ans += (-1)**inv * chi(tuple(v for v in d if v), nontriv[1:])
    return ans

def cycles(p):
    seen = set()
    ans = []
    for i in range(len(p)):
        if i not in seen:
            j, m = i, 0
            while j not in seen:
                m += 1
                seen.add(j)
                j = p[j]
            if m > 1:
                ans.append(m)
    return tuple(sorted(ans))

def sign(p):
    return (-1)**sum(x > y for i, x in enumerate(p) for y in p[i+1:])

def checkchars(lam):
    n, f = sum(lam), dim(lam)
    c = contents(lam)
    s, t, u = (sum(x**j for x in c) for j in (1, 2, 3))
    d = comb(n, 2)
    for typ, num, den in [
        ((2,), s, d),
        ((3,), t-d, 2*comb(n, 3)),
        ((4,), u-(2*n-3)*s, 6*comb(n, 4)),
        ((2,2), s*s-3*t+2*d, 6*comb(n, 4)),
    ]:
        if den:
            ch = chi(lam, typ)
            ck(ch*den == f*num, "content formula")
            z = fac(n-sum(typ))
            for j in set(typ):
                z *= j**typ.count(j)*fac(typ.count(j))
            ck(ch*ch <= z and abs(ch) <= f, "orthogonality")
    if n >= 4 and len(lam) == lam[0] and min(lam) == lam[0]:
        ck(chi(lam, (3,))*(n-2) == -f, "square three-cycle")

def jt(lam):
    out = {}
    for p in permutations(range(len(lam))):
        v = [w-i+p[i] for i, w in enumerate(lam)]
        if min(v, default=0) < 0:
            continue
        nu = tuple(sorted((t for t in v if t), reverse=True))
        out[nu] = out.get(nu, 0) + sign(p)
    return {k:v for k,v in out.items() if v}

@lru_cache(None)
def kost(lam, nu):
    if not nu:
        return int(not lam)
    if not lam:
        return 0
    # Successively remove horizontal strips, starting with largest label.
    low = lam[1:] + (0,)
    return sum(kost(tuple(k for k in row if k), nu[:-1])
               for row in product(*(range(b, a+1) for a,b in zip(lam, low)))
               if sum(row) == sum(lam)-nu[-1])

# Gaussian integers
one = (1,0)
def gm(a,b):
    return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])
def gj(a):
    return (a[0], -a[1])
def gram(vec):
    def ip(a,b):
        t = [gm(gj(x),y) for x,y in zip(a,b)]
        return (sum(x for x,y in t), sum(y for x,y in t))
    return [[ip(a,b) for b in vec] for a in vec]

def mon(A, S, p):
    z = one
    for i,j in enumerate(p):
        z = gm(z,A[S[i]][S[j]])
    return z

def matrix_test():
    vec = [((1,1),(1,0),(0,0)), ((0,1),(1,-1),(1,0)),
           ((1,0),(2,0),(0,1)), ((0,-1),(1,1),(2,1)),
           ((2,0),(-1,1),(1,-2))]
    n = len(vec)
    S0 = tuple(range(n))
    subsets = [s for k in range(n+1) for s in combinations(S0,k)]
    P = list(permutations(S0))
    A = gram(vec)

    def detperm(A,S,det):
        terms = [(mon(A,S,p), sign(p) if det else 1)
                 for p in permutations(range(len(S)))]
        ck(sum(z[1]*w for z,w in terms) == 0, "real det/per")
        return sum(z[0]*w for z,w in terms)
    dm = {s:detperm(A,s,True) for s in subsets}
    pm = {s:detperm(A,s,False) for s in subsets}

    def schur(lam,S,J):
        # Elementary functions = sums of principal minors.
        e = [sum(dm[u] for u in combinations(S,k)) for k in range(len(S)+1)]
        hh = [1]
        for i in range(1, lam[0]+len(lam)):
            hh.append(sum((-1)**(k-1)*e[k]*hh[i-k]
                          for k in range(1,min(i,len(S))+1)))
        return sum(v*prod(hh[k] for k in nu) for nu,v in J.items())

    ims = {}
    for lam in parts(n):
        checkchars(lam)
        J = jt(lam)
        a = [(mon(A,S0,p),chi(lam,cycles(p))) for p in P]
        ck(sum(z[1]*ch for z,ch in a) == 0, "real immanant")
        im = sum(z[0]*ch for z,ch in a)  # unnormalized
        ims[lam] = im
        co = sum((-1)**(n-len(s))*schur(lam,s,J) for s in subsets)
        ck(im == co and 0 <= im <= cfac(lam)*schur(lam,S0,J), "Schur bound")
        ck(im*dim(lam) <= fac(n)*prod(A[i][i][0] for i in S0), "tensor cap")
        if len(lam) > len(vec[0]):
            ck(im == 0, "rank vanish")

        # Direct flag polynomial finite differences.
        if len(lam) <= len(vec[0]):
            ff = {s:1 for s in subsets}
            for r in cols(lam):
                G = gram([v[:r] for v in vec])
                dd = {t:detperm(G,t,True) for t in combinations(S0,r)}
                for s in subsets:
                    ff[s] *= sum(dd[t] for t in combinations(s,r))
            b = sum((-1)**(n-len(s))*ff[s] for s in subsets)
            ck(0 <= b <= cfac(lam)*ff[S0], "flag lemma")
    for nu in parts(n):
        vals = []
        for p in P:
            j, v = 0, 1
            for k in nu:
                v *= pm[tuple(sorted(p[j:j+k]))]
                j += k
            ck(v <= pm[S0], "block inequality")
            vals.append(v)
        av = Q(sum(vals),fac(n))
        ck(mult(nu)*av == sum(kost(lam,nu)*im for lam,im in ims.items()),
           "block normalization")
        ck(mult(nu) == sum(kost(lam,nu)*dim(lam) for lam in ims), "Kostka mass")

def cone_test():
    for lam in ((3,3,3),(5,4,3),(4,4,4,4)):
        j = jt(lam)
        a = {nu:Q(v*mult(nu),dim(lam)) for nu,v in j.items()}
        ck(all(len(nu)==len(lam) for nu in a) and sum(a.values())==1
           and a[lam]==Q(mult(lam),dim(lam)) and a[lam]>1
           and min(a.values())<0, "same level obstruction")

C = Q(102,25)
def beta(n):
    v = []
    for h in range(14,isqrt(n)+1):
        W = int(C*h)
        if n > W*h:
            continue
        t,s = divmod(n-h*h,W-h)
        lam = (W,)*t + ((h+s,) if s else ()) + (h,)*(h-t-int(bool(s)))
        ck(len(lam)==h and sum(lam)==n, "saturation")
        v.append(Q(sum(contents(lam)),comb(n,2)))
    if not v:
        raise RuntimeError("empty box")
    return max(v)

def ball_test(n,lo,hi):
    B = beta(n)
    ck(n*B**2 < 4, "two-cycle bound")
    a = [(1-B)/2, -(1+Q(3,2*(n-2)))/3,
         -(1+2*(2*n-3)*B/((n-2)*(n-3)))/4]
    d0,d1 = 1,0
    for k in range(2,n+1):
        d0,d1 = d1,(k-1)*(d0+d1)
        b = Q(d1,fac(k))
        if k%2==0:
            b -= Q(1,2**(k//2)*fac(k//2))
        if k >= 5:
            ck(0 <= b <= Q(3,8), "tail")
            a.append(-2*b)
        elif k in (3,4):
            ck(b == Q(1,k), "small cycle weight")
    den = lcm(*(x.denominator for x in a))
    co = [x.numerator*(den//x.denominator) for x in a]
    def ev(t):
        p,q = t.numerator,t.denominator
        s,v = co[-1],1
        for z in reversed(co[:-1]):
            v *= q
            s = p*s+v*z
        return s
    ck(ev(Q(lo,1000))>0 and ev(Q(hi,1000))<0, "ball isolation")

def uniforms():
    eup = Q(272,100)
    ck(sum(Q(1,fac(j)) for j in range(7))+Q(8,7*fac(7)) < eup, "e bound")
    D = (C+2)**3/(27*C)
    ck(2*eup**2*D < 31 and 2*eup**2 < 15, "rank constants")
    ck((120/(4*eup))**3 > (eup*D)**4 and 120>4*eup, "tail constant")
    ck((Q(212,211)*(C+1)*2)**2 < 4*27, "content constant")
    ck(2*(2*212-3)*Q(1,7)/((212-2)*(212-3)) < Q(1,100), "four-cycle")
    ck((1+Q(1,140))/6+(1+Q(1,100))/16+Q(3,16)<Q(3,7), "half ball")
    ex = (56,)*7+(14,)*7
    ck(sum(contents(ex))==9261 and
       490*Q(9261,comb(490,2))**2 > Q(154,100)**2, "transposition obstruction")
    # Strict w < 4(h-1) core box transposition example (51^7, 14^7), n = 455
    ex_strict = (51,)*7+(14,)*7
    ck(sum(contents(ex_strict))==7511 and 51 < 4*(14-1) and
       455*Q(7511,comb(455,2))**2 > Q(154,100)**2, "strict-box transposition example")
    # Exact C = 4 constants: D_4 = (4+2)^3 / (27*4) = 2 => rank <= n/30 and tail r <= n/140
    D4 = (Q(4)+2)**3/(27*Q(4))
    ck(D4 == 2 and 2*eup**2*D4 < 30, "C=4 rank n/30 constant")
    ck((Q(3*140,16)/eup)**3 > (eup*D4)**4 and 3*140 > 16*eup, "C=4 tail n/140 constant")

# Rigorous rational log enclosure. Range reduction keeps the mantissa small
# even for inputs involving 1000!. atanh series with geometric tail.
@lru_cache(None)
def logsmall(x):
    y = (x-1)/(x+1)
    ck(0 <= y < Q(1,2), "log range")
    z = y
    a = Q(0)
    for j in range(20):
        a += 2*z/(2*j+1)
        z *= y*y
    return a, a+2*z/(41*(1-y*y))

def logiv(x):
    x = Q(x)
    ck(x>0, "positive log")
    n,d = x.numerator,x.denominator
    e = n.bit_length()-d.bit_length()
    if e>=0:
        d <<= e
    else:
        n <<= -e
    if n<d:
        n *= 2
        e -= 1
    ck(d<=n<2*d, "binary reduction")
    b = 1<<45
    k = b*n//d
    L = logsmall(Q(k,b))[0]
    U = logsmall(Q(k+1,b))[1]
    l2,u2 = logsmall(Q(2))
    return L+min(e*l2,e*u2), U+max(e*l2,e*u2)

def margin_iv(x):
    a,b = logiv(x)
    lo,hi = (1000*a).__floor__(), (1000*b).__ceil__()
    return (lo,hi)  # divide by 1000

def spike_sums(w,h):
    n = w*h
    fall = [1]
    for j in range(n):
        fall.append(fall[-1]*(n-j))
    T = sum(fall[k]*dim((w,)*(h-1)+((w-k,) if k<w else ()))
            for k in range(w+1))
    return sum(fall), T

def spike_small():
    for w,h in ((2,2),(3,2)):
        n,lam = w*h,(w,)*h
        B,T = spike_sums(w,h)
        b,t = 0,0
        for p in permutations(range(n)):
            v = 2**sum(i==j for i,j in enumerate(p))
            b += v
            t += v*chi(lam,cycles(p))
        ck((b,t)==(B,T), "spike expansion")
        # J_w direct sum: use the actual surviving monomials.
        a = sum(chi(lam,cycles(p)) for p in permutations(range(n))
                if all(i//w==j//w for i,j in enumerate(p)))
        ck(a == fac(w)**h, "rectangular blocks")

def numerical(w,h,cut):
    lam,n = (w,)*h,w*h
    checkchars(lam)
    f = dim(lam)
    ck(f == Q(fac(n)*prod(fac(i) for i in range(h)),
              prod(fac(w+i) for i in range(h))), "rectangle hook")
    cap = Q(fac(n),f*f)
    for r in (cut,cut+1):
        lh,uh = logiv(Q(fac(n+r-1),fac(r-1))/cap)
        rhs = n*sum(Q(1,i) for i in range(1,r))
        ck(lh>rhs if r==cut else uh<rhs, "rank cutoff")
    ck(cfac(lam)*prod(n+c for c in contents(lam))>fac(n), "identity obstruction")
    if w==h:
        ck((fac(w)**h < f) if w==20 else (fac(w)**h > f), "rank h Schur test")
    B,T = spike_sums(w,h)
    print("n, rank cutoff, 1000 * log margin enclosures (blocks, spike):",
          n,cut,margin_iv(f),margin_iv(Q(f*B,T)))

if __name__=="__main__":
    matrix_test()
    cone_test()
    uniforms()
    spike_small()
    for row in ((212,536,537),(500,523,524),(1000,528,529)):
        ball_test(*row)
    for row in ((15,15,34),(20,20,60),(40,25,140)):
        numerical(*row)
    print("finite checks passed")
