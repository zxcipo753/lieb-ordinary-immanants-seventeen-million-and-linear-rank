from fractions import Fraction as F
from math import factorial, comb, prod, isqrt
from itertools import product, groupby

def need(x, why):
    if not x:
        raise RuntimeError(why)

n = 212
fac = [factorial(i) for i in range(n+1)]
def parts(s, top, slots):
    if s == 0:
        yield ()
    elif slots:
        for u in range(min(top, s), 0, -1):
            for v in parts(s-u, u, slots-1):
                yield (u,) + v

def coords(p):
    return [v+len(p)-1-i for i,v in enumerate(p)]

def dim(p):
    a = coords(p)
    num = fac[sum(p)] * prod(y-x for i,x in enumerate(a)
                              for y in a[:i])
    den = prod(fac[x] for x in a)
    need(num % den == 0, "degree division")
    return num // den

box = []
for e in parts(16, 16, 14):
    p = tuple(14+x for x in e + (0,)*(14-len(e)))
    if p[0] <= 22:
        box.append(p)
p0 = (16,16)+(15,)*12
f = dim(p0)
need(min(map(dim,box)) == f, "dimension cap")
def contents(p):
    return [j-i for i,t in enumerate(p) for j in range(t)]
need(max(abs(sum(contents(p))) for p in box) == 272, "content sum")
need(sum(z*z for z in contents((14,)*14)) == 6370, "square")
need(all(sum(z*z for z in contents(p)) <= 6370+16*21**2 for p in box),
     "squared-content enclosure")

# k=1 proof: check the scalar bounds and the height-run hypotheses.
for p in box:
    for q in set(p):
        rows = list(p)
        rows.remove(q)
        h, B = len(rows), rows[0]
        need(h == 13 and rows[-1] >= 14 and 14 <= min(B,q)
             and max(B,q) <= 22 and B-14 < q, "row deletion")
        need(F(h+max(0,q-B)+1,h) <= 2 and min(B,q)>2, "one-run")
        if B>q:
            need(F(B-q+1,B)*(1+F(1,h)) < 1, "long run")

# Runs are (first column, length, height), columns numbered from 1.
def runs(a):
    out = []
    i = 1
    for h,gp in groupby(a):
        w = len(list(gp))
        out.append((i,w,h))
        i += w
    return out

def conjugate(p):
    return tuple(sum(v>=j for v in p) for j in range(1,p[0]+1))

def marks(rr):
    cs = [(l+w-1, l+w-1-h) for l,w,h in rr]
    for i,y in enumerate(cs):
        yield (y,)
        for x in cs[:i]:
            yield (x,y)
        if rr[i][1] >= 2:
            yield ((y[0]-1,y[1]-1),y)

def fpair(rr, take, mark):
    # Note: for two adjacent marks in a single run that are both selected,
    # gap == 1 and the second mark has f_2 == 0, so swapsign == b*d > 0
    # independently of f_1; returning (0, 1) preserves the exact sign.
    j,z = mark
    N,D = 1,1
    for (l,w,h),s in zip(rr,take):
        if s:
            if l <= j < l+s:
                return 0,1
            a = l-h-1-z
            need(a != 0, "unhandled pole")
            N *= a+s
            D *= a
    return (N,D) if D>0 else (-N,-D)

def swapsign(rr,take,J,vert):
    a,b = fpair(rr,take,J[0])
    if len(J)==1:
        return (a-b)*(-1 if vert else 1)
    c,d = fpair(rr,take,J[1])
    gap = J[1][1]-J[0][1]
    need(gap>0, "order of marks")
    return gap*(b-a)*(d-c) + a*d-b*c

def additions(rr,q):
    if len(rr)==1:
        yield (q,)
    else:
        for t in range(min(rr[0][1],q)+1):
            for s in additions(rr[1:],q-t):
                yield (t,)+s

def singles(p,vert):
    # Return single rows with unique adverse sign at p (k<=2).
    H = p if vert else conjugate(p)  # column heights of horizontal target
    r0 = runs(H)
    sol = []
    for rem in product(*(range(w+1) for _,w,_ in r0)):
        q = sum(rem)
        if not q:
            continue
        hc = tuple(v for (l,w,h),t in zip(r0,rem)
                   for v in (h,)*(w-t)+(h-1,)*t if v)
        rr0 = runs(hc)
        rr = rr0+[(len(hc)+1,q,0)]
        target = tuple(sum(H[i-1]>h for i in range(l,l+w))
                       for l,w,h in rr0)+(len(H)-len(hc),)
        need(sum(target)==q, "target encoding")
        jobs = [J for J in marks(rr0)
                if len(J)<=q and swapsign(rr,target,J,vert)<0]
        if jobs:
            for s in additions(rr,q):
                if s!=target:
                    jobs = [J for J in jobs if swapsign(rr,s,J,vert)>=0]
                    if not jobs:
                        break
        sol.extend((hc,q,J) for J in jobs)
    return sol

for vert in (False,True):
    need(not singles((14,)*14,vert), "square single swap")
    sj = singles(p0,vert)
    need(all(len(J)>1 and q>2 for _,q,J in sj), "single obstruction")
    print("p0, vertical =", vert, ": unique-negative k<=2 rows =",len(sj))

# Rational exp enclosure for the small arguments needed here.
def ex(x):
    x = F(x)
    need(0 <= x <= 10, "exp range")
    t = s = F(1)
    for j in range(1,65):
        t = t*x/j
        s += t
    hi = s+t*x/65/(1-x/66)
    grid = 10**14
    return F(int(s*grid),grid), F(-((-hi*grid)//1),grid)

def H(k):
    return sum((F(1,i) for i in range(1,k+1)), F(0))

# L_J(n,r)/D = binomial(n+r-1,n) f^2 / exp(H_(r-1))^n
need(comb(n+33,n)*f*f > 4*ex(H(33))[1]**n, "rank 34 or tail 3/4")
need(comb(n+34,n)*f*f < ex(H(34))[0]**n, "rank 35 cutoff")

# z_max, unbounded knapsack by cycle length, with multiplicity factorials
zmax = [1]+[0]*n
for j in range(2,n+1):
    old = zmax[:]
    mul = 1
    for m in range(1,n//j+1):
        mul *= j*m
        k = j*m
        for i in range(n-k+1):
            zmax[i+k] = max(zmax[i+k],old[i]*mul)

a3 = F(6370+16*21**2-comb(n,2),2*comb(n,3))
need(a3 < 0, "3-cycle sign")
gamma = [0,0,F(272,comb(n,2))]
for k in range(3,n+1):
    root = isqrt(fac[n-k]*zmax[k])+1
    vals = [F(1),F(root,f)]
    for l in range(2, (3 if k<5 else 4)):
        m = 1+(n-k)//l
        hs2 = (1+(m-1)*a3)/m
        need(hs2 >= 0, "HS")
        vals.append(hs2*min(1,F(21,m))**(l-2))
    gamma.append(min(vals))
need(max(gamma)<=F(1,80), "uniform character bound")

T, V = F(101,100), F(1,4)
w = T/2
b0 = (sum(w**(k-2)/k for k in range(3,15))+w**13/15/(1-w))/2
e0 = (F(1,4)-b0)/(1+b0*T*T)
der = [1,0]
for k in range(2,n+1):
    der.append((k-1)*(der[-1]+der[-2]))
up = sum(gamma[k]*F(der[k],fac[k])*T**(k-2) for k in range(2,n+1))
need(up < e0, "Frobenius comparison")

c = 1/(1+V*V/(1-V))-V/(1-V)
b = c/(2*(1+c*V*V))
g = F(1,2)+V/(3*(1-V))
X = n*V*V
need(0<b<g and ex(g*X)[1]-1 < 80*(ex(b*X)[0]-1), "operator comparison")

# Order-212 stress cases. Equicorrelations may be conjugated by ANY
# diagonal unitary (e.g. powers of i) without changing any monomial.
# Compute normalized immanants exactly, not as samples of permutations.
def coeffs(p):
    a = coords(p)
    dens = [prod(x-y for y in a if y!=x) for x in a]
    C = []
    for k in range(p[0]+1):
        t = len(p)-1+k
        ck = sum(F(fac[x]//fac[x-t],di) for x,di in zip(a,dens) if x>=t)
        need(ck.denominator==1, "skew degree coefficient")
        C.append(int(ck))
    return C

def val(C,z):
    m,d = z.numerator,z.denominator
    return F(sum(h*(d-m)**(n-k)*m**k for k,h in enumerate(C)),d**n)

def balls(P,I,x,v):
    if x<=T*T:
        need(P >= 1+e0*x and I<=1+up*x and P>=I, "matrix F")
    if v<=V:
        # Outward error on exp is tiny here; test away from equality.
        need(P >= ex(b*x)[1] and I <= 1+(ex(g*x)[0]-1)/80 and P>=I,
             "matrix op")

Cper = coeffs((n,))
for z in (F(-1,n-1),F(-1,4*(n-1)),F(1,300),F(1,6*(n-1)),F(999,1000)):
    x = n*(n-1)*z*z
    v = (n-1)*abs(z)
    P = val(Cper,z)
    for p in (p0,(22,22)+(14,)*12,(16,)*8+(14,)*6):
        I = val(coeffs(p),z)
        need(P>=I>=0 and I*f*f<=fac[n], "matrix cap/dominance")
        balls(P,I,x,v)
    if z==F(999,1000):
        need((n-34)*(1-z)<=F(3,4) and P*f*f>=fac[n], "matrix tail")

# Singular rank-34 frame: one block of n-33 parallel phased vectors,
# with 33 orthogonal singleton blocks. The immanants vanish since the
# symmetric block size exceeds lambda_1 (branching).
need(fac[n-33]*f*f >= fac[n] and n-33>22, "matrix rank")

# Full rank with a non-real triangle monomial (not removable by phases).
# Pad a 3x3 block, all three moduli t and loop phase (3+4i)/5, by I.
for t in (F(1,12),F(1,9),F(1,3)):
    x,v = 6*t*t,2*t
    P = 1+3*t*t+F(6,5)*t**3
    for p in box:
        cc = contents(p)
        r2 = F(sum(cc),comb(n,2))
        r3 = F(sum(j*j for j in cc)-comb(n,2),2*comb(n,3))
        I = 1+3*r2*t*t+F(6,5)*r3*t**3
        balls(P,I,x,v)
print("partial certificates OK")
