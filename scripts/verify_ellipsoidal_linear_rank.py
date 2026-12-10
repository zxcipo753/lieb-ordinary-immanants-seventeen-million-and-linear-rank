from fractions import Fraction as Q
from math import factorial, comb, prod
from collections import Counter

def check(ok, msg):
    if not ok:
        raise RuntimeError(msg)

def harmonic(n):
    return sum((Q(1, i) for i in range(1, n+1)), Q(0))

# log on [1,2], including the endpoints
def unitlog(x):
    x = Q(x)
    check(1 <= x <= 2, "unitlog range")
    z = (x-1)/(x+1)
    d = z
    y = Q(0)
    for j in range(24):
        y += 2*d/(2*j+1)
        d *= z*z
    return y, y + 2*d/(49*(1-z*z))

L2, U2log = unitlog(2)

def logb(x):
    x = Q(x)
    check(x > 0, "log of nonpositive")
    if x < 1:
        l, u = logb(1/x)
        return -u, -l
    j = 0
    while x >= 2:
        j += 1
        x /= 2
    l, u = unitlog(x)
    return l+j*L2, u+j*U2log

Ehi = Q(2719, 1000)
check(sum((Q(1, factorial(i)) for i in range(9)), Q(0))
      + Q(10, 9*factorial(9)) < Ehi, "e enclosure")
ghi = Q(57722, 100000)
check(harmonic(1000)-logb(1000)[0]-Q(1, 2002) < ghi,
      "Euler constant enclosure")

def gp(x, p, side):
    return sum(((1-Q(a, p))*logb(1+Q(x)/a)[side]
                for a in range(1, p)), Q(0))

for alpha, x, p in [(Q(1,5), 128, 18), (Q(1,3), 256, 12),
                    (Q(1,2), 1280, 10), (Q(11,20), 3162, 9),
                    (Q(29,50), 20000, 9)]:
    n0 = x*x
    check(alpha > Q(1, n0), "rank denominator")
    check(p-1 >= Ehi*(1+1/(alpha-Q(1,n0))), "rank p")
    c = Q(x,4)
    lower = (1+alpha)*logb(1+1/alpha)[0]-1-ghi
    check(gp(c,p,1)/c < lower, "rank table")
    print("rank endpoint ok:", alpha, n0, p)

# Obstructions to the finite sufficient comparison using r=floor(.55n)
def columns(lam):
    return [sum(x >= j for x in lam) for j in range(1, lam[0]+1)]

for n, lam in [(212,(16,)*2+(15,)*12), (500,(23,)*16+(22,)*6)]:
    r = 11*n//20
    check(sum(lam)==n and len(lam)<=lam[-1] and lam[0]<4*(len(lam)-1)
          and 4*lam[0]<5*lam[1], "core example")
    check(Ehi*(1+Q(n,r)) <= 8, "finite example p")
    # Jensen upper bound on log rising factorial
    upperL = n*(logb(r+Q(n-1,2))[1]-harmonic(r-1))
    check(sum(gp(c,9,0) for c in columns(lam)) > upperL,
          "missing finite-size obstruction")

def partitions(n, hi, lo=1):
    if n == 0:
        yield ()
        return
    for i in range(min(hi,n), lo-1, -1):
        for t in partitions(n-i, i, lo):
            yield (i,)+t

# Small-F endpoint
N, M, f = 4096, 256, Q(3,4)
def single(l):
    if l == 2:
        return Q(M, N-1)
    return ((l*Q(M,N)**(l-1) + Q(l*(l-2),2*N))
            / (1-Q(comb(l,2),N)))

def mixed_bound(t):
    k = sum(t)
    bs = []
    for l in set(t):
        u = Q(l*(k-l),N)
        check(u < 1 and comb(l,2)<N, "cycle denominators")
        bs.append((single(l)+u)/(1-u))
    return min(bs)

total = Q(0)
for k in range(2,21):
    mass = Q(0)
    for t in partitions(k,k,2):
        z = prod(i**a * factorial(a) for i,a in Counter(t).items())
        mass += Q(1,z)
        total += mixed_bound(t)*f**(k-2)/z
    check(mass == sum((Q((-1)**i,factorial(i)) for i in range(k+1)), Q(0)),
          "derangement type sum")
    check(k==2 or mass<=Q(3,8), "derangement fraction")
total += Q(3,8)*f**19/(1-f)
perlow = Q(1,8)-Q(3,32)*(f/2)/(1-f/2)
check(perlow == Q(11,160) and total < perlow, "3/4 ball")
print("Frobenius endpoint ok")

# All mixed eigenvalues for (4,4) | (4,4)
beta = (4,4)
tau = (4,4)
m, s = sum(beta), sum(tau)

def content(lam,k):
    return sum((j-i)**k for i,w in enumerate(lam) for j in range(w))

def dim(lam):
    c = columns(lam)
    hook = prod(w-j+c[j]-i-1 for i,w in enumerate(lam) for j in range(w))
    a, b = divmod(factorial(sum(lam)),hook)
    check(b==0, "hook division")
    return a

def lr44(lam):
    if len(lam)<2 or lam[1]<4:
        return 0
    cells = [(i,j) for i,w in enumerate(lam)
             for j in reversed(range(beta[i] if i<2 else 0,w))]
    tab = {}
    def rec(k,a,b):
        if k==len(cells):
            return int(a==4 and b==4)
        i,j = cells[k]
        res = 0
        for label in (1,2):
            aa,bb = a+int(label==1), b+int(label==2)
            if aa>4 or bb>aa or bb>4:
                continue
            if tab.get((i,j+1),3)<label or tab.get((i-1,j),0)>=label:
                continue
            tab[i,j]=label
            res += rec(k+1,aa,bb)
            del tab[i,j]
        return res
    return rec(0,0,0)

def swaps(lam):
    a,b = [content(lam,k)-content(beta,k)-content(tau,k) for k in (1,2)]
    return Q(a,m*s), Q(a*a-b,m*(m-1)*s*(s-1))

weight = 0
tr1 = tr2 = Q(0)
spectrum = {}
for lam in partitions(m+s,m+s):
    mult = lr44(lam)
    if mult:
        u,v = swaps(lam)
        wt = mult*dim(lam)
        weight += wt
        tr1 += wt*u
        tr2 += wt*v
        spectrum[lam]=(u,v)
        print("sector:", lam, "LR:", mult, "U1:", u, "U2:", v)
check(weight==comb(m+s,m)*dim(beta)*dim(tau), "mixed dimension sum")
# Regular trace against the subgroup isotype: neither swap is internal.
check(tr1==0 and tr2==0, "mixed trace sums")
check(spectrum.get((4,4,4,4))==(Q(-1,4),Q(4,49)), "square spectrum")
check(spectrum.get((5,4,4,3))==(Q(-3,16),Q(2,49)), "neighbor spectrum")
print("all finite checks ok")
