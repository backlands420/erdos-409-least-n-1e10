# Independent chain check for Erdos #409: iterate n -> phi(n)+1 until a prime, phi by trial-division factorization.
import sys
def factor(n):
    f={};d=2
    while d*d<=n:
        while n%d==0: f[d]=f.get(d,0)+1; n//=d
        d+=1 if d==2 else 2
    if n>1: f[n]=f.get(n,0)+1
    return f
def isprime(n): return n>1 and factor(n)=={n:1}
def phi(n):
    r=n
    for p in factor(n): r=r//p*(p-1)
    return r
def c(n):
    k=0
    while not isprime(n): n=phi(n)+1; k+=1
    return k
for a in sys.argv[1:]:
    print(a, c(int(a)))
