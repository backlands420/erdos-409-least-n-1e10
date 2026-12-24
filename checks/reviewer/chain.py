import sys
def fac_phi(n):
    r=n;m=n;p=2
    while p*p<=m:
        if m%p==0:
            while m%p==0: m//=p
            r-=r//p
        p+=1
    if m>1: r-=r//m
    return r
def c(n):
    k=0
    while not (n>1 and fac_phi(n)==n-1):
        n=fac_phi(n)+1;k+=1
    return k
for n in map(int,sys.argv[1:]): print(n,c(n))
