import sys
N=int(sys.argv[1])
phi=list(range(N+1))
for p in range(2,N+1):
    if phi[p]==p:
        for m in range(p,N+1,p): phi[m]-=phi[m]//p
isp=[False,False]+[phi[i]==i-1 for i in range(2,N+1)]
c=bytearray(N+1)
for n in range(1,N+1):
    x=n;k=0
    while not isp[x]:
        x=phi[x]+1;k+=1
    c[n]=k
open(sys.argv[2],'wb').write(bytes(c[1:]))
least={}
for n in range(1,N+1): least.setdefault(c[n],n)
print(sorted(least.items()))
