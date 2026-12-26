import sys
def fac(m,d):
    i=2
    while i*i<=m:
        while m%i==0: d[i]=d.get(i,0)+1; m//=i
        i+=1 if i==2 else 2
    if m>1: d[m]=d.get(m,0)+1
for l,n in [(2,2239277040),(3,2239277040),(2,3538941119),(3,3538941119),(2,2225500000),(3,2205134247)]:
    d={}
    for j in range(l+1): fac(n+j,d)
    e=sorted(p for p,v in d.items() if v==1); w=1
    for p in e: w*=p
    print(l,n,w,e)
