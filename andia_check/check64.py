import re,sys
from fractions import Fraction as F
t=open(sys.argv[1]).read()
g=lambda n:[int(x) for x in re.search(n+r' = \[int\(x\) for x in """(.*?)"""',t,re.S).group(1).split()]
r,c=g('rows'),g('cols')
assert sorted(r)==sorted(c)==list(range(64))
H=[[1-2*(bin(a&b).count('1')%2) for b in c] for a in r]
assert all(sum(x*y for x,y in zip(H[i],H[j]))==64*(i==j) for i in range(64) for j in range(64))
A=[[F(x) for x in q] for q in H];p=[]
while A:
    m=max(abs(x) for q in A for x in q); assert abs(A[0][0])==m; p.append(m)
    A=[[q[j]-q[0]*A[0][j]/A[0][0] for j in range(1,len(q))] for q in A[1:]]
print('legal; last 8:',[str(x) for x in p[-8:]],'max',max(p))
