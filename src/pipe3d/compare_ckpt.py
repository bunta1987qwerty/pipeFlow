#!/usr/bin/env python3
"""Compare all checkpoint arrays, including ghost cells, without third-party packages."""
import array, math, struct, sys

def exact(f,n):
    b=f.read(n)
    if len(b)!=n: raise ValueError('truncated checkpoint')
    return b

def norm_info(a,b):
    # Scale by the largest reference value to avoid overflow and underflow.
    if any(not math.isfinite(x) for x in a) or any(not math.isfinite(x) for x in b): raise ValueError('nonfinite value')
    m=max((abs(x) for x in a),default=0.0); md=max((abs(x-y) for x,y in zip(a,b)),default=0.0)
    if not m:
        return (0.0 if md==0 else math.inf,md)
    d=math.fsum(((x-y)/m)**2 for x,y in zip(a,b)); ref=math.fsum((x/m)**2 for x in a)
    return math.sqrt(d/ref),md

with open(sys.argv[1],'rb') as a,open(sys.argv[2],'rb') as b:
    domain=0
    while True:
        ha,hb=a.read(12),b.read(12)
        if not ha and not hb:break
        if len(ha)!=12 or len(hb)!=12 or ha!=hb:raise ValueError('grid/domain mismatch')
        nx,nr,nt=struct.unpack('=3i',ha)
        if min(nx,nr,nt)<=0:raise ValueError('invalid grid')
        ta,tb=struct.unpack('=d',exact(a,8))[0],struct.unpack('=d',exact(b,8))[0]
        if ta!=tb:raise ValueError('checkpoint time mismatch')
        n=(nx+3)*(nr+2)*(nt+2)
        for name in ('Gx','Gr','Gt','h','p'):
            x=array.array('d'); y=array.array('d');x.frombytes(exact(a,8*n));y.frombytes(exact(b,8*n))
            rel,md=norm_info(x,y);print(f'domain={domain} grid={(nx,nr,nt)} time={ta:.9g} field={name} relative_L2={rel:.9g} max_abs={md:.9g}',flush=True)
        domain+=1
