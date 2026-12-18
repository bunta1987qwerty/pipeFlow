#!/usr/bin/env python3
"""Cell-centred velocity, temperature and density of the heated pipe from a checkpoint. viz_extract.py CKPT B LENGTH OUT.npz   (run where co2_8p57MPa.csv is)"""
import struct,sys,numpy as np
# cell-centred velocity (ux ur ut) and h of the heated pipe, float32
f,b,L,out=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]),sys.argv[4]
with open(f,'rb') as s:
    nx,nr,nt=struct.unpack('3i',s.read(12)); s.read(8); s.seek(40*(nx+3)*(nr+2)*(nt+2),1)
    nx,nr,nt=struct.unpack('3i',s.read(12)); t,=struct.unpack('d',s.read(8)); n=(nx+3)*(nr+2)*(nt+2)
    G=[np.fromfile(s,count=n).reshape(nx+3,nr+2,nt+2) for _ in range(4)]
L_=[l.strip() for l in open('co2_8p57MPa.csv') if l.strip() and l[0]!='#']; A_=np.array([[float(v) for v in l.split(',')] for l in L_[1:]]); T={k:A_[:,i] for i,k in enumerate(L_[0].split(','))}; h0=np.interp(301.15,T['T'],T['h']); r0=np.interp(301.15,T['T'],T['rho'])
h=G[3][1:nx+1,1:nr+1,1:nt+1]; rho=np.interp(h*1e5+h0,T['h'],T['rho'])/r0; Tk=np.interp(h*1e5+h0,T['h'],T['T'])
x=.5*(G[0][1:nx+1]+G[0][2:nx+2])[:,1:nr+1,1:nt+1]/rho
r=.5*(G[1][1:nx+1,1:nr+1]+G[1][1:nx+1,2:nr+2])[:,:,1:nt+1]/rho
a=G[2][1:nx+1,1:nr+1,1:nt+1]; th=.5*(a+np.roll(a,-1,2))/rho
np.savez(out,ux=x.astype('f4'),ur=r.astype('f4'),ut=th.astype('f4'),T=Tk.astype('f4'),rho=rho.astype('f4'),t=t,b=b,L=L); print(out,nx,nr,nt,'t',t)
