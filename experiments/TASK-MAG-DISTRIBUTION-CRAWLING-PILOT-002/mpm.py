"""Double precision 2D plane-strain MLS-MPM with a flat unilateral Coulomb floor."""
import numpy as np
from numba import njit


@njit(cache=True)
def contact(vx, vy, friction):
    if vy >= 0.0:
        return vx,vy
    return np.sign(vx)*max(0.0,abs(vx)+friction*vy),0.0


@njit(cache=True)
def weights(f):
    return (0.5*(1.5-f)**2,0.75-(f-1)**2,0.5*(f-0.5)**2)


@njit(cache=True)
def advance(pos,vel,F,C,mass,volume,shear,lame,mag,dx,dt,period,settle,amp,
            ellip,gravity,friction,nframe,nsub,nx,ny,modmask,viscosity=0.):
    n=len(pos)
    track=np.empty((nframe+1,n,2))
    track[0]=pos
    # Integrated floor impulse at grid x nodes, phase field components, module strain.
    support=np.zeros((nframe+1,nx))
    fields=np.zeros((nframe+1,2))
    strains=np.zeros(nframe+1)
    grid=np.zeros((nx,ny,3))
    base=np.empty((n,2),np.int64)
    wx=np.empty((n,3))
    wy=np.empty((n,3))
    fx=np.empty((n,2))
    factor=4.0/dx**2
    for frame in range(1,nframe+1):
        peak=0.0
        for sub in range(nsub):
            step=(frame-1)*nsub+sub
            phase=(step*dt-settle)/period
            ramp=min(1.0,max(0.0,phase))
            bx=ellip*amp*ramp*np.cos(2*np.pi*phase)
            by=amp*ramp*np.sin(2*np.pi*phase)
            fields[frame,0]=bx
            fields[frame,1]=by
            grid.fill(0.)
            for p in range(n):
                gx,gy=pos[p,0]/dx,pos[p,1]/dx
                if not (1<=gx<nx-2 and 1<=gy<ny-2):
                    return track,support,fields,strains,frame-1,step,1
                ix,iy=int(np.floor(gx-0.5)),int(np.floor(gy-0.5))
                base[p,0],base[p,1]=ix,iy
                rx,ry=gx-ix,gy-iy
                fx[p,0],fx[p,1]=rx,ry
                xw,yw=weights(rx),weights(ry)
                for i in range(3):
                    wx[p,i],wy[p,i]=xw[i],yw[i]
                a,b,c,d=F[p]
                u,v,w,z=C[p]
                A=a+dt*(u*a+v*c)
                B=b+dt*(u*b+v*d)
                D=c+dt*(w*a+z*c)
                E=d+dt*(w*b+z*d)
                J=A*E-B*D
                if not 0.20<J<4.0:
                    return track,support,fields,strains,frame-1,step,2
                F[p,0],F[p,1],F[p,2],F[p,3]=A,B,D,E
                # Kirchhoff stress P F^T, compressible neo-Hookean and -B tensor (F M0).
                l=lame[p]*np.log(J)
                s=shear[p]
                mx,my=A*mag[p],D*mag[p]
                xy=s*(A*D+B*E)+J*viscosity*(v+w)
                xx=s*(A*A+B*B-1)+l-bx*mx+2*J*viscosity*u
                yy=s*(D*D+E*E-1)+l-by*my+2*J*viscosity*z
                k=-dt*volume*factor
                m=mass[p]
                h00=m*u+k*xx
                h01=m*v+k*(xy-bx*my)
                h10=m*w+k*(xy-by*mx)
                h11=m*z+k*yy
                if modmask[p]:
                    trace=A*A+B*B+D*D+E*E
                    largest=0.5*(trace+np.sqrt(max(0.,trace**2-4*J*J)))
                    peak=max(peak,np.sqrt(largest)-1,1-J/np.sqrt(largest))
                for i in range(3):
                    for j in range(3):
                        h=xw[i]*yw[j]
                        xoff=(i-rx)*dx
                        yoff=(j-ry)*dx
                        grid[ix+i,iy+j,0]+=h*m
                        grid[ix+i,iy+j,1]+=h*(m*vel[p,0]+h00*xoff+h01*yoff)
                        grid[ix+i,iy+j,2]+=h*(m*vel[p,1]+h10*xoff+h11*yoff)
            for i in range(nx):
                for j in range(ny):
                    m=grid[i,j,0]
                    if m>0:
                        vx=grid[i,j,1]/m
                        vy=grid[i,j,2]/m-gravity*dt
                        if j<=2 and vy<0:
                            support[frame,i]+=-vy*m
                            vx,vy=contact(vx,vy,friction)
                        grid[i,j,1],grid[i,j,2]=vx,vy
            for p in range(n):
                ix,iy=base[p]
                rx,ry=fx[p]
                vx=vy=u=v=w=z=0.
                for i in range(3):
                    for j in range(3):
                        h=wx[p,i]*wy[p,j]
                        px=h*grid[ix+i,iy+j,1]
                        py=h*grid[ix+i,iy+j,2]
                        xoff=(i-rx)*4/dx
                        yoff=(j-ry)*4/dx
                        vx+=px
                        vy+=py
                        u+=px*xoff
                        v+=px*yoff
                        w+=py*xoff
                        z+=py*yoff
                vel[p,0],vel[p,1]=vx,vy
                C[p,0],C[p,1],C[p,2],C[p,3]=u,v,w,z
                pos[p,0]+=dt*vx
                pos[p,1]+=dt*vy
        track[frame]=pos
        strains[frame]=peak
    return track,support,fields,strains,nframe,nframe*nsub,0

