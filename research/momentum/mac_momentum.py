"""One 3D staggered momentum prototype: conservative advection and stresses.

The symmetric eddy-viscosity stress has implicit component diffusion and an
explicit transpose-gradient contribution. Pressure uses mac_pressure, not the
empirical variational operator. All controls are research-only.
"""
from time import perf_counter
import numpy as np
from scipy.sparse.linalg import LinearOperator,cg
from mac_pressure import BoundaryConditions, Grid

AXES=(2,1,0) # physical component -> numpy coordinate


def sl(axis,value):
    s=[slice(None)]*3;s[axis]=value;return tuple(s)


def broadcast(v,axis):
    shape=[1]*3;shape[axis]=len(v);return np.asarray(v).reshape(shape)


def widths(g,axis):
    return g.dz if axis==0 else np.full(g.fluid.shape[axis],g.dx if axis==2 else g.dy)


def nodes(a,axis,g,*,volume_average=False):
    """Cell-to-face interpolation; a dual flux uses volume-weighted z means."""
    shape=list(a.shape);shape[axis]+=1;out=np.empty(shape,dtype=float)
    out[sl(axis,0)]=a[sl(axis,0)];out[sl(axis,-1)]=a[sl(axis,-1)]
    lo=a[sl(axis,slice(None,-1))];hi=a[sl(axis,slice(1,None))]
    if axis==0:
        dz=g.dz;left=dz[:-1] if volume_average else dz[1:]
        right=dz[1:] if volume_average else dz[:-1]
        out[sl(axis,slice(1,-1))]=(broadcast(left,axis)*lo+broadcast(right,axis)*hi)/broadcast(dz[:-1]+dz[1:],axis)
    else:out[sl(axis,slice(1,-1))]=.5*(lo+hi)
    return out


def shifted(a,axis,offset,fill=0):
    out=np.empty_like(a);out.fill(fill)
    if offset==1:out[sl(axis,slice(None,-1))]=a[sl(axis,slice(1,None))]
    else:out[sl(axis,slice(1,None))]=a[sl(axis,slice(None,-1))]
    return out


def advection(g,faces,ambient):
    """Conservative first-order upwind fluxes on MAC dual control volumes."""
    result=[]
    for a,axis_a in enumerate(AXES):
        q=faces[a];acc=np.zeros_like(q)
        for b,axis_b in enumerate(AXES):
            if a==b:
                low=q[sl(axis_b,slice(None,-1))];high=q[sl(axis_b,slice(1,None))]
                flux=.5*(low+high)*np.where(low+high>=0,low,high)
                h=widths(g,axis_b);dual=.5*(h[:-1]+h[1:])
                acc[sl(axis_b,slice(1,-1))]+=np.diff(flux,axis=axis_b)/broadcast(dual,axis_b)
            else:
                transport=nodes(faces[b],axis_a,g,volume_average=True)
                pad=[(0,0)]*3;pad[axis_b]=(1,1);values=np.pad(q,pad,mode='edge')
                values[sl(axis_b,0)]=ambient[a][sl(axis_b,0)]
                values[sl(axis_b,-1)]=ambient[a][sl(axis_b,-1)]
                flux=transport*np.where(transport>=0,values[sl(axis_b,slice(None,-1))],values[sl(axis_b,slice(1,None))])
                acc+=np.diff(flux,axis=axis_b)/broadcast(widths(g,axis_b),axis_b)
        result.append(acc)
    return tuple(result)


def strain(g,faces):
    center=g.centers(faces)
    gradients={}
    for a in range(3):
        for b,axis in enumerate(AXES):
            if a==b:gradients[a,b]=np.diff(faces[a],axis=axis)/broadcast(widths(g,axis),axis)
            else:gradients[a,b]=np.gradient(center[...,a],g.z if axis==0 else (g.dx if axis==2 else g.dy),axis=axis,edge_order=1)
    norm=2*sum(gradients[a,a]**2 for a in range(3))
    norm+=sum((gradients[a,b]+gradients[b,a])**2 for a,b in ((0,1),(0,2),(1,2)))
    return np.sqrt(np.maximum(norm,0.))


def face_gradient(q,axis,g,pressure,ambient):
    out=np.zeros_like(nodes(q,axis,g));h=widths(g,axis)
    distance=.5*(h[:-1]+h[1:])
    out[sl(axis,slice(1,-1))]=np.diff(q,axis=axis)/broadcast(distance,axis)
    physical=2-axis
    for side,normal in ((0,-1),(-1,1)):
        # Tangential profile is prescribed only at incoming sides and top.
        fixed=(axis==0 and side==-1) or (axis!=0 and pressure.flow[physical]*normal< -1e-12)
        if fixed:
            value=ambient[sl(axis,side)]
            out[sl(axis,side)]=(q[sl(axis,side)]-value)*(-normal)/(.5*h[side])
    return out


def edge_viscosities(g,nu):
    return {(a,b):nodes(nodes(nu,AXES[a],g),AXES[b],g) for a,b in ((0,1),(0,2),(1,2))}


def cross_diffusion(g,pressure,faces,nu_edges,ambient):
    result=[np.zeros_like(a) for a in faces]
    for a,axis_a in enumerate(AXES):
        for b,axis_b in enumerate(AXES):
            if a==b:continue
            edge=nu_edges[min(a,b),max(a,b)]
            stress=edge*face_gradient(faces[b],axis_a,g,pressure,ambient[b])
            result[a]+=np.diff(stress,axis=axis_b)/broadcast(widths(g,axis_b),axis_b)
    return tuple(result)


class ComponentDiffusion:
    def __init__(self,g,pressure,faces,ambient,nu,edges,component,z0_ground,z0_wall,top_velocity):
        self.g=g;self.a=component;axis_a=AXES[component];q=faces[component]
        self.active=g.open[component].copy();self.active[sl(axis_a,0)]=False;self.active[sl(axis_a,-1)]=False
        self.diagonal=np.zeros_like(q);self.boundary=np.zeros_like(q);self.links=[]
        site_widths=[]
        for axis in range(3):
            h=widths(g,axis)
            site_widths.append(np.r_[.5*h[0],.5*(h[:-1]+h[1:]),.5*h[-1]] if axis==axis_a else h)
        self.volume=np.broadcast_to(broadcast(site_widths[0],0)*broadcast(site_widths[1],1)*broadcast(site_widths[2],2),q.shape).copy()
        self.volume[~self.active]=1.
        centered=g.centers(faces)
        at_site=[nodes(centered[...,c],axis_a,g) if c!=component else q for c in range(3)]
        for b,axis_b in enumerate(AXES):
            h=widths(g,axis_b);site_h=site_widths[axis_b]
            if component==b:
                conductance=2*nu/broadcast(h,axis_b)
            else:
                distance=.5*(h[:-1]+h[1:]);edge=edges[min(component,b),max(component,b)]
                conductance=edge[sl(axis_b,slice(1,-1))]/broadcast(distance,axis_b)
            plus=np.zeros_like(q);minus=np.zeros_like(q)
            plus[sl(axis_b,slice(None,-1))]=conductance/broadcast(site_h[:-1],axis_b)
            minus[sl(axis_b,slice(1,None))]=conductance/broadcast(site_h[1:],axis_b)
            tangent_speed=np.sqrt(sum(at_site[c]**2 for c in range(3) if c!=b))
            wall_cf=(.4/np.log1p(broadcast(site_h,axis_b)*.5/z0_wall))**2
            robin=wall_cf*tangent_speed/broadcast(site_h,axis_b)
            for sign,rate in ((1,plus),(-1,minus)):
                neighbor_active=shifted(self.active,axis_b,sign,False)
                neighbor_open=shifted(g.open[component],axis_b,sign,False)
                neighbor_outlet=shifted(pressure.outlet[component],axis_b,sign,False)
                inside=np.ones_like(self.active);inside[sl(axis_b,-1 if sign==1 else 0)]=False
                wall=self.active&inside&~neighbor_open
                if component!=b:rate[wall]=robin[wall]
                rate[self.active&neighbor_outlet]=0.
                self.diagonal+=rate
                known=self.active&inside&neighbor_open&~neighbor_active&~neighbor_outlet
                self.boundary+=np.where(known,rate*shifted(ambient[component],axis_b,sign),0.)
                self.links.append((axis_b,sign,rate*self.active*neighbor_active))
            if component!=b:
                edge=edges[min(component,b),max(component,b)]
                for side,normal in ((0,-1),(-1,1)):
                    s=sl(axis_b,side);mask=self.active[s]
                    if axis_b==0 and side==0:
                        cf=(.4/np.log1p(.5*h[0]/z0_ground))**2
                        rate=cf*tangent_speed[s]/site_h[0]
                        self.diagonal[s]+=np.where(mask,rate,0.)
                    elif (axis_b==0 and side==-1) or (axis_b!=0 and pressure.flow[b]*normal< -1e-12):
                        rate=edge[s]/(.5*h[side]*site_h[side])
                        value=top_velocity[component] if axis_b==0 else ambient[component][s]
                        self.diagonal[s]+=np.where(mask,rate,0.)
                        self.boundary[s]+=np.where(mask,rate*value,0.)
        self.diagonal[~self.active]=0.;self.boundary[~self.active]=0.

    def linear(self,q):
        value=-self.diagonal*q
        for axis,sign,rate in self.links:value+=rate*shifted(q,axis,sign)
        value[~self.active]=0.
        return value

    def diffusion(self,q):return self.linear(q)+self.boundary

    def solve(self,rhs,dt,initial,*,rtol=1e-8,maxiter=200):
        shape=rhs.shape;weight=self.volume
        known=initial.copy();known[self.active]=0.
        target=(rhs+dt*self.boundary)*weight;target[~self.active]=0.
        diagonal=(1+dt*self.diagonal)*weight;diagonal[~self.active]=1.
        def multiply(vector):
            q=vector.reshape(shape);out=(q-dt*self.linear(q))*weight;out[~self.active]=q[~self.active]
            return out.ravel()
        op=LinearOperator((rhs.size,rhs.size),matvec=multiply,dtype=float)
        inv=1/diagonal.ravel();preconditioner=LinearOperator(op.shape,matvec=lambda v:inv*v,dtype=float)
        guess=initial.copy();guess[~self.active]=0.;iterations=0
        def count(_):
            nonlocal iterations
            iterations+=1
        solution,info=cg(op,target.ravel(),x0=guess.ravel(),M=preconditioner,rtol=rtol,atol=0.,maxiter=maxiter,callback=count)
        residual=float(np.linalg.norm(op@solution-target.ravel())/max(np.linalg.norm(target),1e-30))
        if info!=0 or residual>1e-7 or not np.isfinite(solution).all():
            raise RuntimeError(f'Implicit momentum solve failed: info={info}, residual={residual}')
        out=solution.reshape(shape)+known
        return out,dict(iterations=iterations,relative_residual=residual)


class Momentum:
    """Binary-grid pilot with a fixed, separately assembled ambient source.

    Adapter-backed runs must supply the matching empty-domain length field,
    including its export precision. The analytic kappa*z default is for the
    synthetic empty-grid/operator checks; urban length never defines the source.
    """
    def __init__(self,grid,pressure,profile,length,uref,h50,*,ground_z0=.03,wall_z0=.001,empty_length=None):
        self.g=grid;self.pressure=pressure;self.profile=profile;self.length=np.asarray(length,dtype=float)
        if self.length.shape!=grid.fluid.shape or not np.isfinite(self.length).all() or np.any(self.length<0):
            raise ValueError('Invalid geometry-only effective mixing length')
        self.uref=uref;self.h50=h50;self.ground_z0=ground_z0;self.wall_z0=wall_z0
        self.ambient=grid.ambient(profile);self.top_velocity=np.asarray(profile(np.array([grid.z_faces[-1]])))[0]
        if self.top_velocity.shape==(2,):self.top_velocity=np.r_[self.top_velocity,0.]
        # The source is assembled ONCE on a separate empty grid. It cannot
        # cancel urban wall forces or urban changes in the mixing length.
        empty=Grid(np.ones_like(grid.fluid),grid.dx,grid.dy,grid.z_faces)
        boundary=BoundaryConditions(empty,pressure.flow)
        ambient=empty.ambient(profile)
        if empty_length is None:
            empty_length=np.broadcast_to(.4*(empty.z-empty.z_faces[0])[:,None,None],empty.fluid.shape)
        self.ambient_length=np.array(empty_length,dtype=float,copy=True)
        if (self.ambient_length.shape!=empty.fluid.shape or not np.isfinite(self.ambient_length).all()
                or np.any(self.ambient_length<0)):
            raise ValueError('Invalid separate empty-domain mixing length')
        self.ambient_length.setflags(write=False)
        nu0=1.5e-5+self.ambient_length**2*strain(empty,ambient)
        edges=edge_viscosities(empty,nu0)
        cross=cross_diffusion(empty,boundary,ambient,edges,ambient)
        adv=advection(empty,ambient,ambient)
        source=[]
        for a in range(3):
            part=ComponentDiffusion(empty,boundary,ambient,ambient,nu0,edges,a,
                ground_z0,wall_z0,self.top_velocity)
            value=adv[a]-part.diffusion(ambient[a])-cross[a]
            value[~part.active]=0.
            value.setflags(write=False)
            source.append(value)
        self.source=tuple(source)
        self.viscosity=None;self.p=np.zeros(grid.fluid.shape);self.iteration=0

    def target_viscosity(self,faces):return 1.5e-5+self.length**2*strain(self.g,faces)

    def operators(self,faces,nu):
        edges=edge_viscosities(self.g,nu)
        parts=[ComponentDiffusion(self.g,self.pressure,faces,self.ambient,nu,edges,a,
            self.ground_z0,self.wall_z0,self.top_velocity) for a in range(3)]
        cross=cross_diffusion(self.g,self.pressure,faces,edges,self.ambient)
        return parts,cross

    def sources_at_faces(self):return self.source

    def step(self,faces,*,cfl=.4,dt_scale=1.,pressure_rtol=1e-8):
        start=perf_counter();g=self.g;u,v,w=faces
        rate=np.maximum(abs(u[:,:,:-1]),abs(u[:,:,1:]))/g.dx
        rate+=np.maximum(abs(v[:,:-1]),abs(v[:,1:]))/g.dy
        rate+=np.maximum(abs(w[:-1]),abs(w[1:]))/g.dz[:,None,None]
        dt=dt_scale*cfl/max(float(rate[g.fluid].max(initial=0)),self.uref/max(g.dx,g.dy))
        target=self.target_viscosity(faces)
        self.viscosity=target if self.viscosity is None else .5*self.viscosity+.5*target
        parts,cross=self.operators(faces,self.viscosity)
        adv=advection(g,faces,self.ambient);grad=self.pressure.gradient(self.p);source=self.sources_at_faces()
        predictor=[];linear=[]
        for a in range(3):
            rhs=faces[a]+dt*(-adv[a]-grad[a]+cross[a]+source[a])
            solved,check=parts[a].solve(rhs,dt,faces[a]);predictor.append(solved);linear.append(check)
        self.pressure.enforce(predictor,self.ambient,outlet_predictor=True)
        corrected,phi,projection=self.pressure.project(predictor,dt,self.uref,rtol=pressure_rtol)
        self.p+=phi;self.iteration+=1
        return corrected,dict(iteration=self.iteration,dt=dt,seconds=perf_counter()-start,
            momentum_linear=linear,pressure=projection,viscosity_max=float(self.viscosity.max()))

    def residual(self,faces):
        # Rebuild with the current *unrelaxed* closure, not lagged viscosity.
        target=self.target_viscosity(faces);parts,cross=self.operators(faces,target)
        adv=advection(self.g,faces,self.ambient);gradient=self.pressure.gradient(self.p);source=self.sources_at_faces()
        maximum=0.;squared=volume=0.;scale=self.uref**2/self.h50
        for a in range(3):
            diffusion=parts[a].diffusion(faces[a])+cross[a]
            r=adv[a]+gradient[a]-diffusion-source[a];mask=parts[a].active
            maximum=max(maximum,float(abs(r[mask]).max(initial=0)))
            squared+=float(np.sum(r[mask]**2*parts[a].volume[mask]));volume+=float(np.sum(parts[a].volume[mask]))
            scale=max(scale,float(abs(adv[a][mask]).max(initial=0))+float(abs(gradient[a][mask]).max(initial=0))+
                float(abs(diffusion[mask]).max(initial=0))+float(abs(source[a][mask]).max(initial=0)))
        return dict(maximum_relative=maximum/scale,rms_relative=float(np.sqrt(squared/volume))/scale,
            dimensional_maximum=maximum,normalization=scale,passed=maximum/scale<=1e-3 and np.sqrt(squared/volume)/scale<=1e-3,
            scope='Complete discrete steady momentum residual including pressure, conservative advection, current symmetric stresses, wall law and fixed ambient source')
