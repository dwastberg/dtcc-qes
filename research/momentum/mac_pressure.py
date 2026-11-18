"""E5's own volume/flux-consistent MAC pressure operator, independent of QES.

All physical fluid cells participate, including the top layer. Inlet normal
velocities and impermeable walls have zero correction; downwind lateral
boundaries have p=0. The top is impermeable. No QES multiplier is used.
"""
from dataclasses import dataclass
from time import perf_counter
import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import cg
import pyamg


@dataclass
class Grid:
    fluid: np.ndarray
    dx: float
    dy: float
    z_faces: np.ndarray

    def __post_init__(self):
        self.fluid=np.asarray(self.fluid,dtype=bool);self.z_faces=np.asarray(self.z_faces,dtype=float)
        if self.fluid.ndim!=3 or self.z_faces.shape!=(self.fluid.shape[0]+1,) or min(self.dx,self.dy)<=0 or np.any(np.diff(self.z_faces)<=0):
            raise ValueError('Invalid physical MAC grid')
        self.dz=np.diff(self.z_faces);self.z=.5*(self.z_faces[:-1]+self.z_faces[1:])
        nz,ny,nx=self.fluid.shape
        u=np.zeros((nz,ny,nx+1),dtype=bool);v=np.zeros((nz,ny+1,nx),dtype=bool);w=np.zeros((nz+1,ny,nx),dtype=bool)
        u[:,:,1:-1]=self.fluid[:,:,:-1]&self.fluid[:,:,1:];u[:,:,0]=self.fluid[:,:,0];u[:,:,-1]=self.fluid[:,:,-1]
        v[:,1:-1]=self.fluid[:,:-1]&self.fluid[:,1:];v[:,0]=self.fluid[:,0];v[:,-1]=self.fluid[:,-1]
        w[1:-1]=self.fluid[:-1]&self.fluid[1:]
        self.open=(u,v,w)
        self.volumes=np.broadcast_to(self.dx*self.dy*self.dz[:,None,None],self.fluid.shape)

    def face_volumes(self):
        """Physical dual volumes, including half widths on external faces."""
        nz,ny,nx=self.fluid.shape
        wx=np.r_[.5*self.dx,np.full(nx-1,self.dx),.5*self.dx]
        wy=np.r_[.5*self.dy,np.full(ny-1,self.dy),.5*self.dy]
        wz=np.r_[.5*self.dz[0],np.diff(self.z),.5*self.dz[-1]]
        return (np.broadcast_to(self.dz[:,None,None]*self.dy*wx[None,None,:],self.open[0].shape),
                np.broadcast_to(self.dz[:,None,None]*self.dx*wy[None,:,None],self.open[1].shape),
                np.broadcast_to(wz[:,None,None]*self.dx*self.dy,self.open[2].shape))

    def zeros(self):return tuple(np.zeros(a.shape,dtype=float) for a in self.open)

    def centers(self,faces):
        u,v,w=faces
        return np.stack((.5*(u[:,:,:-1]+u[:,:,1:]),.5*(v[:,:-1]+v[:,1:]),.5*(w[:-1]+w[1:])),axis=-1)

    def divergence(self,faces):
        u,v,w=faces
        return (np.diff(u,axis=2)/self.dx+np.diff(v,axis=1)/self.dy+np.diff(w,axis=0)/self.dz[:,None,None])

    def ambient(self,profile):
        evaluated=np.asarray(profile(self.z),dtype=float)
        if evaluated.shape==(len(self.z),2):
            evaluated=np.column_stack((evaluated,np.zeros(len(self.z))))
        if evaluated.shape!=(len(self.z),3):raise ValueError('Ambient profile must supply physical vector velocities')
        if np.any(evaluated[:,2]!=0):raise ValueError('The pilot requires a horizontal external profile')
        u,v,w=self.zeros();u[:]=evaluated[:,0,None,None];v[:]=evaluated[:,1,None,None]
        return u,v,w


class BoundaryConditions:
    """The shared flux boundary masks; construction needs no pressure matrix."""
    def __init__(self,grid,flow):
        self.grid=grid;self.flow=np.asarray(flow,dtype=float)
        self.outlet=tuple(np.zeros_like(a,dtype=bool) for a in grid.open)
        for a,axis in enumerate((2,1)):
            for side in (0,-1):
                if self.flow[a]*(1 if side==-1 else -1)>1e-12:
                    s=[slice(None)]*3;s[axis]=side
                    self.outlet[a][tuple(s)]=grid.open[a][tuple(s)]
        self.fixed=tuple(np.zeros_like(a,dtype=bool) for a in grid.open)
        for a,axis in enumerate((2,1,0)):
            s=[slice(None)]*3
            for side in (0,-1):s[axis]=side;self.fixed[a][tuple(s)]=~self.outlet[a][tuple(s)]
            self.fixed[a][~grid.open[a]]=True


class Pressure(BoundaryConditions):
    def __init__(self,grid,flow,*,build_hierarchy=True):
        begin=perf_counter();super().__init__(grid,flow)
        self.mapping=np.full(grid.fluid.shape,-1,dtype=np.int32)
        self.indices=np.flatnonzero(grid.fluid);self.mapping.ravel()[self.indices]=np.arange(len(self.indices))
        if not len(self.indices):raise ValueError('No physical fluid pressure cells')
        diagonal=np.zeros(len(self.indices));rows=[];cols=[];values=[]
        for axis in (2,1,0):
            lo=[slice(None)]*3;hi=lo.copy();lo[axis]=slice(None,-1);hi[axis]=slice(1,None)
            lo,hi=tuple(lo),tuple(hi);valid=grid.fluid[lo]&grid.fluid[hi]
            left=self.mapping[lo][valid];right=self.mapping[hi][valid]
            if axis==2:weight=np.broadcast_to(grid.dy*grid.dz[:,None,None]/grid.dx,valid.shape)[valid]
            elif axis==1:weight=np.broadcast_to(grid.dx*grid.dz[:,None,None]/grid.dy,valid.shape)[valid]
            else:weight=np.broadcast_to((grid.dx*grid.dy/np.diff(grid.z))[:,None,None],valid.shape)[valid]
            np.add.at(diagonal,left,weight);np.add.at(diagonal,right,weight)
            rows.extend([left,right]);cols.extend([right,left]);values.extend([-weight,-weight])
        for a,axis in enumerate((2,1)):
            for side in (0,-1):
                s=[slice(None)]*3;s[axis]=side;s=tuple(s);valid=self.outlet[a][s]
                ids=self.mapping[s][valid]
                scale=(grid.dy/grid.dx if a==0 else grid.dx/grid.dy)*2*grid.dz[:,None]
                np.add.at(diagonal,ids,np.broadcast_to(scale,valid.shape)[valid])
        rows.append(np.arange(len(diagonal)));cols.append(np.arange(len(diagonal)));values.append(diagonal)
        self.matrix=sparse.coo_matrix((np.concatenate(values),(np.concatenate(rows),np.concatenate(cols))),shape=(len(diagonal),len(diagonal))).tocsr()
        del rows,cols,values,left,right,weight
        count,self.labels=connected_components(self.matrix,directed=False)
        sums=np.asarray(self.matrix.sum(axis=1)).ravel();self.pins=[];self.closed=[]
        for component in range(count):
            members=np.flatnonzero(self.labels==component)
            if np.max(abs(sums[members]),initial=0)<1e-12*max(1.,diagonal.max(initial=0)):
                self.closed.append(members);self.pins.append(int(members[0]))
        if self.pins:
            for pin in self.pins:self.matrix.data[self.matrix.indptr[pin]:self.matrix.indptr[pin+1]]=0
            self.matrix.data[np.isin(self.matrix.indices,self.pins)]=0
            d=self.matrix.diagonal();d[self.pins]=1.;self.matrix.setdiag(d);self.matrix.eliminate_zeros()
        self.volume=grid.volumes.ravel()[self.indices]
        self.hierarchy=None;self.preconditioner=None
        if build_hierarchy:
            np.random.seed(7723)
            self.hierarchy=pyamg.smoothed_aggregation_solver(self.matrix,symmetry='symmetric',max_coarse=100,
                presmoother=('gauss_seidel',{'sweep':'symmetric'}),postsmoother=('gauss_seidel',{'sweep':'symmetric'}))
            self.preconditioner=self.hierarchy.aspreconditioner()
        else:self.preconditioner=sparse.diags(1/self.matrix.diagonal())
        self.setup_seconds=perf_counter()-begin

    def gradient(self,p):
        g=self.grid;u,v,w=g.zeros()
        u[:,:,1:-1]=np.diff(p,axis=2)/g.dx;v[:,1:-1]=np.diff(p,axis=1)/g.dy
        w[1:-1]=np.diff(p,axis=0)/np.diff(g.z)[:,None,None]
        u[:,:,0]=np.where(self.outlet[0][:,:,0],2*p[:,:,0]/g.dx,0.)
        u[:,:,-1]=np.where(self.outlet[0][:,:,-1],-2*p[:,:,-1]/g.dx,0.)
        v[:,0]=np.where(self.outlet[1][:,0],2*p[:,0]/g.dy,0.)
        v[:,-1]=np.where(self.outlet[1][:,-1],-2*p[:,-1]/g.dy,0.)
        for a,mask in zip((u,v,w),g.open):a[~mask]=0
        return u,v,w

    def enforce(self,faces,ambient,*,outlet_predictor=False):
        """Boundary values belong to the predictor. Never reset an outlet after correction."""
        for a in range(3):
            faces[a][self.fixed[a]]=ambient[a][self.fixed[a]]
            faces[a][~self.grid.open[a]]=0.
        if outlet_predictor:
            for a,axis in enumerate((2,1)):
                for side,near in ((0,1),(-1,-2)):
                    s=[slice(None)]*3;t=s.copy();s[axis]=side;t[axis]=near;s,t=tuple(s),tuple(t)
                    faces[a][s]=np.where(self.outlet[a][s],faces[a][t],faces[a][s])
        return faces

    def diagnostics(self,faces,uref):
        g=self.grid;div=g.divergence(faces);v=div[g.fluid];volume=g.volumes[g.fluid]
        scale=min(g.dx,g.dy,float(g.dz.min()))/uref
        rms=float(np.sqrt(np.sum(v*v*volume)/np.sum(volume)))*scale
        maximum=float(np.max(abs(v),initial=0))*scale
        net=float(np.sum(v*volume));nz,ny,nx=g.fluid.shape
        area=2*(nx*g.dx+ny*g.dy)*float(g.z_faces[-1]-g.z_faces[0])
        solid=max(float(np.max(abs(f[~open_]),initial=0)) for f,open_ in zip(faces,g.open))/uref
        return dict(rms=rms,maximum=maximum,net_flux=net,relative_net_flux=abs(net)/(uref*area),solid_normal_max=solid,
                    passed=rms<=1e-6 and maximum<=1e-4 and solid<=1e-6 and abs(net)/(uref*area)<=1e-6)

    def project(self,predictor,dt,uref,*,rtol=1e-8,maxiter=500):
        if dt<=0 or uref<=0:raise ValueError('Positive global dt and normalization required')
        begin=perf_counter();g=self.grid
        rhs=-g.divergence(predictor).ravel()[self.indices]*self.volume/dt
        for members in self.closed:
            if abs(rhs[members].sum())>1e-10*max(1.,np.sum(abs(rhs[members]))):
                raise ValueError('Incompatible fixed flux in an isolated fluid component')
        rhs[self.pins]=0.;iterations=0
        def count(_):
            nonlocal iterations
            iterations+=1
        norm=float(np.linalg.norm(rhs))
        if norm==0:solution=np.zeros_like(rhs);info=0
        else:solution,info=cg(self.matrix,rhs,M=self.preconditioner,rtol=rtol,atol=0.,maxiter=maxiter,callback=count)
        residual=float(np.linalg.norm(self.matrix@solution-rhs)/max(norm,1e-30))
        if info!=0 or not np.isfinite(solution).all() or residual>1e-4:
            raise RuntimeError(f'Pressure did not converge: info={info}, relative residual={residual}')
        phi=np.zeros(g.fluid.shape);phi.ravel()[self.indices]=solution
        corrected=tuple(a-dt*b for a,b in zip(predictor,self.gradient(phi)))
        if any(not np.array_equal(a[m],b[m]) for a,b,m in zip(corrected,predictor,self.fixed)):
            raise RuntimeError('Pressure correction changed a prescribed inlet or wall flux')
        mass=self.diagnostics(corrected,uref)
        if not mass['passed']:
            raise RuntimeError(f'Pressure residual passed but physical divergence/flux failed: {mass}')
        return corrected,phi,dict(iterations=iterations,relative_residual=residual,seconds=perf_counter()-begin,mass=mass)
