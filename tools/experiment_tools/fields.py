"""Read-only field differences and physical MAC-grid mass diagnostics.

The mass passed flag retains the original diagnostic thresholds. Inspect
the individual values and choose acceptance thresholds for each new study.
"""
import hashlib
import numpy as np


def array_hash(value):
    return hashlib.sha256(np.ascontiguousarray(value).view(np.uint8)).hexdigest()


def mass_diagnostics(faces,fluid,dx,dy,z_faces,uref):
    """Reconstruct physical volumes, fluxes and impermeability from saved arrays."""
    u,v,w=faces;dz=np.diff(z_faces)
    nz,ny,nx=fluid.shape
    if (u.shape,v.shape,w.shape)!=((nz,ny,nx+1),(nz,ny+1,nx),(nz+1,ny,nx)):
        raise ValueError('MAC face/geometry shapes differ')
    if min(dx,dy,uref)<=0 or len(dz)!=nz or np.any(dz<=0) or not fluid.any():
        raise ValueError('Invalid mass-analysis grid/normalization')
    if not all(np.isfinite(a).all() for a in faces):raise ValueError('Nonfinite saved MAC field')
    divergence=np.diff(u,axis=2)/dx+np.diff(v,axis=1)/dy+np.diff(w,axis=0)/dz[:,None,None]
    volume=np.broadcast_to(dx*dy*dz[:,None,None],fluid.shape)
    normalized=divergence[fluid]*min(dx,dy,float(dz.min()))/uref
    maximum=float(abs(normalized).max(initial=0))
    rms=float(np.sqrt(np.sum(normalized**2*volume[fluid])/volume[fluid].sum()))
    net=float(np.sum((u[:,:,-1]-u[:,:,0])*dy*dz[:,None])+
              np.sum((v[:,-1]-v[:,0])*dx*dz[:,None])+np.sum((w[-1]-w[0])*dx*dy))
    integrated=float(np.sum(divergence[fluid]*volume[fluid]))
    open_u=np.zeros_like(u,dtype=bool);open_v=np.zeros_like(v,dtype=bool);open_w=np.zeros_like(w,dtype=bool)
    open_u[:,:,1:-1]=fluid[:,:,:-1]&fluid[:,:,1:]
    open_u[:,:,0]=fluid[:,:,0];open_u[:,:,-1]=fluid[:,:,-1]
    open_v[:,1:-1]=fluid[:,:-1]&fluid[:,1:]
    open_v[:,0]=fluid[:,0];open_v[:,-1]=fluid[:,-1]
    open_w[1:-1]=fluid[:-1]&fluid[1:]
    solid=max(float(abs(a[~mask]).max(initial=0)) for a,mask in zip(faces,(open_u,open_v,open_w)))/uref
    boundary_area=2*(nx*dx+ny*dy)*float(z_faces[-1]-z_faces[0])
    relative=abs(net)/(uref*boundary_area)
    return dict(maximum=maximum,rms=rms,boundary_net_flux=net,integrated_divergence=integrated,
        flux_identity_error=abs(net-integrated)/(uref*boundary_area),relative_net_flux=relative,
        solid_normal_max=solid,passed=maximum<=1e-4 and rms<=1e-6 and relative<=1e-6 and solid<=1e-6,
        normalization='min(dx,dy,min(dz)) * divergence / Uref; physical volume-weighted RMS')


def probe_difference(a,b,uref):
    if a.shape!=b.shape:raise ValueError('Probe shapes differ')
    valid=np.isfinite(a).all(axis=-1)&np.isfinite(b).all(axis=-1)
    difference=np.linalg.norm(a[valid]-b[valid],axis=-1)/uref
    return dict(common_probes=int(valid.sum()),maximum=float(difference.max(initial=0)),
        rms=float(np.sqrt(np.mean(difference**2))) if valid.any() else None,
        masks_identical=bool(np.array_equal(np.isfinite(a).all(axis=-1),np.isfinite(b).all(axis=-1))))


def field_difference(a,b,uref):
    if not np.array_equal(a['fluid'],b['fluid']) or not np.array_equal(a['volume'],b['volume']):
        raise ValueError('Compared checkpoints have different physical grids')
    valid=a['fluid'];weight=a['volume'][valid]
    difference=np.linalg.norm(a['velocity'][valid]-b['velocity'][valid],axis=-1)/uref
    return dict(field_maximum=float(difference.max(initial=0)),
        field_rms=float(np.sqrt(np.sum(difference**2*weight)/weight.sum())),
        probes=probe_difference(a['probes'],b['probes'],uref))
