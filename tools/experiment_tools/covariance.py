"""Symmetric-tensor conversion, rotation, anisotropy and spectral bounding.

Bounding preserves the input tensor's definiteness; it does not repair an
indefinite input. Experimental transformations remain explicit caller choices.
"""
import numpy as np


def matrices(raw):
    raw=np.asarray(raw,float)
    return raw[..., (0,1,2,1,3,4,2,4,5)].reshape(*raw.shape[:-1],3,3)


def components(matrix):
    return np.asarray(matrix)[..., (0,0,0,1,1,2),(0,1,2,1,2,2)]


def rotations(orientations):
    c,s=np.asarray(orientations,float)[:,:2].T
    q=np.zeros((len(c),3,3));q[:,0,0]=q[:,1,1]=c;q[:,1,0]=s;q[:,0,1]=-s;q[:,2,2]=1
    return q


def anisotropy(raw,orientations,congruence):
    q=rotations(orientations);t=matrices(raw);tw=q.transpose(0,2,1)@t@q
    factors=np.asarray(orientations,float)[:,2:]
    if congruence:
        scale=np.sqrt(factors);tw=tw*scale[:,:,None]*scale[:,None,:]
    else:
        for j in range(3):tw[:,j,j]=np.abs(factors[:,j]*tw[:,j,j])
    return components(q@tw@q.transpose(0,2,1)).astype(np.float32)


def spectral_bound(raw,bounds):
    raw=np.asarray(raw,np.float32);finite=np.isfinite(raw).all(axis=1)
    out=raw.copy();radius=np.full(len(raw),np.nan)
    radius[finite]=np.max(np.abs(np.linalg.eigvalsh(matrices(raw[finite]))),axis=1)
    scale=np.minimum(1,np.divide(bounds,radius,out=np.ones(len(raw)),where=radius>0))
    out[finite]=(raw[finite].astype(float)*scale[finite,None]).astype(np.float32)
    return out
