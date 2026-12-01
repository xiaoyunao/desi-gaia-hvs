"""Vectorized cylindrical and spherical observables in the project Galactocentric frame."""
import numpy as np
from scipy.interpolate import RegularGridInterpolator

from .full_rvs import directions, galactocentric_basis

BASIS = galactocentric_basis()
K = 4.7404704635


def cartesian(ra, dec, pmra, pmdec, distance, rv):
    center, sun, rotation = BASIS
    line, east, north = (a @ rotation for a in directions(ra, dec))
    if distance.ndim == 2:
        line, east, north = (a[:,None,:] for a in (line,east,north))
    xyz = center + line * distance[...,None]
    vel = sun + line*rv[...,None] + K*(east*pmra[...,None]+north*pmdec[...,None])*distance[...,None]
    return xyz,vel


def observables(x,v):
    r = np.linalg.norm(x,axis=-1)
    R = np.hypot(x[...,0], x[...,1])
    speed = np.linalg.norm(v,axis=-1)
    vr = np.sum(x*v,axis=-1)/r
    # The positive azimuthal direction is Galactic prograde at the Sun (x < 0).
    lz = x[...,1]*v[...,0] - x[...,0]*v[...,1]
    return dict(R=R,z=x[...,2],v=speed,vr=vr,vt=np.sqrt(np.maximum(0,speed**2-vr**2)),
                vR=np.sum(x[...,:2]*v[...,:2],axis=-1)/R,vphi=lz/R,Lz=lz)


def write_potential_grid(path):
    import astropy.units as u
    from .orbits import milky_way_models
    axis = np.r_[0,np.geomspace(1.e-5,1.e5,950)]
    R,z = np.meshgrid(axis,axis,indexing="ij")
    pos = np.stack([R.ravel(),np.zeros(R.size),z.ravel()])*u.kpc
    data={k:p.energy(pos).to_value((u.km/u.s)**2).reshape(R.shape) for k,p in milky_way_models().items()}
    np.savez(path,axis=axis,**data)


class Potentials:
    def __init__(self,path):
        with np.load(path) as f:
            self.interps = {k:RegularGridInterpolator((f["axis"],f["axis"]),f[k],bounds_error=False,
                            fill_value=np.nan) for k in ("v1","v2")}

    def phi(self,name,R,z):
        return self.interps[name]((R,np.abs(z)))
