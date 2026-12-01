"""Back-integrate joint samples with the two baseline axisymmetric Galactic potentials."""
import numpy as np
import astropy.units as u
from gala.dynamics import PhaseSpacePosition
from gala.potential import Hamiltonian
from gala.integrate import LeapfrogIntegrator

from .science_dynamics import cartesian

def trajectories(potential,x,v,window=300.,step=.4):
    w=PhaseSpacePosition(pos=x.T*u.kpc,vel=v.T*u.km/u.s)
    out=Hamiltonian(potential).integrate_orbit(w,dt=-step*u.Myr,n_steps=round(window/step),Integrator=LeapfrogIntegrator)
    pos=out.xyz.to_value(u.kpc).reshape(3,-1,len(x)).transpose(1,2,0)
    vel=out.v_xyz.to_value(u.km/u.s).reshape(3,-1,len(x)).transpose(1,2,0)
    e=out.energy().to_value((u.km/u.s)**2).reshape(-1,len(x));phi=potential.energy(w.xyz).to_value((u.km/u.s)**2)
    drift=np.max(np.abs(e-e[:1]),axis=0)/np.maximum(1,abs(phi))
    ok=np.isfinite(drift)&(drift<.003)
    z=pos[:,:,2];cross=(z[1:]*z[:-1]<=0)
    has=cross.any(axis=0)&ok;j=cross.argmax(axis=0);k=np.arange(len(v))
    a=np.clip(z[j,k]/(z[j,k]-z[j+1,k]),0,1)
    xc=pos[j,k]+a[:,None]*(pos[j+1,k]-pos[j,k])
    vc=vel[j,k]+a[:,None]*(vel[j+1,k]-vel[j,k])
    R=np.hypot(xc[:,0],xc[:,1])
    # positive azimuth in the displayed frame has direction (+y,-x)/R
    vcir=potential.circular_velocity(np.array([R,np.zeros_like(R),np.zeros_like(R)])*u.kpc).to_value(u.km/u.s)
    rot=vcir[:,None]*np.column_stack((xc[:,1],-xc[:,0],np.zeros(len(v))))/R[:,None]
    # Substep interpolation of closest approach, including endpoints of the finite window.
    diff=np.diff(pos,axis=0)
    tau=np.clip(-np.sum(pos[:-1]*diff,axis=-1)/np.sum(diff**2,axis=-1),0,1)
    close=np.linalg.norm(pos[:-1]+tau[:,:,None]*diff,axis=-1)
    i=close.argmin(axis=0)
    result=dict(integrated=ok,crossing=has,energy_drift=drift,unbound=e[0]>0,
          closest_kpc=np.where(ok,close[i,k],np.nan),closest_myr=np.where(ok,(i+tau[i,k])*step,np.nan),
          closest_window_edge=(i+tau[i,k]>len(tau)-1e-5)|(i+tau[i,k]<1e-5))
    for name,val in dict(cross_x=xc[:,0],cross_y=xc[:,1],cross_R=R,cross_myr=(j+a)*step,
                         disk_relative_kms=np.linalg.norm(vc-rot,axis=1)).items():
        result[name]=np.where(has,val,np.nan)
    return result


def summarize_draws(source,model,ra,dec,draws,potentials):
    n=len(draws);rng=np.random.default_rng(abs(int(source))%2**32)
    # Paired solar-frame sensitivity is shared across distance hypotheses and potentials.
    x,v=cartesian(np.full(n,ra),np.full(n,dec),*([draws[:,1],draws[:,2],draws[:,0],draws[:,3]]))
    x[:,0]-=rng.normal(0,.032,n);x[:,2]+=rng.normal(0,.003,n)
    v+=rng.normal(size=(n,3))*[1.5,5.,1.]
    rows=[]
    for name,potential in potentials.items():
        result=trajectories(potential,x,v)
        bad=~result["integrated"]
        if bad.any():
            better=trajectories(potential,x[bad],v[bad],step=.1)
            for k in result:result[k][bad]=better[k]
        valid=result["integrated"];cross=result["crossing"]
        row=dict(object_key=source,distance_model=model,potential=name,draws=n,valid=int(valid.sum()),
             crossing_draws=int(cross.sum()),crossing_fraction=np.mean(cross),no_crossing=int((valid&~cross).sum()),
             p_unbound=np.mean(result["unbound"][valid]) if valid.any() else np.nan,
             p_cross_within_1kpc=np.mean((result["cross_R"]<1)&cross),
             closest_endpoint_fraction=np.mean(result["closest_window_edge"][valid]) if valid.any() else np.nan)
        for k in ("cross_x","cross_y","cross_R","cross_myr","disk_relative_kms","closest_kpc","closest_myr"):
            q=result[k][np.isfinite(result[k])]
            for label,stat in zip(("16","50","84"),np.quantile(q,[.16,.5,.84]) if len(q) else [np.nan]*3):
                row[k+label]=stat
        rows.append(row)
    return rows
