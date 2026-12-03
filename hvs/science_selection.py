"""Full-parent alternate-distance selection and stellar-class triage."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import json
import multiprocessing as mp

import numpy as np
import pandas as pd
from zero_point import zpt
from .science_dynamics import cartesian, observables, Potentials
from .full_rvs import FLAGS
from .astrometric_rescue import prescreen

ZP_KEYS = ("phot_g_mean_mag","nu_eff_used_in_astrometry","pseudocolour","ecl_lat","astrometric_params_solved")
MODELS = ("nn","spec_loa","spec_iron","spdist")
WIDE = dict(geometry=16,spec=32,spdist=64,special=128,wd_entry=256,atypical=512,astrometric_5d=1024)
CONFIG={}
INDEX={}


class Lookup:
    def __init__(self,path):
        with np.load(path) as f:
            self.cols = {k:f[k] for k in f.files}

    def match(self,ids):
        keys=self.cols["source_id"]
        rows=np.searchsorted(keys,ids).clip(0,len(keys)-1)
        return rows, (ids>0)&(keys[rows]==ids)

    def get(self,name,match,default=np.nan):
        rows,found=match
        return np.where(found,self.cols[name][rows],default)


def zero(a):
    good=np.isin(a["astrometric_params_solved"],[31,95]) & np.isfinite(a["ecl_lat"]+a["phot_g_mean_mag"])
    z=np.full(len(good),np.nan)
    if np.any(good):
        z[good]=zpt.get_zpt(*(a[k][good] for k in ZP_KEYS),_warnings=False)
    return z


def models(a,ids):
    ds={}
    dm=a.get("dist_mod",np.full(len(ids),np.nan))
    err=a.get("dist_mod_err",np.full(len(ids),np.nan))
    good=np.isfinite(dm+err)&(dm!=0)&(dm<30)&(err>0)&(err<5)
    ds["nn"]=(np.where(good,10**(dm/5-2),np.nan),np.where(good,err*np.log(10)/5,np.nan))
    for key in MODELS[1:]:
        tab=INDEX[key]
        m=tab.match(ids)
        # Distance belongs to the same Gaia source and DESI target.
        m=(m[0],m[1] & (tab.get("targetid",m,-1)==a["targetid"]))
        if key=="spdist":
            ds[key]=(tab.get("d",m),tab.get("dm_sigma",m)*np.log(10)/5)
        else:
            d=tab.get("dist",m)
            ds[key]=(d,tab.get("disterr",m)/d)
    return ds


def classify(a,ids,pi):
    wd=INDEX["wd"]; w=wd.match(ids)
    spec=wd.get("spec",w,"")
    gf=INDEX["gf21"]; g=gf.match(ids)
    pwd=gf.get("pwd",g)
    bhb=INDEX["bhb"].match(ids); rrl=INDEX["rrl"].match(ids)
    color=a["bp_rp"]; mu=np.hypot(a["pmra"],a["pmdec"])
    M=a["phot_g_mean_mag"]+5*np.log10(np.where(pi>0,pi,np.nan))-10
    cmd=(pi>5*a["parallax_error"]) & (color<1.4)&(M>9+2.5*color)
    reduced=a["phot_g_mean_mag"]+5*np.log10(np.where(mu>0,mu,np.nan)/1000)+5
    rpm=(color<.65)&(reduced>15+3*color)&(mu>50)
    giant=a["logg"]<3.5
    stellar=np.char.strip(a["rr_spectype"].astype(str))=="STAR"
    cls=np.where(giant,"ordinary_giant","ordinary_dwarf").astype("U24")
    cls[~stellar]="nonstellar_review"
    cls[(a["teff"]>8500)|(color<.1)]="hot_unresolved"
    cls[(a["non_single_star"]>0)]="multiple_review"
    cls[(pwd>=.75)|cmd|rpm]="WD_photometric_review"
    cls[bhb[1]]="BHB_catalogue"
    cls[rrl[1]]="RR_Lyrae"
    screened=w[1] & ~np.isin(spec,["STAR",""])
    cls[screened]="special_spectrum"
    da=np.char.startswith(spec,"D")
    cls[da]="WD_atmosphere"
    magnetic=da & ((np.char.find(spec,"H")>=0)|(np.char.find(spec,"P")>=0))
    cls[magnetic]="WD_magnetic_review"
    cls[np.char.startswith(spec,"CV")]="CV_systemic_review"
    cls[np.isin(ids,CONFIG["remnants"])]="SN_remnant_control"
    return cls,spec,pwd,(screened|(pwd>=.75)|cmd|rpm),w,bhb,rrl


def load_chunk(path):
    with np.load(path) as f:
        return {k:f[k] for k in f.files}


def calibrate(path):
    a=load_chunk(path); ids=a["source_id"]
    pi=a["parallax"]-zero(a); pe=np.hypot(a["parallax_error"],.020)
    cls,*_=classify(a,ids,pi)
    valid=((ids%11)==0)&(pi>15*pe)&(a["ruwe"]<1.4)&np.char.startswith(cls,"ordinary")
    valid&=(a["flags"]&FLAGS["normal"])!=0
    ds=models(a,ids)
    chunks=[]
    for name,(d,sig) in ds.items():
        ix=np.flatnonzero(valid & (d>0)&np.isfinite(sig)&(sig>0))
        if len(ix):
            chunks.append(pd.DataFrame(dict(model=name,giant=a["logg"][ix]<3.5,
                faint=a["sn_r"][ix]<20,residual=np.log(d[ix]*pi[ix]),quoted=sig[ix],
                test=ids[ix]%2==1)))
    return pd.concat(chunks) if chunks else None


def calibration(frames,out):
    data=pd.concat([f for f in frames if f is not None])
    rows=[]
    for key,g in data.groupby(["model","giant","faint"]):
        train=g[~g.test]; test=g[g.test]
        # Gaia identifiers often have identical low bits. Split by row order if needed.
        if min(len(train),len(test))<20:
            train=g.iloc[::2];test=g.iloc[1::2]
        if len(train)<20: continue
        lo,med,hi=np.quantile(train.residual,[.16,.5,.84])
        spread=(hi-lo)/2
        floor=np.sqrt(max(0,spread**2-np.median(train.quoted)**2))
        width=np.hypot(test.quoted,floor)
        rows.append(dict(model=key[0],giant=key[1],faint=key[2],bias=med,scatter=spread,
            floor=floor,n_training=len(train),n_test=len(test),
            holdout_within_1sigma=np.mean(np.abs(test.residual-med)<width)))
    frame=pd.DataFrame(rows);frame.to_csv(out/"distance_calibration.csv",index=False)
    return rows


def screen_motion(a,d,rv):
    x,v=cartesian(a["ra"],a["dec"],a["pmra"],a["pmdec"],d,rv)
    q=observables(x,v)
    return (q["v"]>=400)|(np.abs(q["vr"])>=300)


def decision(path):
    out=CONFIG["out"];version=path.parent.name
    dest=out/"selection"/version; dest.mkdir(parents=True,exist_ok=True)
    filepath=dest/path.name
    if filepath.exists():return
    a=load_chunk(path);ids=a["source_id"];n=len(ids)
    zp=zero(a);pi=a["parallax"]-zp;pe=np.hypot(a["parallax_error"],.020)
    cls,spec,pwd,wd_entry,w,bhb,rrl=classify(a,ids,pi)
    ordinary=np.char.startswith(cls,"ordinary")
    ds=models(a,ids); raw_d={name:pair[0].copy() for name,pair in ds.items()}
    domain=(a["teff"]>=4000)&(a["teff"]<=7000)&(a["logg"]>0)&(a["logg"]<5.4)&(a["sn_r"]>=8)
    term={}
    for name,(d,sig) in ds.items():
        bias=np.full(n,np.nan);floor=bias.copy()
        for row in CONFIG["calibration"]:
            if row["model"]!=name:continue
            keep=(row["giant"]==(a["logg"]<3.5))&(row["faint"]==(a["sn_r"]<20))
            bias[keep]=row["bias"];floor[keep]=row["floor"]
        dd=d*np.exp(-bias)
        es=np.hypot(sig,floor)
        # Compare in parallax units, including the full implied asymmetric distance width.
        disagreement=(np.abs(1/dd-pi)>5*np.hypot(pe,np.expm1(np.minimum(es,1))/dd))
        bad=(~ordinary)|(~domain)|disagreement|(~np.isfinite(dd+es+pi))|(es<=0)|(es>1)
        ds[name]=(np.where(bad,np.nan,dd),np.where(bad,np.nan,es))
        term[name+"_conflict"]=disagreement
    wdtab=INDEX["wd"]; bh=INDEX["bhb"];rr=INDEX["rrl"]
    rv=a["vrad"].copy();erv=a["vrad_err"].copy()
    ok_fit=(a["flags"]&FLAGS["strict_rv"])!=0
    rvstat=np.full(n,"template_review",dtype="U28")
    interior=ordinary&ok_fit&(np.abs(rv)<1400)&domain
    rvstat[interior]="survey_single_coadd"
    independent=np.isfinite(a["radial_velocity"]+a["radial_velocity_error"])&(a["radial_velocity_error"]>0)
    agreement=np.abs(rv-a["radial_velocity"])<3*np.hypot(np.hypot(erv,a["radial_velocity_error"]),2.)
    rvstat[interior&independent&agreement]="consistent_Gaia_DESI"
    rvstat[interior&independent&~agreement]="Gaia_DESI_discrepant"
    rvstat[(~ok_fit)&ordinary]="no_strict_RV"
    rvstat[(np.abs(rv)>=1400)&ordinary]="RVS_edge_review"
    rrvel=rr.get("rv",rrl);rrerr=rr.get("erv",rrl)
    goodrr=(cls=="RR_Lyrae")&np.isfinite(rrvel+rrerr)&(rrerr>0)
    rv[goodrr]=rrvel[goodrr];erv[goodrr]=rrerr[goodrr];rvstat[goodrr]="RRL_phase_model"
    # Ordinary nonmagnetic DA spectra: use a dedicated line velocity and mass/gravity redshift.
    mass=wdtab.get("mass",w);lg=wdtab.get("logg",w)
    grav=np.sqrt(1.3271645e26*mass*10**lg)/2.99792458e10/1e5
    wdvel=wdtab.get("rv",w);wderr=wdtab.get("erv",w)
    rb=wdtab.get("rv_b",w);red=wdtab.get("rv_r",w)
    eb=wdtab.get("erv_b",w);er=wdtab.get("erv_r",w)
    arms=np.isfinite(rb+red+eb+er)&(eb>0)&(er>0)&(eb<100)&(er<100)&(np.abs(rb-red)<3*np.hypot(eb,er))
    da=(spec=="DA")&(cls=="WD_atmosphere")&(wdtab.get("confidence",w)>=.8)
    # Coadd band profiles also expose sources beyond the main table's 750 km/s truncation.
    supplemental=da&arms&~np.isfinite(wdvel)
    bandvar=1/(1/eb**2+1/er**2)
    wdvel=np.where(supplemental,(rb/eb**2+red/er**2)*bandvar,wdvel)
    wderr=np.where(supplemental,np.sqrt(bandvar),wderr)
    dr=wdtab.get("elog",w)
    goodwd=da&np.isfinite(grav+wdvel+wderr+dr)&(dr>0)&(wderr>0)&(wderr<100)&(mass>.15)&(mass<1.4)
    rv[goodwd]=wdvel[goodwd]-grav[goodwd]
    erv[goodwd]=np.hypot(wderr[goodwd],grav[goodwd]*np.hypot(.10,np.log(10)*dr[goodwd])/2)
    rvstat[goodwd]="WD_line_RV_conditional"
    rvstat[goodwd&supplemental]="WD_high_RV_review"
    rvstat[(cls=="BHB_catalogue")&ok_fit]="BHB_survey_RV_review"
    dspec=np.where(cls=="BHB_catalogue",bh.get("d",bhb),np.where(goodrr,rr.get("d",rrl),
          np.where(cls=="WD_atmosphere",wdtab.get("d",w),np.nan)))
    dg=np.where(pi>5*pe,1/pi,np.nan)
    fitted=(a["flags"]&FLAGS["rv_fitted"])!=0
    usable=np.isfinite(a["pmra"]+a["pmdec"])&(ids>0)
    bits=a["branch"].astype("uint16")
    astrometry_valid, review_5d = prescreen(a,pi)
    bits[review_5d] |= WIDE["astrometric_5d"]
    for bit,d in [(16,dg),(32,raw_d["spec_loa"]),(32,raw_d["spec_iron"]),(64,raw_d["spdist"]),(128,dspec)]:
        flag=screen_motion(a,d,np.where(fitted|goodwd|goodrr,rv,np.nan)) & usable & (d>0)
        bits|=np.where(flag,bit,0).astype("uint16")
    bits|=np.where(wd_entry,256,0).astype("uint16")
    # Reduced proper motion and target-mask routes do not require a successful RVS fit.
    # Bit positions in desitarget 5.5.0 main-survey targetmask.yaml.
    mwd=(a.get("fiber_mws_target",np.zeros(n,dtype=int))&(1 << 1))!=0
    stdwd=(a.get("fiber_desi_target",np.zeros(n,dtype=int))&(1 << 34))!=0
    bits|=np.where(mwd|stdwd,512,0).astype("uint16")
    cls[(mwd|stdwd)&ordinary]="WD_target_review"
    guarded=(cls=="WD_target_review")
    rvstat[guarded]="template_review"
    for key,(dist,err) in ds.items():
        dist[guarded]=np.nan;err[guarded]=np.nan
    dbase=np.where(pi>10*pe,1/pi,np.nan)
    for name in ("spec_loa","spec_iron","nn","spdist"):
        dbase=np.where(np.isfinite(dbase),dbase,ds[name][0])
    dbase=np.where(np.isfinite(dspec)&(dspec>0),dspec,dbase)
    strict=(a["flags"]&FLAGS["strict_6d"])!=0
    strict&=~((a["distance_model"]==2)&(a["distance"]>=10000))
    ch=INDEX["iron_chem"]; cm=ch.match(ids)
    chem=ch.get("feh",cm); chemistry=ordinary&~guarded & (ch.get("targetid",cm,-1)==a["targetid"])
    data=dict(bits=bits,zp=zp,parallax_corrected=pi,base_d=dbase,strict=strict,
              special_d=dspec,wd_gr_kms=grav,adopt_rv=rv,adopt_erv=erv,rv_status=rvstat,
              strong_astrometry_inputs=astrometry_valid, strict_rv_fit=ok_fit,
              ordinary_distance_domain=ordinary & domain & ~guarded,
              stellar_class=cls,swan_spec=spec,gf_pwd=pwd,calibrated_iron_feh=np.where(chemistry,chem,np.nan),
              **term)
    for key,(d,err) in ds.items():
        data[key+"_d"]=d;data[key+"_sigln"]=err;data[key+"_raw_d"]=raw_d[key]
    part=filepath.with_suffix(".partial.npz")
    np.savez(part,**data);part.replace(filepath)
    print(version,path.stem,n,np.count_nonzero(bits),flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("out",type=Path);p.add_argument("--workers",type=int,default=12)
    a=p.parse_args();out=a.out
    for key in ("wd","rrl","bhb","gf21","iron_chem",*MODELS[1:]):
        INDEX[key]=Lookup(out/"indices"/(key+".npz"))
    CONFIG.update(out=out,remnants=pd.read_csv(out/"remnant_controls.csv",dtype={"source_id":"int64"}).source_id.to_numpy())
    zpt.load_tables()
    paths=sorted((out/"cache").glob("*/*.npz"))
    if len(list((out/"cache").glob("*/complete.json")))!=3: raise RuntimeError("Cache incomplete")
    with ProcessPoolExecutor(a.workers,mp_context=mp.get_context("fork")) as pool:
        CONFIG["calibration"]=calibration(pool.map(calibrate,paths),out)
    with ProcessPoolExecutor(a.workers,mp_context=mp.get_context("fork")) as pool:
        list(pool.map(decision,paths))
    (out/"selection"/"complete.json").write_text(json.dumps({"shards":len(paths)}))

if __name__=="__main__":
    main()
