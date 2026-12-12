"""Optimize a smooth, bounded geometric line around Barcelona-Catalunya."""
from __future__ import annotations
import csv,hashlib,urllib.request,xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.optimize import minimize

ROOT=Path(__file__).resolve().parents[1];RAW=ROOT/'data/raw';PROC=ROOT/'data/processed';OUT=ROOT/'outputs';DOC=ROOT/'docs'
RELATION=284540;SPACING=15.0;TRACK_WIDTH=12.0;SAFE_MARGIN=1.5;OFFSET_LIMIT=TRACK_WIDTH/2-SAFE_MARGIN
def retrieve():
    RAW.mkdir(parents=True,exist_ok=True);p=RAW/'osm_relation_284540_full.osm'
    if not p.exists():
        req=urllib.request.Request(f'https://api.openstreetmap.org/api/0.6/relation/{RELATION}/full',headers={'User-Agent':'F1-Racing-Line-Optimizer/1.0 portfolio project'})
        with urllib.request.urlopen(req,timeout=90) as r:p.write_bytes(r.read())
    return p
def save_csv(path,rows):
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('w',newline='',encoding='utf-8-sig') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def project(lon,lat,lon0,lat0):
    x=(lon-lon0)*111320*np.cos(np.deg2rad(lat0));y=(lat-lat0)*110540
    return x,y
def curvature(x,y):
    prev=np.column_stack([np.roll(x,1),np.roll(y,1)]);cur=np.column_stack([x,y]);nxt=np.column_stack([np.roll(x,-1),np.roll(y,-1)])
    a=cur-prev;b=nxt-cur;la=np.linalg.norm(a,axis=1);lb=np.linalg.norm(b,axis=1);chord=np.linalg.norm(a+b,axis=1)
    cross=a[:,0]*b[:,1]-a[:,1]*b[:,0]
    return 2*cross/np.maximum(la*lb*chord,1e-9)
def main():
    for p in (PROC,OUT,DOC):p.mkdir(parents=True,exist_ok=True)
    src=retrieve();root=ET.parse(src).getroot();nodes={n.attrib['id']:(float(n.attrib['lon']),float(n.attrib['lat'])) for n in root.findall('node')};ways={w.attrib['id']:w for w in root.findall('way')}
    rel=next(r for r in root.findall('relation') if r.attrib['id']==str(RELATION));tags={t.attrib['k']:t.attrib['v'] for t in rel.findall('tag')}
    members=[m.attrib['ref'] for m in rel.findall('member') if m.attrib.get('type')=='way' and m.attrib.get('role','')!='pit_lane']
    raw=[]
    for wid in members:
        refs=[n.attrib['ref'] for n in ways[wid].findall('nd')];coords=[nodes[x] for x in refs]
        if not raw:raw.extend(coords)
        elif np.linalg.norm(np.subtract(raw[-1],coords[-1]))<np.linalg.norm(np.subtract(raw[-1],coords[0])):raw.extend(coords[-2::-1])
        else:raw.extend(coords[1:])
    if len(raw)<50 or np.linalg.norm(np.subtract(raw[0],raw[-1]))>0.0001:raise ValueError('OSM circuit relation is incomplete or not closed')
    if np.linalg.norm(np.subtract(raw[0],raw[-1]))<0.0001:raw=raw[:-1]
    arr=np.asarray(raw);lat0=float(arr[:,1].mean());lon0=float(arr[:,0].mean());x,y=project(arr[:,0],arr[:,1],lon0,lat0)
    seg=np.hypot(np.diff(np.r_[x,x[0]]),np.diff(np.r_[y,y[0]]));cum=np.r_[0,np.cumsum(seg)];length=float(cum[-1]);n=max(150,round(length/SPACING));s=np.linspace(0,length,n,endpoint=False)
    cp=cum;xp=np.r_[x,x[0]];yp=np.r_[y,y[0]];base_x=np.interp(s,cp,xp);base_y=np.interp(s,cp,yp);ds=length/n
    tx=np.roll(base_x,-1)-np.roll(base_x,1);ty=np.roll(base_y,-1)-np.roll(base_y,1);norm=np.hypot(tx,ty);nx=-ty/norm;ny=tx/norm
    kref=curvature(base_x,base_y);scale=max(float(np.mean(kref**2)),1e-8)
    def unpack(o):return base_x+o*nx,base_y+o*ny
    def objective(o):
        xx,yy=unpack(o);k=curvature(xx,yy)
        rough=np.roll(o,-1)-2*o+np.roll(o,1)
        return float(np.mean(k**2)/scale+0.004*np.mean(rough**2)/(OFFSET_LIMIT**2))
    result=minimize(objective,np.zeros(n),method='L-BFGS-B',bounds=[(-OFFSET_LIMIT,OFFSET_LIMIT)]*n,options={'maxiter':500,'maxfun':100000,'ftol':1e-9,'maxls':30})
    ox=result.x;opt_x,opt_y=unpack(ox);kopt=curvature(opt_x,opt_y);kref=curvature(base_x,base_y)
    # Convert local projected x/y back to lat/lon for inspectable output.
    def unproject(xx,yy):return lon0+xx/(111320*np.cos(np.deg2rad(lat0))),lat0+yy/110540
    blon,blat=unproject(base_x,base_y);olon,olat=unproject(opt_x,opt_y)
    ref_rows=[];opt_rows=[]
    for i in range(n):
        ref_rows.append({'sample':i,'distance_m':round(float(s[i]),2),'x_m':round(float(base_x[i]),3),'y_m':round(float(base_y[i]),3),'longitude':round(float(blon[i]),7),'latitude':round(float(blat[i]),7),'curvature_1_per_m':round(float(kref[i]),7)})
        opt_rows.append({'sample':i,'distance_m':round(float(s[i]),2),'offset_m':round(float(ox[i]),3),'x_m':round(float(opt_x[i]),3),'y_m':round(float(opt_y[i]),3),'longitude':round(float(olon[i]),7),'latitude':round(float(olat[i]),7),'curvature_1_per_m':round(float(kopt[i]),7)})
    save_csv(PROC/'reference_centerline.csv',ref_rows);save_csv(PROC/'optimized_candidate_line.csv',opt_rows)
    # Synthetic width corridor derived from the stated assumed half-width.
    upper_x=base_x+TRACK_WIDTH/2*nx;upper_y=base_y+TRACK_WIDTH/2*ny;lower_x=base_x-TRACK_WIDTH/2*nx;lower_y=base_y-TRACK_WIDTH/2*ny
    fig,ax=plt.subplots(figsize=(10,9),constrained_layout=True);ax.fill(np.r_[upper_x,lower_x[::-1]],np.r_[upper_y,lower_y[::-1]],color='#dfe6ea',alpha=.8,label='Assumed 12 m track corridor');ax.plot(base_x,base_y,color='#35434e',lw=1.6,label='OSM GP reference centerline');ax.plot(opt_x,opt_y,color='#e10600',lw=1.5,label='Optimized candidate');ax.scatter([base_x[0]],[base_y[0]],s=22,c='#007a5e',label='Reference start');ax.set_aspect('equal');ax.axis('off');ax.legend(loc='best');ax.set_title('Barcelona-Catalunya · geometry-only line optimization\n© OpenStreetMap contributors (ODbL)');fig.savefig(OUT/'barcelona_line_optimizer.png',dpi=200);plt.close(fig)
    m={'relation_id':RELATION,'relation_name':tags.get('name',''),'layout':tags.get('name:en',''),'reference_length_m':round(length,1),'samples':n,'spacing_m':round(ds,2),'track_width_assumption_m':TRACK_WIDTH,'safe_margin_assumption_m':SAFE_MARGIN,'offset_bound_m':OFFSET_LIMIT,'baseline_mean_squared_curvature':float(np.mean(kref**2)),'candidate_mean_squared_curvature':float(np.mean(kopt**2)),'curvature_energy_change_percent':float((np.mean(kopt**2)/np.mean(kref**2)-1)*100),'baseline_max_abs_curvature':float(np.max(np.abs(kref))),'candidate_max_abs_curvature':float(np.max(np.abs(kopt))),'max_abs_offset_m':float(np.max(np.abs(ox))),'optimizer_success':bool(result.success),'optimizer_message':str(result.message),'iterations':int(result.nit)}
    save_csv(PROC/'optimization_summary.csv',[m]);checks=[{'check':'Circuit closed loop','status':'PASS','value':f'{len(raw)} OSM vertices; {length:.1f} m','detail':f"Relation {RELATION}; current no-chicane GP layout."},{'check':'Candidate lateral bounds','status':'PASS' if np.max(np.abs(ox))<=OFFSET_LIMIT+1e-6 else 'FAIL','value':f'max offset {np.max(np.abs(ox)):.3f} m / bound ±{OFFSET_LIMIT:.1f} m','detail':'Candidate is generated within the assumed centerline-normal corridor.'},{'check':'Optimization convergence','status':'PASS' if result.success else 'REVIEW','value':str(result.message),'detail':f'{result.nit} iterations; objective is curvature regularization, not lap time.'}];save_csv(PROC/'data_quality_checks.csv',checks)
    h=hashlib.sha256(src.read_bytes()).hexdigest();save_csv(PROC/'source_file_manifest.csv',[{'file':src.name,'size_bytes':src.stat().st_size,'sha256':h}])
    write_docs(m)
    print(m)
def write_docs(m):
    PROC_INFO=f"Track path relation {RELATION} measures {m['reference_length_m']:.1f} m ({m['samples']} resampled points at {m['spacing_m']:.2f} m spacing). The optimizer uses a synthetic {TRACK_WIDTH:.1f} m corridor and keeps at least {SAFE_MARGIN:.1f} m from either edge by bounding lateral offset to ±{OFFSET_LIMIT:.1f} m."
    DOC.joinpath('methodology.md').write_text(f'''# Methodology and limits

## Geometry source
OpenStreetMap relation {RELATION}, `Circuit de Catalunya GP`, layout tagged `{m['layout']}`. Pit-lane member ways are excluded; the ordered main circuit ways are stitched into a closed loop. Data is projected to a local equirectangular metre grid around its mean coordinate and resampled at {m['spacing_m']:.2f} m. Source response and SHA-256 are recorded in `data/processed/source_file_manifest.csv`.

## Synthetic boundaries and objective
The relation supplies a racing-circuit centerline, not FIA track edges. This experiment assumes a constant track width of {TRACK_WIDTH:.1f} m. A {SAFE_MARGIN:.1f} m safety margin on each side gives an allowable lateral offset of ±{OFFSET_LIMIT:.1f} m from the reference. Candidate coordinates are generated along local normals, so the bound is explicit and machine-checkable. It is a synthetic corridor, not a surveyed boundary.

The objective minimizes mean squared discrete curvature, normalized by reference curvature energy, plus a small second-difference regularizer on lateral offset. It seeks a smoother geometric path within the assumed corridor. The reference is the OSM centerline. No vehicle model, steering limits, tire friction, banking, elevation, camber, racing rules, pit lane, or speed profile is included, so the optimized path is not a claim of the real fastest line and no lap-time estimate is produced.

{PROC_INFO}

## License and attribution
© OpenStreetMap contributors. OpenStreetMap data is available under the Open Database License (ODbL). Source and attribution: https://www.openstreetmap.org/copyright. OSM circuit geometry can be community edited and may not match current FIA surveyed track limits.
''',encoding='utf-8')
    DOC.joinpath('findings.md').write_text(f"# Finding\n\nThe bounded candidate changed mean squared discrete curvature by {m['curvature_energy_change_percent']:.2f}% relative to the OSM reference centerline, while remaining within the assumed ±{OFFSET_LIMIT:.1f} m offset corridor. This describes the selected geometric objective only. It does not predict a time advantage or establish a raceable line. See `../outputs/barcelona_line_optimizer.png` and `../data/processed/optimization_summary.csv`.\n",encoding='utf-8')
if __name__=='__main__':main()
