"""Build bounded, geometry-only line studies for the 2026 calendar venues.

The original Barcelona OSM study is retained. Other outlines come from the
MIT-licensed bacinger/f1-circuits GeoJSON snapshot. No surveyed track edges
or vehicle dynamics are implied.
"""
from pathlib import Path
import csv, hashlib, json, urllib.request
import numpy as np
from scipy.optimize import minimize

ROOT=Path(__file__).resolve().parents[1]
RAW=ROOT/'data/raw/bacinger'
OUT=ROOT/'data/processed/circuits'
URL='https://raw.githubusercontent.com/bacinger/f1-circuits/fda4a2f74728fa033c81ba8d3b628966a4a095d2/'
# Calendar order, using venue rather than event title for the Bahrain GP in Malaysia.
IDS=['au-1953','cn-2004','jp-1962','us-2022','ca-1978','mc-1929','es-1991',
     'at-1969','gb-1948','be-1925','hu-1986','nl-1948','it-1922','es-2026',
     'az-2016','my-1999','sg-2008','us-2012','mx-1962','br-1940','us-2023',
     'qa-2004','ae-2009']
NAMES={'my-1999':'Sepang International Circuit · Bahrain GP in Malaysia',
       'es-1991':'Circuit de Barcelona-Catalunya','es-2026':'Circuito de Madring'}
BOUND=4.5
def fetch():
    RAW.mkdir(parents=True,exist_ok=True)
    files=['f1-circuits.geojson','LICENSE.md']
    for name in files:
        p=RAW/name
        if not p.exists():
            req=urllib.request.Request(URL+name,headers={'User-Agent':'SectorStudioPortfolio/1.0'})
            with urllib.request.urlopen(req,timeout=60) as r:p.write_bytes(r.read())
    return json.loads((RAW/files[0]).read_text(encoding='utf8'))
def curvature(xy):
    u=xy-np.roll(xy,1,axis=0);v=np.roll(xy,-1,axis=0)-xy
    w=u+v
    a=np.maximum(np.linalg.norm(u,axis=1),1e-8)
    b=np.maximum(np.linalg.norm(v,axis=1),1e-8)
    c=np.maximum(np.linalg.norm(w,axis=1),1e-8)
    return 2*(u[:,0]*v[:,1]-u[:,1]*v[:,0])/(a*b*c)
def optimize(xy):
    tangent=np.roll(xy,-1,axis=0)-np.roll(xy,1,axis=0)
    norm=np.linalg.norm(tangent,axis=1)
    if np.any(norm<1e-6):raise ValueError('Degenerate tangent')
    normal=np.column_stack((-tangent[:,1],tangent[:,0]))/norm[:,None]
    scale=max(float(np.mean(curvature(xy)**2)),1e-10)
    n=len(xy)
    def objective(offset):
        p=xy+offset[:,None]*normal
        u=p-np.roll(p,1,axis=0);v=np.roll(p,-1,axis=0)-p;w=u+v
        aa=np.maximum(np.sum(u*u,axis=1),1e-12)
        bb=np.maximum(np.sum(v*v,axis=1),1e-12)
        cc=np.maximum(np.sum(w*w,axis=1),1e-12)
        den=np.sqrt(aa*bb*cc)
        k=2*(u[:,0]*v[:,1]-u[:,1]*v[:,0])/den
        du=2*np.column_stack((v[:,1],-v[:,0]))/den[:,None]-k[:,None]*(u/aa[:,None]+w/cc[:,None])
        dv=2*np.column_stack((-u[:,1],u[:,0]))/den[:,None]-k[:,None]*(v/bb[:,None]+w/cc[:,None])
        gu=2*k[:,None]*du/(n*scale);gv=2*k[:,None]*dv/(n*scale)
        gp=gu-gv-np.roll(gu,-1,axis=0)+np.roll(gv,1,axis=0)
        rough=np.roll(offset,-1)-2*offset+np.roll(offset,1)
        penalty=.004*np.mean(rough**2)/BOUND**2
        gr=2*.004*(np.roll(rough,-1)-2*rough+np.roll(rough,1))/(n*BOUND**2)
        grad=np.sum(gp*normal,axis=1)+gr
        return float(np.mean(k*k)/scale+penalty),grad
    res=minimize(objective,np.zeros(n),jac=True,method='L-BFGS-B',
        bounds=[(-BOUND,BOUND)]*n,options={'maxiter':500,'ftol':1e-9,'maxls':30})
    return xy+res.x[:,None]*normal,res
def project(coords):
    ll=np.asarray(coords,dtype=float)[:,:2]
    if np.linalg.norm(ll[0]-ll[-1])<1e-9:ll=ll[:-1]
    ll=ll[np.r_[True,np.linalg.norm(np.diff(ll,axis=0),axis=1)>1e-12]]
    if len(ll)<30:raise ValueError('Too few coordinates')
    lon0,lat0=ll.mean(axis=0)
    sx=111320*np.cos(np.deg2rad(lat0));sy=110540
    xy=np.column_stack(((ll[:,0]-lon0)*sx,(ll[:,1]-lat0)*sy))
    closed=np.vstack((xy,xy[0]))
    ds=np.linalg.norm(np.diff(closed,axis=0),axis=1)
    if np.any(ds<1e-6):raise ValueError('Duplicate adjacent coordinates')
    cum=np.r_[0,np.cumsum(ds)];length=float(cum[-1])
    n=max(150,round(length/15));dist=np.linspace(0,length,n,endpoint=False)
    xy=np.column_stack([np.interp(dist,cum,closed[:,i]) for i in range(2)])
    return xy,dist,(lon0,lat0,sx,sy),length
def save_rows(path,rows):
    with path.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f);w.writerows(rows)
def read_original():
    proc=ROOT/'data/processed'
    def read(n):
        with (proc/n).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
    a=read('reference_centerline.csv');b=read('optimized_candidate_line.csv')
    return [[float(x['distance_m']),float(x['x_m']),float(x['y_m']),float(y['x_m']),float(y['y_m']),float(y['offset_m'])] for x,y in zip(a,b)]
def main():
    geo=fetch();features={f['properties']['id']:f for f in geo['features']}
    OUT.mkdir(parents=True,exist_ok=True)
    circuits=[];checks=[]
    for id in IDS+[k for k in features if k not in IDS]:
        f=features[id];name=NAMES.get(id,f['properties']['Name'])
        if id=='es-1991':
            line=read_original();source='OpenStreetMap relation 284540 · ODbL';length=line[-1][0]+(line[1][0]-line[0][0]);status='Original OSM study'
            base=np.array([[r[1],r[2]] for r in line]);candidate=np.array([[r[3],r[4]] for r in line])
        else:
            base,dist,(lon0,lat0,sx,sy),length=project(f['geometry']['coordinates'])
            candidate,res=optimize(base);status='Converged' if res.success else 'Iteration limit / review'
            source='bacinger/f1-circuits · MIT'
            offsets=np.linalg.norm(candidate-base,axis=1)
            tangent=np.roll(base,-1,axis=0)-np.roll(base,1,axis=0)
            sign=np.sign(tangent[:,0]*(candidate-base)[:,1]-tangent[:,1]*(candidate-base)[:,0])
            line=[[round(float(d),2),*np.round(a,3).tolist(),*np.round(b,3).tolist(),round(float(o*s),3)]
                  for d,a,b,o,s in zip(dist,base,candidate,offsets,sign)]
        e0=float(np.mean(curvature(base)**2));e1=float(np.mean(curvature(candidate)**2))
        delta=(e1/e0-1)*100
        maxoff=max(abs(r[5]) for r in line)
        if maxoff>BOUND+.002:raise ValueError(f'{id}: offset exceeds bound')
        circuits.append({'id':id,'name':name,'source':source,'length':round(length,1),
                         'status':status,'delta':round(delta,2),'calendar':id in IDS,'line':line})
        save_rows(OUT/(id+'_line.csv'),[['distance_m','reference_x_m','reference_y_m','candidate_x_m','candidate_y_m','offset_m'],*line])
        checks.append([id,name,round(length,1),len(line),round(delta,2),round(maxoff,3),status,source])
        print(id,name,status,round(delta,2),flush=True)
    (ROOT/'data/processed/circuit_dashboard.json').write_text(json.dumps(circuits,separators=(',',':'),ensure_ascii=True),encoding='utf8')
    save_rows(OUT/'quality_summary.csv',[['id','name','length_m','samples','curvature_energy_change_pct','max_offset_m','status','source'],*checks])
    raw=RAW/'f1-circuits.geojson'
    (OUT/'source_manifest.json').write_text(json.dumps({'url':URL+'f1-circuits.geojson','sha256':hashlib.sha256(raw.read_bytes()).hexdigest(),
      'license':'MIT, Copyright (c) 2019-2025 Tomislav Bacinger; see data/raw/bacinger/LICENSE.md',
      'calendar':'https://www.formula1.com/en/racing/2026','width_assumed_m':12,'margin_assumed_m':1.5,
      'limitations':'Community outlines; layouts may differ from current surveyed track limits. Geometry only.'},indent=2),encoding='utf8')
if __name__=='__main__':main()

