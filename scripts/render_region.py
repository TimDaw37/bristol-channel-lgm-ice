# Bristol Channel and Celtic Sea at the last glacial maximum (26 ka), with the evidence for older glaciation.
# python3 render_region.py WIDTH        -> flat and red-cyan versions
# Ground: GB Relief 100 m grids (LiDAR/GEM-15 land, EMODnet sea floor), shifted to the sea level and isostasy of 26 ka by the
# BRITICE-CHRONO glacio-isostatic palaeotopography. Ice: BRITICE-CHRONO model at 26 ka (surface) and empirical limits 27-24 ka.
# Older glaciations: no limit drawn; BGS 625k mapped glacial deposits and disputed sites shown instead.
import numpy as np, sys, math, json, rasterio, geopandas as gpd
from PIL import Image, ImageDraw, ImageFont
from scipy import ndimage
from shapely.geometry import shape
from pyproj import Transformer
from rasterio.features import rasterize
from rasterio.transform import from_origin
A='/home/claude/ana/'; S='src/'; M=S+'Data S4 BRITICE CHRONO model reconstruction GIS data/'; P5=S+'Data S5 BRITICE CHRONO palaeotopographies and coastlines GIS data/'
E0,E1,N0,N1=40000,370000,0,260000          # BNG frame
W=int(sys.argv[1]); res=(E1-E0)/W; H=round((N1-N0)/res)
# --- ground at 100 m, then resampled to the output grid
GX0,GY0=-20000,1230000
c0,c1=(E0-GX0)//100,(E1-GX0)//100; r0,r1=(GY0-N1)//100,(GY0-N0)//100
L=np.load(A+'bng_100m.npy',mmap_mode='r')[r0:r1,c0:c1].astype(np.float32)
Sb=np.load(A+'bng_sea_100m.npy',mmap_mode='r')[r0:r1,c0:c1].astype(np.float32)
mk=np.load(A+'masks_100m.npz'); land0=mk['land'][r0:r1,c0:c1]; wat0=mk['water'][r0:r1,c0:c1]
G=np.where(land0,L,Sb)
bad=~np.isfinite(G)
if bad.any(): i=ndimage.distance_transform_edt(bad,return_distances=False,return_indices=True); G=G[i[0],i[1]]
def to_out(a,mode=Image.BILINEAR): return np.asarray(Image.fromarray(a.astype(np.float32)).resize((W,H),mode))
G=to_out(G); land0=to_out(land0.astype(np.float32))>0.5; wat0=to_out(wat0.astype(np.float32))>0.5
ee=E0+(np.arange(W)+0.5)*res; nn=N1-(np.arange(H)+0.5)*res; EE,NN=np.meshgrid(ee,nn)
def from_tif(fn,bad=None,order=1):
  r=rasterio.open(fn); a=r.read(1).astype(np.float32); t=r.transform
  if bad is not None: a[bad(a)]=np.nan
  if r.nodata is not None: a[a==r.nodata]=np.nan
  X,Y=(EE,NN) if r.crs.to_epsg()==27700 else Transformer.from_crs(27700,r.crs.to_wkt(),always_xy=True).transform(EE,NN)
  ok=np.isfinite(a); cc=(X-t.c)/t.a-0.5; rr=(Y-t.f)/t.e-0.5
  v=ndimage.map_coordinates(np.where(ok,a,0),[rr,cc],order=order,cval=0); k=ndimage.map_coordinates(ok.astype(np.float32),[rr,cc],order=order,cval=0)
  return np.where(k>0.25,v/np.maximum(k,1e-6),np.nan).astype(np.float32)
# relative sea-level and isostatic shift at 26 ka: palaeotopography minus present-day topography of the same model (0 ka grid),
# smoothed; added to the 100 m ground so the palaeo shoreline keeps present-day detail.
PT26=from_tif(P5+'26_PT_500m.tif',lambda a:a>30000); PT0=from_tif(P5+'1_PT_500m.tif',lambda a:(a>30000)|(a<-30000))
shift=PT26-PT0; bad=~np.isfinite(shift)
if bad.any(): i=ndimage.distance_transform_edt(bad,return_distances=False,return_indices=True); shift=shift[i[0],i[1]]
shift=ndimage.gaussian_filter(shift,3000/res)
Zp=G+shift                                     # ground elevation relative to the sea level of 26 ka
pland=Zp>0
# model ice at 26 ka
mr=rasterio.open(M+'final_mask_26ka.tif'); mm=mr.read(1)
def ice_frac(v):
  t=mr.transform; cc=(EE-t.c)/t.a-0.5; rr=(NN-t.f)/t.e-0.5
  return ndimage.gaussian_filter(ndimage.map_coordinates((mm==v).astype(np.float32),[rr,cc],order=1,cval=0),1.2*2548/res)
gr=ice_frac(2); fl=ice_frac(3); ice=(gr+fl)>0.5; shelf=ice&(fl>gr)
US=from_tif(M+'final_usurf_26ka.tif',lambda a:(a>1e30)|(a<-1e4)); bad=~np.isfinite(US)
if bad.any(): i=ndimage.distance_transform_edt(bad,return_distances=False,return_indices=True); US=US[i[0],i[1]]
US=ndimage.gaussian_filter(US,0.8*2548/res)
Z=np.where(ice,np.maximum(US,Zp),Zp).astype(np.float32)
# --- colour
def shade(Zs,ex):
  gy,gx=np.gradient(Zs); p=gx/res*ex; q=-gy/res*ex; sl=np.arctan(np.hypot(p,q)); asp=np.arctan2(q,-p)
  def hs(az,alt):
    az=math.radians(360-az+90); alt=math.radians(alt)
    return np.clip(np.sin(alt)*np.cos(sl)+np.cos(alt)*np.sin(sl)*np.cos(az-asp),0,1).astype(np.float32)
  return (0.5*hs(315,40)+0.2*hs(270,40)+0.2*hs(0,40)+0.1*hs(225,40))[...,None]
ex=max(1.5,2.5*res/100); shG=shade(G,ex); shI=shade(US,ex*3)
LAND=[(-5,(120,150,110)),(0,(132,165,118)),(50,(160,185,130)),(150,(205,205,150)),(300,(215,190,140)),(500,(190,155,115)),(800,(165,135,115))]
BATHY=[(-2000,(38,66,112)),(-1000,(52,88,140)),(-500,(70,114,166)),(-200,(92,140,186)),(-100,(116,162,200)),(-60,(138,180,212)),(-30,(162,198,222)),(-10,(184,212,228)),(0,(200,222,232))]
def ramp(h,st): return np.stack([np.interp(h,[s[0] for s in st],[s[1][c] for s in st]).astype(np.float32) for c in range(3)],-1)
SAND=np.array([226,214,176],np.float32)
img=ramp(np.maximum(G,0),LAND)*(0.35+0.85*shG)
ex_=pland&~land0; img[ex_]=(ramp(np.maximum(Zp,0),LAND)*0.55+SAND*0.45)[ex_]*(0.45+0.65*shG[ex_])
sea=~pland; img[sea]=(ramp(np.minimum(Zp,0),BATHY)*(0.62+0.45*shG))[sea]
img[land0&wat0&~ice]=np.array([196,218,230],np.float32)
ICE=[(0,(214,226,236)),(500,(228,236,243)),(1000,(240,245,250)),(1500,(250,252,254))]
ic=ramp(US,ICE)*(0.72+0.36*shI); img[ice]=ic[ice]
img[shelf]=np.array([205,218,230],np.float32)*(0.85+0.2*shG[shelf])
lev=np.floor(np.where(ice,US,-1)/200)
cn=ice&((lev!=np.roll(lev,1,0))|(lev!=np.roll(lev,1,1)))&np.roll(ice,1,0)&np.roll(ice,1,1)&(US>=150)
img[cn]=img[cn]*0.55+np.array([90,120,150],np.float32)*0.45
ce=land0&~ndimage.binary_erosion(land0); img[ce&~ice]=img[ce&~ice]*0.45+np.array([40,50,60],np.float32)*0.55
img[ce&ice]=img[ce&ice]*0.6+np.array([95,115,135],np.float32)*0.4
pe=sea&ndimage.binary_dilation(pland)&~ice; img[pe]=img[pe]*0.6+np.array([150,120,70],np.float32)*0.4
ie=ice&~ndimage.binary_erosion(ice); img[ie]=img[ie]*0.5+np.array([70,95,120],np.float32)*0.5
# BGS mapped glacial deposits (all ages): hatched purple-brown
T=from_origin(E0,N1,res,res)
bgs=json.load(open(S+'bgs_sup_sw.json'))['features']
to27700=Transformer.from_crs(4326,27700,always_xy=True)
from shapely.ops import transform as stx
dep=[stx(lambda x,y,z=None:to27700.transform(x,y),shape(f['geometry'])) for f in bgs if f['properties']['lex_d'] in ('TILL','GLACIAL SAND AND GRAVEL')]
gd=rasterize(((g,1) for g in dep),out_shape=(H,W),transform=T,fill=0,dtype='uint8').astype(bool)
hatch=((np.arange(H)[:,None]+np.arange(W)[None,:])%max(4,int(6*W/3300)))<max(1,int(2*W/3300))
wgt=np.where(ice,0.5,1.0)[...,None]    # lighter where the deposits lie under the 26 ka ice
m1=gd; img[m1]=img[m1]*(1-0.2*wgt[m1])+np.array([150,90,120],np.float32)*0.2*wgt[m1]
m2=gd&hatch; img[m2]=img[m2]*(1-0.6*wgt[m2])+np.array([120,50,95],np.float32)*0.6*wgt[m2]
gde=gd&~ndimage.binary_erosion(gd); img[gde]=img[gde]*(1-0.7*wgt[gde])+np.array([120,50,95],np.float32)*0.7*wgt[gde]
img=np.clip(img,0,255); flat=img.copy()
# --- red-cyan
DL=np.array([0.4561,-0.0400822,-0.0152161,0.500484,-0.0378246,-0.0205971,0.176381,-0.0157589,-0.00546856],np.float32).reshape(3,3)
DR=np.array([-0.0434706,0.378476,-0.0721527,-0.0879388,0.73364,-0.112961,-0.00155529,-0.0184503,1.2264],np.float32).reshape(3,3)
Dmax=0.02*W; Zs=ndimage.gaussian_filter(Z,1.0)
half=0.5*np.where(Zs>0,Dmax*np.tanh(Zs/900.0),0.45*Dmax*np.tanh(Zs/300.0)).astype(np.float32)
for x in range(1,W): half[:,x]=np.clip(half[:,x],half[:,x-1]-0.75,half[:,x-1]+0.75)
for x in range(W-2,-1,-1): half[:,x]=np.clip(half[:,x],half[:,x+1]-0.75,half[:,x+1]+0.75)
yy,xx=np.mgrid[0:H,0:W].astype(np.float32); xl=xx-half; xr=xx+half; o=(xl<0)|(xl>W-1)|(xr<0)|(xr>W-1); xl[o]=xx[o]; xr[o]=xx[o]
src=img/255.0; Lc=np.empty_like(src); Rc=np.empty_like(src)
for k in range(3):
  Lc[...,k]=ndimage.map_coordinates(src[...,k],[yy,xl],order=1,mode='nearest'); Rc[...,k]=ndimage.map_coordinates(src[...,k],[yy,xr],order=1,mode='nearest')
ana=np.clip((Lc@DL+Rc@DR)*255,0,255); del Lc,Rc,src
print('max disparity %.1f px; model ice surface in frame %.0f-%.0f m'%(float(2*np.abs(half).max()),float(US[ice].min()),float(US[ice].max())))
# --- annotation
SITES=[('Isles of Scilly',-6.29,49.965,'Till and moraines on the northern islands: the southern limit of the last ice sheet, dated 25.3–24.5 ka'),
       ('Lundy',-4.67,51.18,'Glacially scoured granite with cosmogenic exposure ages of c. 35–40 ka, argued to show a Devensian glaciation'),
       ('Fremington',-4.115,51.064,'Fremington Clay and mapped till; age (Anglian or younger) and origin (glacial or fluvial–periglacial) disputed'),
       ('Croyde–Saunton',-4.224,51.113,'Erratic boulders on the raised beach platform; source and mode of transport disputed'),
       ('Paviland',-4.256,51.551,'Paviland moraine, Gower: Late Devensian limit or Middle Pleistocene, disputed'),
       ('Kenn and Clevedon',-2.84,51.415,'Tills of uncertain age and source')]
def finish(arr,anaglyph):
  im=Image.fromarray(arr.astype(np.uint8)).convert('RGBA'); d=ImageDraw.Draw(im); s=W/3300
  F='/usr/share/fonts/truetype/dejavu/'; ink=(40,50,60)
  fT=ImageFont.truetype(F+'DejaVuSerif-Bold.ttf',max(18,int(64*s))); fS=ImageFont.truetype(F+'DejaVuSans.ttf',max(11,int(30*s))); fC=ImageFont.truetype(F+'DejaVuSans.ttf',max(10,int(24*s))); fL=ImageFont.truetype(F+'DejaVuSans-Bold.ttf',max(10,int(26*s)))
  pad=max(8,int(22*s))
  def px(e,n): return ((e-E0)/res,(N1-n)/res)
  # empirical limits, optimum 27-24 ka, and 26 ka maximum (dashed)
  STY={27:((120,140,160),2),26:((40,70,110),4),25:((90,110,160),2),24:((150,160,190),2)}
  def rings(fn):
    g=gpd.read_file(fn).to_crs(27700).clip((E0,N0,E1,N1))
    for geom in g.geometry:
      for pg in (geom.geoms if hasattr(geom,'geoms') else [geom]):
        if pg.geom_type!='Polygon': continue
        for ring in [pg.exterior]+list(pg.interiors):
          if ring.length>8000: yield [px(x,y) for x,y in ring.coords]
  base=S+'Data S3 BRITICE CHRONO empirical reconstruction GIS data/'
  def dashed(pts,col,w,dash,gap):
    acc=0; on=True
    for (x1,y1),(x2,y2) in zip(pts[:-1],pts[1:]):
      Ls=math.hypot(x2-x1,y2-y1); t=0
      while t<Ls:
        seg=min((dash if on else gap)-acc,Ls-t); xa,ya=x1+(x2-x1)*t/Ls,y1+(y2-y1)*t/Ls; xb,yb=x1+(x2-x1)*(t+seg)/Ls,y1+(y2-y1)*(t+seg)/Ls
        if on: d.line([(xa,ya),(xb,yb)],fill=col,width=w)
        t+=seg; acc+=seg
        if acc>=(dash if on else gap)-1e-6: acc=0; on=not on
  for t in (27,25,24,26):
    col,w=STY[t]
    for pts in rings(base+f'Optimum/{t}ka_opt_S2.shp'): d.line(pts,fill=col+(255,),width=max(1,round(w*s)),joint='curve')
  for pts in rings(base+'max/26ka_max.shp'): dashed(pts,(40,70,110,255),max(1,round(2*s)),18*s,12*s)
  # sites
  tr=Transformer.from_crs(4326,27700,always_xy=True)
  for nm,lo,la,_ in SITES:
    e,n=tr.transform(lo,la); x,y=px(e,n); r_=max(3,8*s)
    d.ellipse([x-r_,y-r_,x+r_,y+r_],fill=(255,255,255,255),outline=(120,50,95,255),width=max(1,round(3*s)))
    tw=d.textlength(nm,font=fL); lx=x+r_*1.6; ly=y-fL.size*0.6
    if lx+tw>W-pad: lx=x-r_*1.6-tw
    d.rectangle([lx-3,ly-1,lx+tw+3,ly+fL.size*1.15],fill=(255,255,255,190)); d.text((lx,ly),nm,font=fL,fill=(90,30,70))
  # scale bar
  bx,by=px(E1-130000,N0+12000); Lb=50000/res; bh=max(3,int(9*s))
  d.rectangle([bx-pad*0.5,by-pad*0.5,bx+Lb+pad*0.5+fC.size*2.5,by+bh+fC.size*1.9],fill=(246,248,249,215))
  for i in range(4): d.rectangle([bx+i*Lb/4,by,bx+(i+1)*Lb/4,by+bh],fill=ink if i%2==0 else (255,255,255),outline=ink,width=1)
  for t_,x_ in [('0',bx),('25',bx+Lb/2),('50 km',bx+Lb)]: d.text((x_,by+bh+fC.size*0.25),t_,font=fC,fill=ink,anchor='ma' if t_!='50 km' else 'la')
  # panel, bottom left (Western Approaches)
  x0,y0=pad*1.5,H*0.46; x1=x0+W*0.34; tw=x1-x0-pad
  def wrap(t,font,width=tw):
    out=[];cur=''
    for wd in t.split():
      if d.textlength((cur+' '+wd).strip(),font=font)>width: out.append(cur); cur=wd
      else: cur=(cur+' '+wd).strip()
    return out+[cur]
  T=wrap('Ice in the Bristol Channel and Celtic Sea',fT)
  sub=('Last glaciation: the Irish Sea ice stream at its furthest south, 26 ka, from the BRITICE-CHRONO reconstruction (Clark et al. 2022): '
       'modelled ice surface, empirical limits 27–24 ka, and the land and sea level of 26 ka. '
       'Older glaciations: no limit is drawn. Published views range from ice reaching the north Devon and Cornish coasts (traditionally Wolstonian; Mitchell 1960, Stephens 1966) '
       'to no widespread evidence for it (Lee & Roberson 2025). Mapped glacial deposits (BGS) and disputed sites are shown instead.')
  if anaglyph: sub+=' Red–cyan 3D: red lens over the left eye; sea level of 26 ka at the screen, heights compressed.'
  S_=wrap(sub,fS)
  items=[('ice','Modelled ice at 26 ka, surface contours every 200 m'),('l26','Empirical limit at 26 ka, optimum (solid) and maximum (dashed)'),
         ('lx','Optimum limits at 27, 25 and 24 ka (advance and retreat)'),('exp','Land exposed at 26 ka'),('dep','Mapped till and glacial sand and gravel, all ages (BGS 1:625k)'),
         ('site','Site with disputed glacial evidence (see caption)'),('coast','Present coastline')]
  def lay(dr):
    y=y0
    for l in T:
      if dr: dr.text((x0,y),l,font=fT,fill=ink)
      y+=fT.size*1.2
    y+=fS.size*0.3
    for l in S_:
      if dr: dr.text((x0,y),l,font=fS,fill=ink)
      y+=fS.size*1.3
    y+=fS.size*0.6; sw=fC.size*2.2
    for kind,txt in items:
      ls=wrap(txt,fC,tw-sw*1.35)
      if dr:
        yc=y+fC.size*0.55
        if kind=='ice': dr.rectangle([x0,y,x0+sw,y+fC.size*1.1],fill=(236,242,247),outline=(70,95,120),width=max(1,round(2*s)))
        elif kind=='l26':
          dr.line([(x0,yc-3*s),(x0+sw,yc-3*s)],fill=(40,70,110),width=max(1,round(4*s)))
          for k in range(3): dr.line([(x0+k*sw/3,yc+5*s),(x0+k*sw/3+sw/5,yc+5*s)],fill=(40,70,110),width=max(1,round(2*s)))
        elif kind=='lx':
          for j,(t_) in enumerate((27,25,24)): dr.line([(x0,yc-6*s+6*s*j),(x0+sw,yc-6*s+6*s*j)],fill=STY[t_][0],width=max(1,round(2*s)))
        elif kind=='exp': dr.rectangle([x0,y,x0+sw,y+fC.size*1.1],fill=(205,200,160),outline=ink,width=1)
        elif kind=='dep':
          dr.rectangle([x0,y,x0+sw,y+fC.size*1.1],fill=(200,170,185),outline=(120,50,95),width=max(1,round(2*s)))
          for k in range(0,int(sw),max(4,int(8*s))): dr.line([(x0+k,y+fC.size*1.1),(x0+min(sw,k+fC.size*1.1),y)],fill=(120,50,95),width=1)
        elif kind=='site': r_=max(3,8*s); dr.ellipse([x0+sw/2-r_,yc-r_,x0+sw/2+r_,yc+r_],fill=(255,255,255),outline=(120,50,95),width=max(1,round(3*s)))
        else: dr.line([(x0,yc),(x0+sw,yc)],fill=(40,50,60),width=max(1,round(2*s)))
        for i,l in enumerate(ls): dr.text((x0+sw*1.35,y+i*fC.size*1.25),l,font=fC,fill=ink)
      y+=max(len(ls),1)*fC.size*1.25+fC.size*0.45
    return y
  ye=lay(None); box=Image.new('RGBA',im.size,(0,0,0,0)); ImageDraw.Draw(box).rectangle([x0-pad,y0-pad,x1,ye+pad*0.4],fill=(246,248,249,232))
  im=Image.alpha_composite(im,box); lay(ImageDraw.Draw(im))
  notes=' '.join(f'{nm}: {txt}.' for nm,_,_,txt in SITES)
  cred=('Sites. '+notes+' Sources: Scourse 1991 and Chiverrell et al. 2021 (Scilly); Rolfe et al. 2014 (Lundy); Campbell et al. 1998, Geological Conservation Review 14 (north Devon); '
        'Lee & Roberson 2025, Proc. Geol. Assoc. 136, 101087 (onshore limits of preserved evidence). '
        'Ice and palaeotopography: Clark, C.D., Ely, J.C., Fabel, D. & Bradley, S.L. 2022, BRITICE-CHRONO maps and GIS data, PANGAEA, doi:10.1594/PANGAEA.945729, CC BY 4.0; Clark et al. 2022, Boreas 51, 699–758; '
        'model ice on a 2.5 km grid, palaeotopography 500 m, applied as a smoothed shift to the 100 m ground. Glacial deposits: BGS Geology 625k (superficial), contains British Geological Survey materials © UKRI 2026. '
        'Ground: LiDAR DTMs of the Environment Agency and Welsh Government (OGL v3.0), GEM-15 (Google, CC BY 4.0), EMODnet Digital Bathymetry DTM 2024 (CC BY 4.0), coast OS Open Zoomstack (© Crown copyright 2026). '
        + ('Red–cyan anaglyph by the LiDAR Lens method, colour matrices of Dubois (2001). ' if anaglyph else '')
        + 'British National Grid. Map: Tim Daw, sarsen.org, CC BY 4.0.')
  cl=wrap(cred,fC,W-2*pad); fh=int(pad*1.6+len(cl)*fC.size*1.3)
  cv=Image.new('RGBA',(W,H+fh),(246,248,249,255)); cv.paste(im,(0,0)); im=cv; dd=ImageDraw.Draw(im); y=H+pad*0.8
  for l in cl: dd.text((pad,y),l,font=fC,fill=ink); y+=fC.size*1.3
  im=im.convert('RGB'); out=f'out/bristol-channel-ice-26ka{"-red-cyan" if anaglyph else ""}-{W}px'
  im.save(out+'.png'); im.save(out+'.jpg',quality=90,subsampling=0); print(out,im.size,round(res))
import os; os.makedirs('out',exist_ok=True)
finish(flat,False); finish(ana,True)
