"""Extract Rodriguez Fig.2 vector paths using published axis coordinates."""
import fitz
import numpy as np
COLORS={"no_binary":"#fd420f","formation":"#0699f2"}

def extract_density_reference(pdf,output):
    """Fig.3 raster calibration from published ticks, not a simulation fit.

    Hidden overlapping envelope segments are not reconstructed.
    """
    result={}
    with fitz.open(pdf) as doc:
        pix=fitz.Pixmap(doc,doc[13].get_images()[0][0])
        if (pix.width,pix.height)!=(875,737):
            raise ValueError('unexpected Fig.3 raster dimensions')
        rgb=np.frombuffer(pix.samples,dtype=np.uint8).reshape(737,875,pix.n)[:,:,:3]
        r,g,b=np.moveaxis(rgb,-1,0)
        masks=[(r<100)&(g>80)&(g<180)&(b>170),
               (r>200)&(g>30)&(g<150)&(b<60),
               (r>30)&(r<130)&(g>150)&(b>100)&(b<220)]
        for i,mask in enumerate(masks):
            mask[500:,:340]=False
            if i==0:mask[:,440:]=False
            if i==1:mask[:,330:]=False
            points=[(x,np.median(np.flatnonzero(mask[:,x])))
                    for x in range(20,860) if np.any(mask[:,x])]
            p=np.array(points)
            result[f'density{i}']=np.column_stack((10.**((p[:,0]-733)/95.1666667),
                                                   10.**(14-(p[:,1]-40)/38.6666667)))
        clip=fitz.Rect(325,415,568,642)
        with fitz.open() as crop:
            page=crop.new_page(width=clip.width,height=clip.height)
            page.show_pdf_page(page.rect,doc,13,clip=clip)
            crop.save(output/'rodriguez_fig3_original.pdf')
    return result

def extract_reference(pdf,output):
    """Coordinates in PDF points from the ORIGINAL major ticks and panel edges.

    Left x: 0..17.5 at 98.732..391.843. Top y: r=1 at124.371,
    decade spacing22.4577. Bottom symlog: linear below2; first steps0,1,2.
    These are figure-coordinate calibrations, not fits to HydroSim.
    """
    result={}
    with fitz.open(pdf) as doc:
        page=doc[13]
        for name in COLORS:
            paths=[]
            for d in page.get_drawings():
                c=d['color']
                selected=c and ((name=='no_binary' and c[0]>.98 and c[1]<.3) or
                                (name=='formation' and c[0]<.1 and c[1]>.5))
                if not selected or abs(d['rect'].x0-98.732)>.02: continue
                pts=[]
                for item in d['items']:
                    if not pts: pts.append(tuple(item[1]))
                    if item[0]=='l': pts.append(tuple(item[2]))
                    elif item[0]=='c':
                        p0,p1,p2,p3=map(lambda p:np.array(tuple(p)),item[1:])
                        for t in np.linspace(0,1,9)[1:]:
                            pts.append((1-t)**3*p0+3*(1-t)**2*t*p1+3*(1-t)*t*t*p2+t**3*p3)
                    else: raise ValueError('unexpected source path type')
                pts=np.array(pts)
                if pts[-1,0]<370: continue
                time=(pts[:,0]-98.732)*17.5/(391.843-98.732)
                if d['rect'].y0<240:
                    values=10**((124.371-pts[:,1])/22.4577)
                    paths.append(np.column_stack((time,values)))
                elif d['rect'].y0>245:
                    y=pts[:,1]
                    values=np.where(y>=282.339,(299.592-y)/8.6265,2*10**((282.339-y)/15.528))
                    result[name+'_binaries']=np.column_stack((time,np.maximum(0,values)))
            paths.sort(key=lambda a:a[0,1])
            if len(paths)!=7: raise ValueError('expected seven Lagrange-radius paths')
            for i,p in enumerate(paths): result[f'{name}_r{i}']=p
        with fitz.open() as cropped:
            clip=fitz.Rect(65,55,549,326)
            p=cropped.new_page(width=clip.width,height=clip.height)
            p.show_pdf_page(p.rect,doc,13,clip=clip)
            cropped.save(output/'rodriguez_fig2_original.pdf')
    np.savez(output/'reference_vectors.npz',**result)
    return result

