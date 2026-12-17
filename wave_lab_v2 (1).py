"""WaveLab — interactive water-surface image analysis."""
import tkinter as tk
from tkinter import ttk, filedialog, messagebox
from pathlib import Path
import csv
import numpy as np
import cv2
from scipy.ndimage import maximum_filter
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.patches import Ellipse, Circle

BG='#101827'; PANEL='#182437'; INK='#e7edf5'; MUTED='#9aacc2'; ACCENT='#45d3bd'

def analyze(image, points, roi=.65, small=.015, large=.15, distance=.10, threshold=.9, polarity='Dark'):
    ellipse=cv2.fitEllipse(np.asarray(points,np.float32))
    (cx,cy),(d1,d2),angle=ellipse
    if min(d1,d2)<10 or max(d1,d2)/min(d1,d2)>5:
        raise ValueError('Select points around the entire inner rim.')
    R=450; t=np.deg2rad(angle); c,s=np.cos(t),np.sin(t)
    A=np.diag([2*R/d1,2*R/d2])@np.array([[c,s],[-s,c]])
    M=np.column_stack([A,np.array([R,R])-A@np.array([cx,cy])])
    corrected=cv2.warpAffine(image,M,(2*R+1,2*R+1),flags=cv2.INTER_LINEAR)
    gray=cv2.cvtColor(corrected,cv2.COLOR_RGB2GRAY).astype(np.float32)
    y,x=np.indices(gray.shape); mask=np.hypot(x-R,y-R)<roi*R
    # Replicate the closest interior values outside the water disk before filtering.
    from scipy.ndimage import distance_transform_edt
    disk=np.hypot(x-R,y-R)<=.97*R
    ix=distance_transform_edt(~disk,return_distances=False,return_indices=True)
    gray=gray[tuple(ix)]
    smooth=cv2.GaussianBlur(gray,(0,0),small*R)
    hp=smooth-cv2.GaussianBlur(gray,(0,0),large*R)
    response=-hp if polarity=='Dark' else hp
    if polarity=='Both': response=np.abs(hp)
    z=(response-response[mask].mean())/(response[mask].std()+1e-8)
    z[~mask]=-np.inf
    d=max(1,int(distance*R)); local=maximum_filter(z,size=2*d+1)
    coords=np.argwhere(mask & (z==local) & (z>threshold))
    peaks=[]
    for yy,xx in sorted(coords,key=lambda p:z[tuple(p)],reverse=True):
        if all(np.hypot(xx-px,yy-py)>=d for px,py in peaks): peaks.append((int(xx),int(yy)))
    inv=cv2.invertAffineTransform(M)
    original=[inv@np.array([xx,yy,1]) for xx,yy in peaks]
    polar=cv2.warpPolar(hp,(300,720),(R,R),roi*R,cv2.WARP_POLAR_LINEAR|cv2.INTER_LINEAR)
    polar-=polar.mean(axis=0,keepdims=True)
    band=polar[:,20:]; power=np.abs(np.fft.rfft(band,axis=0))**2
    total=power[1:].sum(axis=0); good=total>max(1e-10,total.max()*1e-4)
    spec=np.mean(power[:,good]/total[good],axis=1) if good.any() else np.zeros(power.shape[0]); spec[0]=0
    m=int(np.argmax(spec[1:])+1) if spec.max()>0 else None
    return dict(ellipse=ellipse,R=R,corrected=corrected,hp=hp,mask=mask,peaks=peaks,original=original,polar=polar,spec=spec,m=m,roi=roi,ratio=min(d1,d2)/max(d1,d2))

def detect_rim(image, centre):
    """Hough circle seed, followed by robust inner-rim ellipse fitting."""
    h,w=image.shape[:2]; scale=min(1.,850/max(h,w))
    g=cv2.cvtColor(image,cv2.COLOR_RGB2GRAY)
    g=cv2.resize(g,None,fx=scale,fy=scale,interpolation=cv2.INTER_AREA)
    g=cv2.GaussianBlur(g,(5,5),1.2)
    cx,cy=np.asarray(centre)*scale; h,w=g.shape
    limit=min(cx,cy,w-1-cx,h-1-cy)
    if limit<35: raise ValueError('Click nearer the centre of the water surface.')
    circles=cv2.HoughCircles(g,cv2.HOUGH_GRADIENT,dp=1.2,minDist=20,
        param1=100,param2=30,minRadius=max(15,int(.35*limit)),maxRadius=int(1.15*limit))
    if circles is None: raise ValueError('No circle found. Please mark the inner rim manually.')
    candidates=[c for c in circles[0] if np.hypot(c[0]-cx,c[1]-cy)<.25*c[2]]
    if not candidates: raise ValueError('No circle near the selected centre. Try another centre or manual mode.')
    # Prefer strong Hough candidates near the selected centre.
    x0,y0,r0=min(enumerate(candidates),key=lambda q: q[0]*.035+np.hypot(q[1][0]-cx,q[1][1]-cy)/q[1][2])[1]
    # Search for a coherent elliptical rim using radial gradient evidence.
    angles=np.linspace(0,2*np.pi,360,endpoint=False)
    radii=np.linspace(.60*r0,1.22*r0,220)
    mx=(cx+np.cos(angles)[:,None]*radii).astype(np.float32)
    my=(cy+np.sin(angles)[:,None]*radii).astype(np.float32)
    gx=cv2.Sobel(g,cv2.CV_32F,1,0,ksize=3); gy=cv2.Sobel(g,cv2.CV_32F,0,1,ksize=3)
    grad=np.abs(cv2.remap(gx,mx,my,cv2.INTER_LINEAR)*np.cos(angles)[:,None]+cv2.remap(gy,mx,my,cv2.INTER_LINEAR)*np.sin(angles)[:,None])
    valid=(mx>=2)&(mx<w-2)&(my>=2)&(my<h-2)
    grad*=valid
    # Fit several concentric candidate edges; favor continuous supported inner rim.
    best=None
    for factor in [.78,.86,.94,1.02,1.10]:
        expected=np.full(len(angles),factor*r0)
        for _ in range(4):
            weight=np.exp(-.5*((radii[None,:]-expected[:,None])/(.065*r0))**2)
            ids=np.argmax(grad*weight,axis=1); rr=radii[ids]
            pts=np.column_stack([cx+rr*np.cos(angles),cy+rr*np.sin(angles)]).astype(np.float32)
            ellipse=cv2.fitEllipse(pts)
            (ex,ey),(d1,d2),ang=ellipse
            if min(d1,d2)<.9*r0 or max(d1,d2)>2.6*r0 or min(d1,d2)/max(d1,d2)<.55: break
            if np.hypot(ex-cx,ey-cy)>.18*r0: break
            t=np.deg2rad(ang); u=np.cos(angles-t); v=np.sin(angles-t)
            dx=(cx-ex)*np.cos(t)+(cy-ey)*np.sin(t); dy=-(cx-ex)*np.sin(t)+(cy-ey)*np.cos(t)
            a,b=d1/2,d2/2; aa=(u/a)**2+(v/b)**2; bb=2*(dx*u/a**2+dy*v/b**2); cc=(dx/a)**2+(dy/b)**2-1
            expected=(-bb+np.sqrt(np.maximum(0,bb*bb-4*aa*cc)))/(2*aa)
        else:
            idx=np.argmin(abs(radii[None,:]-expected[:,None]),axis=1)
            # evaluate nearby gradient and consistency across the circumference
            near=abs(radii[None,:]-expected[:,None])<.018*r0
            evidence=np.max(grad*near,axis=1)
            score=np.median(evidence)+.30*np.percentile(evidence,25)
            if best is None or score>best[0]: best=(score,ellipse)
    if best is None: raise ValueError('Could not fit a stable ellipse. Use manual rim selection.')
    _,((ex,ey),(d1,d2),ang)=best
    t=np.deg2rad(ang); q=np.linspace(0,2*np.pi,16,endpoint=False)
    xx=d1/2*np.cos(q); yy=d2/2*np.sin(q)
    pts=np.column_stack([ex+xx*np.cos(t)-yy*np.sin(t),ey+xx*np.sin(t)+yy*np.cos(t)])/scale
    return pts.tolist()

class App:
    def __init__(self,root):
        self.root=root; root.title('WaveLab | Surface pattern analysis'); root.geometry('1280x900'); root.minsize(960,800); root.configure(bg=BG)
        self.image=None; self.points=[]; self.result=None; self.path=None; self.centre=None; self.select_centre=False
        style=ttk.Style(); style.theme_use('clam'); style.configure('TFrame',background=BG); style.configure('Side.TFrame',background=PANEL); style.configure('TLabel',background=PANEL,foreground=INK,font=('Arial',10)); style.configure('TButton',font=('Arial',10,'bold'),padding=9,background='#293b50',foreground=INK); style.map('TButton',background=[('active','#39536b')]); style.configure('Accent.TButton',background=ACCENT,foreground=BG); style.map('Accent.TButton',background=[('active','#76e5d4')]); style.configure('TScale',background=PANEL,troughcolor='#34465b'); style.configure('TCombobox',padding=5)
        header=tk.Frame(root,bg=BG); header.pack(fill='x',padx=24,pady=(18,12)); tk.Label(header,text='WaveLab',font=('Arial',27,'bold'),fg=INK,bg=BG).pack(side='left'); tk.Label(header,text='  /  WATER SURFACE ANALYSIS',font=('Arial',10,'bold'),fg=ACCENT,bg=BG).pack(side='left',pady=8)
        main=ttk.Frame(root); main.pack(fill='both',expand=True,padx=20,pady=(0,12)); side=ttk.Frame(main,style='Side.TFrame',padding=16,width=260); side.pack(side='left',fill='y'); side.pack_propagate(False); right=ttk.Frame(main); right.pack(side='left',fill='both',expand=True,padx=(12,0))
        self.side=side
        self.label('01  ·  IMAGE',bold=True); ttk.Button(side,text='Open photograph',command=self.open,style='Accent.TButton').pack(fill='x',pady=(5,7)); self.filename=self.label('No image loaded',color=MUTED,wrap=220)
        self.label('02  ·  INNER RIM',bold=True,pady=(15,4)); self.label('Auto: select centre, then detect rim. Or click 8–12 points manually.',color=MUTED,wrap=220); ttk.Button(side,text='Select centre',command=self.centre_mode).pack(fill='x',pady=(4,3)); ttk.Button(side,text='Auto detect rim (Hough)',command=self.auto_rim,style='Accent.TButton').pack(fill='x',pady=(0,3)); self.count=self.label('0 points selected',color=ACCENT,pady=(5,4)); buttons=ttk.Frame(side,style='Side.TFrame'); buttons.pack(fill='x'); ttk.Button(buttons,text='Undo',command=self.undo).pack(side='left',fill='x',expand=True); ttk.Button(buttons,text='Reset',command=self.reset).pack(side='left',fill='x',expand=True,padx=(5,0))
        self.label('03  ·  DETECTION',bold=True,pady=(15,5)); self.vars={}
        for key,title,val,lo,hi in [('roi','Analysis radius',.65,.2,.9),('small','Noise smoothing',.015,.004,.05),('large','Background scale',.15,.06,.30),('distance','Minimum spacing',.10,.025,.25),('threshold','Detection threshold',.9,.2,3)]:
            v=tk.DoubleVar(value=val); self.vars[key]=v; row=ttk.Frame(side,style='Side.TFrame'); row.pack(fill='x'); ttk.Label(row,text=title).pack(side='left'); num=ttk.Label(row,text=f'{val:.3f}'); num.pack(side='right'); ttk.Scale(side,from_=lo,to=hi,variable=v,command=lambda a,l=num:l.configure(text=f'{float(a):.3f}')).pack(fill='x',pady=(0,4))
        self.polarity=tk.StringVar(value='Dark'); ttk.Combobox(side,textvariable=self.polarity,values=['Dark','Bright','Both'],state='readonly').pack(fill='x',pady=5)
        ttk.Button(side,text='Run analysis',style='Accent.TButton',command=self.run).pack(fill='x',pady=(8,5)); ttk.Button(side,text='Export PNG + CSV',command=self.export).pack(fill='x')
        metrics=tk.Frame(right,bg=BG); metrics.pack(fill='x',pady=(0,10)); self.metrics=[]
        for title in ['DETECTED PEAKS  N','AZIMUTHAL MODE  m','ELLIPSE RATIO  b/a']:
            card=tk.Frame(metrics,bg=PANEL,padx=15,pady=10); card.pack(side='left',fill='x',expand=True,padx=(0,7)); tk.Label(card,text=title,bg=PANEL,fg=MUTED,font=('Arial',9,'bold')).pack(anchor='w'); value=tk.Label(card,text='—',bg=PANEL,fg=ACCENT,font=('Arial',25,'bold')); value.pack(anchor='w'); self.metrics.append(value)
        self.fig=Figure(figsize=(10,6),facecolor=BG,layout='constrained'); self.canvas=FigureCanvasTkAgg(self.fig,master=right); self.canvas.get_tk_widget().pack(fill='both',expand=True); self.canvas.mpl_connect('button_press_event',self.click)
        self.status=tk.Label(root,text='Open a photograph to begin.',bg=BG,fg=MUTED,anchor='w',font=('Arial',10)); self.status.pack(fill='x',padx=24,pady=(0,10)); self.draw()
    def label(self,text,bold=False,color=INK,wrap=0,pady=0):
        l=tk.Label(self.side,text=text,bg=PANEL,fg=color,font=('Arial',10,'bold' if bold else 'normal'),wraplength=wrap,justify='left',anchor='w'); l.pack(fill='x',pady=pady); return l
    def invalidate(self):
        self.result=None
        for l in self.metrics:l.configure(text='—')
    def open(self):
        p=filedialog.askopenfilename(filetypes=[('Images','*.jpg *.jpeg *.png *.tif *.tiff *.bmp'),('All files','*')]);
        if not p:return
        im=cv2.imread(p)
        if im is None:messagebox.showerror('Image error','Cannot read this photograph.');return
        self.image=cv2.cvtColor(im,cv2.COLOR_BGR2RGB); self.path=Path(p); self.filename.configure(text=self.path.name); self.reset(); self.status.configure(text='Mark the inner rim, then run analysis.')
    def reset(self):self.points=[]; self.centre=None; self.select_centre=False; self.invalidate(); self.draw()
    def centre_mode(self):
        if self.image is None: return
        self.select_centre=True; self.status.configure(text='Click the approximate centre of the water surface on the original photograph.')
    def auto_rim(self):
        if self.image is None: return
        if self.centre is None:
            self.centre_mode(); self.status.configure(text='Click the centre first, then press Auto detect rim (Hough).'); return
        try:
            points=detect_rim(self.image,self.centre)
        except Exception as e:
            messagebox.showwarning('Automatic rim detection',str(e)); return
        self.points=points; self.invalidate(); self.draw()
        self.status.configure(text='Automatic ellipse fitted. Check the green rim; reset and mark manually if incorrect.')
    def undo(self):
        if self.points:self.points.pop();self.invalidate();self.draw()
    def click(self,event):
        if self.image is None or event.inaxes is not self.original_ax or event.xdata is None or event.button!=1:return
        if self.select_centre:
            self.centre=(event.xdata,event.ydata); self.select_centre=False; self.status.configure(text='Centre selected. Press Auto detect rim (Hough), or mark rim points manually.'); self.draw(); return
        self.points.append((event.xdata,event.ydata));self.invalidate();self.draw()
    def run(self):
        if self.image is None or len(self.points)<5:messagebox.showinfo('Select rim','Open an image and mark at least five rim points.');return
        try:self.result=analyze(self.image,self.points,**{k:v.get() for k,v in self.vars.items()},polarity=self.polarity.get())
        except Exception as e:messagebox.showerror('Analysis error',str(e));return
        r=self.result
        for label,value in zip(self.metrics,[len(r['peaks']),r['m'] if r['m'] is not None else '—',f"{r['ratio']:.3f}"]):label.configure(text=str(value))
        self.status.configure(text='Analysis complete · N counts optical extrema; m measures angular intensity symmetry.');self.draw()
    def draw(self):
        self.count.configure(text=f'{len(self.points)} points selected'); self.fig.clear(); axes=self.fig.subplots(2,3); self.original_ax=axes[0,0]
        titles=['01  Original / rim','02  Corrected surface','03  Detected peaks','04  Filtered intensity','05  Polar map','06  Angular spectrum']
        for a,t in zip(axes.flat,titles):
            a.set_facecolor(PANEL);a.set_title(t,loc='left',color=INK,fontsize=10,pad=8);a.tick_params(colors=MUTED,labelsize=8);a.xaxis.label.set_color(MUTED);a.yaxis.label.set_color(MUTED)
            for spine in a.spines.values():spine.set_color('#34465b')
            a.set_xticks([]);a.set_yticks([])
        a=self.original_ax
        if self.image is not None:
            a.imshow(self.image)
            if self.centre is not None: a.scatter(*self.centre,marker='+',s=110,c='#ffce73',linewidths=2)
            if self.points:
                x,y=np.array(self.points).T;a.scatter(x,y,c=ACCENT,s=15)
            if len(self.points)>=5:
                try:
                    (cx,cy),(w,h),ang=cv2.fitEllipse(np.array(self.points,np.float32));a.add_patch(Ellipse((cx,cy),w,h,angle=ang,fill=False,edgecolor=ACCENT,lw=1.5))
                except cv2.error:pass
        else:a.text(.5,.5,'Open a photograph',transform=a.transAxes,ha='center',color=MUTED)
        r=self.result
        if r:
            R=r['R']; axes[0,1].imshow(r['corrected']);axes[0,1].add_patch(Circle((R,R),R*r['roi'],fill=False,edgecolor=ACCENT,lw=1.4));a=axes[0,2];a.imshow(r['corrected'])
            for i,(x,y) in enumerate(r['peaks'],1):
                a.add_patch(Circle((x,y),.05*R,fill=False,edgecolor='#ff746c',lw=1.5));a.text(x,y,str(i),color='white',ha='center',va='center',fontsize=8)
            for i,(x,y) in enumerate(r['original'],1):
                self.original_ax.scatter(x,y,s=85,facecolors='none',edgecolors='#ff746c');self.original_ax.text(x,y,str(i),color='white',fontsize=7,ha='center',va='center')
            axes[1,0].imshow(np.where(r['mask'],r['hp'],np.nan),cmap='RdBu_r');a=axes[1,1];a.imshow(r['polar'],aspect='auto',cmap='RdBu_r',extent=[0,r['roi'],360,0]);a.set_xticks([0,r['roi']/2,r['roi']]);a.set_yticks([0,180,360]);a.set_xlabel('r/R');a.set_ylabel('Angle (deg)')
            a=axes[1,2];m=r['m'];end=min(len(r['spec']),max(21,(m or 0)+6));k=np.arange(1,end);a.bar(k,r['spec'][1:end],color=[ACCENT if j==m else '#637d9e' for j in k]);a.set_xticks(np.arange(1,end,max(1,end//8)));a.set_yticks([]);a.set_xlabel('Angular mode m');a.set_ylabel('Relative power')
        self.canvas.draw_idle()
    def export(self):
        if not self.result:messagebox.showinfo('Export','Run analysis first.');return
        p=filedialog.asksaveasfilename(defaultextension='.png',initialfile=self.path.stem+'_analysis.png',filetypes=[('PNG','*.png')]);
        if not p:return
        p=Path(p);self.fig.savefig(p,dpi=220,facecolor=self.fig.get_facecolor());r=self.result;R=r['R']
        with p.with_suffix('.csv').open('w',newline='',encoding='utf-8') as f:
            w=csv.writer(f);w.writerow(['peak','original_x_px','original_y_px','corrected_x_px','corrected_y_px','r_over_R','angle_deg','N','m']);
            for i,((x,y),(ox,oy)) in enumerate(zip(r['peaks'],r['original']),1):w.writerow([i,ox,oy,x,y,np.hypot(x-R,y-R)/R,np.degrees(np.arctan2(R-y,x-R))%360,len(r['peaks']),r['m']])
        self.status.configure(text=f'Exported {p.name} and {p.with_suffix(".csv").name}')

if __name__=='__main__':
    root=tk.Tk();App(root);root.mainloop()
