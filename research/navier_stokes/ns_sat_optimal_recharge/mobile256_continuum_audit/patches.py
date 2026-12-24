import numpy as np,zipfile,csv,io,glob,json,sys
z=zipfile.ZipFile(glob.glob(sys.argv[1]+'/*.zip')[0])
r={int(float(q['k'])):q for q in csv.DictReader(io.TextIOWrapper(z.open('history.csv')))}
ext=list(csv.DictReader(io.TextIOWrapper(z.open('extrema.csv')))); h=2*np.pi/256; nu=.001
ax=[2,1,0]; plus=lambda a,d:np.roll(a,-1,axis=ax[d]); minus=lambda a,d:np.roll(a,1,axis=ax[d]); cen=lambda a,d:(plus(a,d)-minus(a,d))/(2*h); fw=lambda a,d:(plus(a,d)-a)/h; bw=lambda a,d:(a-minus(a,d))/h; avgm=lambda a,d:.5*(a+minus(a,d)); lap=lambda a:sum((plus(a,d)+minus(a,d)-2*a)/h**2 for d in range(3)); ix=(8,8,8); out=[]
for q in ext:
 k=int(q['k']); u=np.frombuffer(z.read(q['file']),'<f4').reshape(4,17,17,17).astype('d'); p=u[3]; u=u[:3]
 wmac=np.array([fw(u[2],1)-fw(u[1],2),fw(u[0],2)-fw(u[2],0),fw(u[1],0)-fw(u[0],1)])
 uc=[avgm(u[i],i) for i in range(3)]; G=np.array([[(bw(u[i],i) if i==j else cen(uc[i],j)) for j in range(3)] for i in range(3)])
 S=.5*(G+np.swapaxes(G,0,1)); w=np.array([G[2,1]-G[1,2],G[0,2]-G[2,0],G[1,0]-G[0,1]])
 H=np.array([[(plus(p,i)+minus(p,i)-2*p)/h**2 if i==j else cen(cen(p,i),j) for j in range(3)] for i in range(3)])
 wp=w[:,8,8,8]; Sp=S[:,:,8,8,8]; Hp=H[:,:,8,8,8]; v=Sp@wp; pp=-wp@Hp@wp; pi=-np.dot(wp,wp)*np.trace(Hp)/3; dp=nu*sum(wmac[i][ix]*lap(wmac[i])[ix] for i in range(3))/sum(wmac[i][ix]**2 for i in range(3))
 vals={'event':q['event'],'k':k,'t':float(q['t']),'omega_mac':float(np.linalg.norm(wmac[:,8,8,8])),'omega_center':float(np.linalg.norm(wp)),'peak_P_center':float(wp@v),'peak_stretch2':float(v@v),'peak_pressure_signed':float(pp),'peak_pressure_iso':float(pi),'peak_pressure_aniso':float(pp-pi),'peak_pressure':float(p[ix]),'peak_diff_rate':float(dp),'peak_strain_Frobenius':float(np.linalg.norm(Sp)),'div_mac':float(sum(bw(u[i],i)[ix] for i in range(3)))}
 vals['CSV']={key:float(r[k][key]) for key in ['omega_max','peak_omega_center','peak_pressure','peak_aniso','peak_vorticity_stretch','peak_strain','peak_diff_rate','peak_transport_rate','peak_total_rate']}
 out.append(vals)
print(json.dumps(out,indent=2))
