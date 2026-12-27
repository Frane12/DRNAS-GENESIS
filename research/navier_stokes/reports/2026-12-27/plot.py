import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
x=np.array([.25,1,4]); d30=np.array([9.3778358e-7,3.7511140e-6,1.50041309e-5]);d60=np.array([1.876087724e-6,7.5042583e-6,3.001555226e-5]);
fig,ax=plt.subplots(figsize=(7,3.3),layout='constrained');ax.loglog(x,d30,'o-',label='stvarno t=0,30',color='#174987');ax.loglog(x,d60,'s-',label='stvarno t=0,60',color='#a34b23');ax.loglog(x,[1.876064582e-6,7.5042583e-6,3.001703331e-5],'kx',ms=8,label='zamrznuta prognoza t=0,60');ax.set_xlabel('Omjer viskoznosti ν/ν₀');ax.set_ylabel('Relativna H² razlika');ax.set_xticks(x,labels=['1/4','1','4']);ax.grid(True,which='both',alpha=.2);ax.legend(fontsize=8);fig.savefig('viskoznost.pdf')
