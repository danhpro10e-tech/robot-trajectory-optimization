from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

p=Path(__file__).parent
data=json.loads((p/'results.json').read_text())
rows=data['rows']
time=np.array([r['T'] for r in rows])
opt=np.array([r['z'][1] for r in rows])
opt[2]=2.3565261312755545
e=np.array([r['equal'][1] for r in rows])
x=np.linspace(time[0],time[-1],600)
v=e[-1]*(20/x)**3
ok=x>=15.640984
bad=x<15.638992
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':12,'axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(figsize=(11.3,5.35))
fig.subplots_adjust(left=.119,right=.96,top=.92,bottom=.155)
ax.axvspan(13.9,15.63899,color='#fff2e9',zorder=0)
ax.axvline(15.63899,ls=(0,(2,4)),color='#a26340',lw=1.1)
ax.plot(time,opt,marker='o',ms=5,lw=2.2,color='#127467',label='Cận trên của minimax khả thi',zorder=3)
ax.plot(x[bad],v[bad],ls='--',lw=1.8,color='#a34825',label='Chia đều bất khả thi')
ax.plot(x[ok],v[ok],ls='-.',lw=1.7,color='#315a9a',label='Chia đều khả thi ở các mốc đã kiểm tra')
ax.annotate('Ca 14,2 s',xy=(14.2,opt[2]),xytext=(14.58,2.55),color='#17463f',
            arrowprops={'arrowstyle':'-','color':'#606e75','lw':1.0})
ax.annotate('Ca 16 s',xy=(16,opt[7]),xytext=(16.28,1.52),color='#17463f',
            arrowprops={'arrowstyle':'-','color':'#606e75','lw':1.0})
ax.text(15.70,2.96,'Ngưỡng chia đều\nkhoảng 15,64 s',color='#884221',fontsize=10.5)
ax.set(xlabel='Tổng thời gian T (s)',ylabel='Jerk cực đại (rad/s³)',xlim=(13.9,20.1),ylim=(.46,3.56))
ax.legend(loc='upper right',frameon=False,fontsize=10.4)
ax.grid(axis='y',color='#dfe6ec',lw=.8)
fig.savefig(p/'jerk_theo_ngan_sach.png',dpi=210,facecolor='white')
