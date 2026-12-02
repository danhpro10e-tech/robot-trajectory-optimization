from pathlib import Path
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from matplotlib.ticker import FuncFormatter
import numpy as np
from check_samples import sample

folder=Path(__file__).parent
root=folder.parents[1]
low=json.loads((root/"robot2d/low_torque_result.json").read_text())
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":12,"axes.spines.top":False,"axes.spines.right":False})
ink="#19334a"; muted="#435c71"; blue="#1a6481"; teal="#017565"; orange="#a0441d"
fig,ax=plt.subplots(figsize=(11.6,3.3))
ax.set(xlim=(0,12),ylim=(0,3.5))
ax.axis("off")
items=[("Dữ liệu đầu vào","Đỉnh và thứ tự đi\nMô hình robot\nThời gian, giới hạn"),
       ("Tạo quỹ đạo","Nội suy từng đoạn\nĐộng học nghịch\nVận tốc, gia tốc, jerk"),
       ("Tối ưu thời lượng","Cận jerk và thời lượng\nChia đôi mức jerk\nTìm năm thời lượng"),
       ("Kiểm chứng","Thế số và đối chứng\nSố học khoảng\nBảng và đồ thị")]
for i,(title,body) in enumerate(items):
    x=.16+i*3
    ax.add_patch(FancyBboxPatch((x,.72),2.61,2.10,boxstyle="round,pad=.035,rounding_size=.11",
                 facecolor="#f1f7fa",edgecolor="#a1bac9",lw=1.05))
    ax.text(x+1.305,2.35,title,ha="center",va="center",fontsize=13.7,fontweight="bold",color=ink)
    ax.text(x+1.305,1.48,body,ha="center",va="center",color=muted,fontsize=12,linespacing=1.42)
    if i<len(items)-1:
        ax.add_patch(FancyArrowPatch((x+2.67,1.76),(x+2.96,1.76),color=blue,linewidth=1.4,arrowstyle="-|>",mutation_scale=15))
fig.subplots_adjust(left=.014,right=.985,top=.98,bottom=.02)
fig.savefig(folder/"pipeline.png",dpi=220,facecolor="white")
plt.close(fig)
fig,axs=plt.subplots(2,1,figsize=(11.7,7.15),sharex=True,sharey=True)
fig.subplots_adjust(left=.11,right=.964,top=.94,bottom=.11,hspace=.33)
for ax,hs,label,clr in zip(axs,([2.84]*5,low["allocation"]),("A. Chia đều 2,84 giây mỗi đoạn","B. Phân bổ minimax ở cùng mốc 14,2 giây"),(orange,teal)):
    starts=np.r_[0,np.cumsum(hs)]
    for i,h in enumerate(hs):
        vals=sample(i,h,2001)
        t=starts[i]+vals["u"]*h
        envelope=np.max(vals["tau"],axis=0)
        ax.plot(t,envelope[:,0],color=clr,lw=1.9,zorder=3,label="Khớp 1 (bao hai mô hình)" if i==0 else None)
        ax.plot(t,envelope[:,1],color="#426baf",lw=1.45,zorder=3,label="Khớp 2 (bao hai mô hình)" if i==0 else None)
        if i:
            ax.axvline(starts[i],ls=":",lw=1,color="#a0b0c0",zorder=1)
        if ax is axs[0]:
            ax.fill_between(t,.65,envelope[:,0],where=envelope[:,0]>.65,color="#f9b59a",alpha=.62)
    for cap,c in [(.65,orange),(.35,"#426baf")]:
        ax.axhline(cap,ls="--",lw=1,color=c,alpha=.85)
    ax.annotate("Giới hạn khớp 1",(.13,.65),(.13,.667),color=orange,fontsize=9.5)
    ax.annotate("Giới hạn khớp 2",(.13,.35),(.13,.365),color="#426baf",fontsize=9.5)
    ax.set_title(label,loc="left",color=ink,fontweight="bold",fontsize=14)
    ax.set_ylabel("Mô-men (N·m)")
    ax.set_ylim(0,.88)
    ax.grid(axis="y",alpha=.24)
    ax.legend(loc="upper right",frameon=False,ncol=2,fontsize=9.5)
axs[-1].set_xlabel("Thời gian (s)")
axs[-1].set_xlim(0,14.2)
axs[-1].yaxis.set_major_formatter(FuncFormatter(lambda x,_:f"{x:.1f}".replace(".",",")))
fig.savefig(folder/"torque_comparison.png",dpi=215,facecolor="white")
