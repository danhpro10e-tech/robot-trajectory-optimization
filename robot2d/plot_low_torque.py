import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

p=Path(__file__).parent
r=json.loads((p/"low_torque_result.json").read_text())
ink,muted,teal,rust,grid="#13263d","#52647a","#007c74","#a7441a","#dce6ee"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":12,"text.color":ink,
                     "axes.labelcolor":ink,"axes.spines.top":False,"axes.spines.right":False,
                     "xtick.color":muted,"ytick.color":muted})
fig,(ax,bx)=plt.subplots(2,1,figsize=(11.8,7.8),gridspec_kw={"height_ratios":[.9,1.15]})
fig.subplots_adjust(left=.155,right=.95,top=.80,bottom=.13,hspace=.72)
fig.text(.155,.938,"Robot 2R khi giới hạn mô-men thấp",fontsize=24,fontweight="bold")
fig.text(.155,.892,"Ngôi sao 5 đoạn • Nội suy bậc 7 • Giới hạn 0,65 và 0,35 N·m",
         fontsize=12,color=muted)

ax.set_title("Tổng thời gian cần thiết",loc="left",fontweight="bold",pad=10)
for y,key,label,color in [(1,"minimum_time","Phân bổ linh hoạt",teal),(0,"equal_minimum_time","Chia đều",rust)]:
    lo,hi=r[key]
    ax.hlines(y,13.3,lo,color="#f6e0d5",lw=15)
    ax.hlines(y,hi,16.25,color="#cfe9e5",lw=15)
    ax.plot((lo+hi)/2,y,"o",ms=8,color=color,markeredgecolor="white",markeredgewidth=1.1)
    ax.text((lo+hi)/2+.07,y+.16,
            f"{math.floor(lo*1e5)/1e5:.5f}–{math.ceil(hi*1e5)/1e5:.5f} s".replace(".",","),va="bottom",color=color,fontweight="bold",fontsize=11,
            bbox={"fc":"white","ec":"none","pad":1.3})
ax.axvline(14.2,color=ink,ls=(0,(4,4)),lw=1.1)
ax.text(14.2,1.45,"Mốc thử 14,2 s",ha="center",va="center",fontsize=10,color=ink)
ax.set(xlim=(13.3,16.25),ylim=(-.34,1.60),yticks=[1,0],yticklabels=["Phân bổ linh hoạt","Chia đều"],
       xlabel="Tổng thời gian (giây)")
ax.spines["left"].set_visible(False)
ax.tick_params(axis="y",length=0,pad=7)
ax.grid(axis="x",color=grid,lw=.8)
ax.set_axisbelow(True)
ax.legend(handles=[Line2D([0],[0],color="#f6e0d5",lw=6,label="Bất khả thi đã chứng minh"),
                   Line2D([0],[0],color="#cfe9e5",lw=6,label="Khả thi đã chứng minh")],
          loc="upper right",bbox_to_anchor=(1,1.27),frameon=False,ncol=2,fontsize=9.5)

bx.set_title("Phân bổ 14,2 giây cho từng đoạn",loc="left",fontweight="bold",pad=10)
x=np.arange(1,6)
allocation=np.array(r["allocation"])
safe=np.array(r["duration_upper"])
bx.bar(x,allocation,width=.46,color=teal,alpha=.91,label="Phân bổ minimax khả thi")
bx.axhline(2.84,color=rust,ls=(0,(5,3)),lw=1.7,label="Chia đều 2,84 s")
for i,hi in zip(x,safe):
    bx.hlines(hi,i-.30,i+.30,color=ink,lw=2.4,zorder=4)
for i,h in zip(x,allocation):
    bx.text(i,h-.035,f"{h:.3f}".replace(".",","),ha="center",va="top",
            color="white",fontweight="bold",fontsize=11)
for i in (1,5):
    bx.annotate("Chia đều thiếu",xy=(i+.18,2.84),xytext=(i+.28,3.26),
                color=rust,fontsize=10,ha="center",va="center",
                arrowprops={"arrowstyle":"-","color":rust,"lw":1})
bx.set(xlim=(.48,5.65),ylim=(2.15,3.38),xticks=x,xlabel="Đoạn quỹ đạo",ylabel="Thời lượng (giây)")
bx.grid(axis="y",color=grid,lw=.8)
bx.set_axisbelow(True)
handles,labels=bx.get_legend_handles_labels()
handles.append(Line2D([0],[0],color=ink,lw=2.4))
labels.append("Cận thời lượng an toàn")
bx.legend(handles,labels,loc="upper right",bbox_to_anchor=(1,1.26),ncol=3,frameon=False,fontsize=9.5)
fig.text(.155,.025,"Trục thời lượng bắt đầu ở 2,15 s để thấy rõ chênh lệch. Các cận tính bằng số học khoảng.",
         fontsize=10,color=muted)
fig.savefig(p/"figures"/"Robot_2R_Phan_bo_Momen_Thap.png",dpi=165,facecolor="white")
