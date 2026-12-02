from pathlib import Path
import ast
import json
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator
import numpy as np

from certify import iv, kinematics, make_path

directory = Path(__file__).parent
notebook = json.loads((directory/"Robot_2R_Kiem_chung_Minimax_Jerk.ipynb").read_text())
report = "".join(output_line for cell in notebook["cells"]
                 for output in cell.get("outputs", [])
                 for output_line in output.get("text", []))
cases = {}
for degree, block in re.findall(r"Bậc ([57])\n(.*?)(?=\nBậc |\Z)", report, flags=re.S):
    bounds = re.search(r"Minimax liên tục: \[([\d.]+), ([\d.]+)\]", block)
    cases[int(degree)] = {
        "bounds": tuple(map(float, bounds.groups())),
        "times": np.array(ast.literal_eval(re.search(r"Thời lượng các đoạn: (\[.*?\])", block)[1])),
        "torque_time": float(re.search(r"cận dưới tổng thời gian: ([\d.]+)", block)[1]),
        "jump": float(re.search(r"nút trong: ([\d.]+)", block)[1]),
    }
assert set(cases)=={5,7}
assert all(np.isclose(c["times"].sum(),10) for c in cases.values())
plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":12,
                     "axes.spines.top":False, "axes.spines.right":False,
                     "axes.labelcolor":"#22344b", "xtick.color":"#506079",
                     "ytick.color":"#506079", "text.color":"#13263d"})
colors = ("#1563a7", "#a64113")
ink = "#13263d"
muted = "#506079"
blue = "#1563a7"
teal = "#007e76"
rust = "#a64113"
rule = "#d9e3ec"

def display_number(x, digits):
    return f"{x:.{digits}f}".replace(".",",")

def interval_text(degree):
    low,high = cases[degree]["bounds"]
    return f"[{display_number(low,6)} ; {display_number(high,6)}]"

def reference_jerk(degree, durations):
    path=make_path()
    u=np.linspace(0,1,301)
    return np.array([[[(float(val.a)+float(val.b))/2 for val in
                       kinematics(seg,float(ui),float(ui),degree)[2]]
                      for ui in u] for seg in path])/durations[:,None,None]**3

# The curves are evaluated independently on both sides of every knot.
fig, axes=plt.subplots(2,1,figsize=(12,8.4),sharex=True,sharey=True)
fig.subplots_adjust(left=.10,right=.95,bottom=.13,top=.78,hspace=.37)
fig.text(.10,.945,"Jerk tại các nút nối của robot 2R",fontsize=24,fontweight="bold")
fig.text(.10,.898,"Cùng đường ngôi sao 5 đoạn • Tổng thời gian 10 giây • Hai lịch phân bổ đã kiểm chứng",fontsize=12,color=muted)
fig.legend(handles=[Line2D([0],[0],color=color,lw=2.6,label=f"Khớp {k+1}")
                    for k,color in enumerate(colors)]+[
                    Line2D([0],[0],color=muted,lw=1.2,ls="--",label="Thời điểm nối đoạn")],
           loc="upper left",bbox_to_anchor=(.093,.866),ncol=3,frameon=False)
for ax, degree in zip(axes,(5,7)):
    dur=cases[degree]["times"]
    knots=np.r_[0,np.cumsum(dur)]
    js=reference_jerk(degree,dur)
    jump=js[1:,0,:]-js[:-1,-1,:]
    assert np.isclose(np.max(np.abs(jump)),cases[degree]["jump"],atol=1e-6)
    for t in knots[1:-1]:
        ax.axvline(t,color="#8295aa",ls=(0,(4,5)),lw=1,alpha=.85,zorder=0)
    for i in range(len(dur)):
        t=np.linspace(knots[i],knots[i+1],js.shape[1])
        for j,color in enumerate(colors):
            ax.plot(t,js[i,:,j],color=color,lw=2.1,zorder=2)
    ax.axhline(0,color="#6f8195",lw=.9,alpha=.55,zorder=1)
    if degree==5:
        i,j=np.unravel_index(np.abs(jump).argmax(),jump.shape)
        x=knots[i+1]
        y0,y1=js[i,-1,j],js[i+1,0,j]
        ax.scatter([x,x],[y0,y1],facecolors="white",edgecolors=colors[j],s=53,lw=1.9,zorder=4)
        ax.annotate("",xy=(x,max(y0,y1)-.22),xytext=(x,min(y0,y1)+.22),
                    arrowprops={"arrowstyle":"<->","color":ink,"lw":1.15})
        ax.annotate("Bước nhảy lớn nhất\n11,166 rad/s³",xy=(x,(y0+y1)/2),
                    xytext=(x+.28,2.1),fontsize=10,color=ink,va="center",
                    bbox={"boxstyle":"round,pad=.36","fc":"white","ec":rule,"alpha":.98},
                    arrowprops={"arrowstyle":"-","color":muted,"lw":.9})
        title="Nội suy bậc 5 • jerk nhảy tại nút nối"
    else:
        ax.scatter(knots[1:-1],np.zeros(len(knots)-2),s=45,color="white",
                   edgecolors=teal,lw=1.6,zorder=4)
        title="Nội suy bậc 7 • jerk bằng 0 ở cả hai phía của mỗi nút"
    ax.set_title(title,loc="left",fontsize=14,fontweight="bold",pad=10)
    ax.set(ylabel="Jerk (rad/s³)",ylim=(-6.4,6.4),xlim=(0,10))
    ax.yaxis.set_major_locator(MultipleLocator(3))
    ax.grid(axis="y",color=rule,lw=.75,zorder=0)
axes[-1].set_xlabel("Thời gian (giây)",labelpad=10)
axes[-1].xaxis.set_major_locator(MultipleLocator(1))
fig.text(.10,.038,"Các đường cong được lấy mẫu để minh họa. Hai giá trị một phía ở nút bậc 5 được vẽ tách rời.",
         fontsize=10,color=muted)
fig.savefig(directory/"figures/Robot_2R_Jerk_tai_nut_noi.png",dpi=165,facecolor="white")
plt.close(fig)

fig,(top,bottom)=plt.subplots(2,1,figsize=(12,7.3))
fig.subplots_adjust(left=.13,right=.94,bottom=.12,top=.744,hspace=.82)
fig.text(.10,.935,"Jerk tối ưu và giới hạn thời gian",fontsize=24,fontweight="bold")
fig.text(.10,.877,"Robot 2R • Quỹ đạo ngôi sao • Các cận kiểm tra trên toàn đoạn",fontsize=12,color=muted)

top.set_title("Minimax jerk với giới hạn mô-men (3,0 và 1,5 N·m)",loc="left",fontweight="bold",pad=12)
for y,degree,color in [(1,5,blue),(0,7,teal)]:
    low,high=cases[degree]["bounds"]
    top.barh(y,high,color=color,height=.29)
    top.text(high+.10,y,interval_text(degree),ha="left",va="center",fontsize=11,color=color,fontweight="bold")
top.set(yticks=[1,0],yticklabels=["Bậc 5","Bậc 7"],xlim=(0,7.2),ylim=(-.45,1.45),
        xlabel="Jerk cực đại (rad/s³)")
top.set_xticks(range(0,8))
top.set_xlim(0,7.2)
top.spines["left"].set_visible(False)
top.tick_params(axis="y",length=0,pad=8)
top.grid(axis="x",color=rule,lw=.75)
top.set_axisbelow(True)
fig.text(.13,.814,"Cột biểu diễn cận trên. Số bên cạnh là khoảng chứa giá trị tối ưu.",
         fontsize=10,color=muted)

minimum=cases[7]["torque_time"]
bottom.set_title("Bậc 7 khi siết giới hạn mô-men xuống 0,65 và 0,35 N·m",
                 loc="left",fontweight="bold",pad=14)
bottom.axvspan(8.8,minimum,color="#fbebe4",alpha=.95,zorder=0)
bottom.axvline(10,color=rust,lw=2,ls=(0,(4,3)))
bottom.axvline(minimum,color=teal,lw=2)
bottom.text(10,.73,"10 giây\nBất khả thi",ha="center",va="center",color=rust,
            fontweight="bold",fontsize=11,bbox={"fc":"#fbebe4","ec":"none","pad":4})
bottom.text(minimum+.11,.70,"13,90 giây\nCận dưới đã chứng minh",ha="left",va="center",
            color=teal,fontweight="bold",fontsize=11)
bottom.text(minimum+.11,.26,"Chưa xác định mốc khả thi ngắn nhất",ha="left",va="center",
            color=muted,fontsize=10)
bottom.set(xlim=(8.8,17.4),ylim=(0,1),yticks=[],xticks=list(range(9,18)),xlabel="Tổng thời gian (giây)")
bottom.spines["left"].set_visible(False)
fig.savefig(directory/"figures/Robot_2R_Minimax_va_gioi_han_momen.png",dpi=165,facecolor="white")
plt.close(fig)
