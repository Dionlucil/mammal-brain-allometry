import os, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from PIL import Image
os.chdir(os.path.dirname(os.path.abspath(__file__)))
NAVY="#111b2e"; BG="#f7f8fc"; INK="#1c2942"; GREY="#5b6b87"; OR="#e2552f"
SRC="Data: msleep table in ggplot2, weights from Savage and West (PNAS, 2007)"
def T(f,x,y,s,size,c=INK,w="normal",ha="left"): f.text(x/1080,1-y/1080,s,fontsize=size*0.98,color=c,fontweight=w,ha=ha,va="center",linespacing=1.55)
def card(n,title,sub):
    f=plt.figure(figsize=(10.8,10.8),dpi=100,facecolor=BG)
    f.add_artist(Rectangle((0,1-38/1080),1,38/1080,color=NAVY,transform=f.transFigure))
    T(f,65,110,title,29,NAVY,"bold"); T(f,65,205,sub,17.5,GREY); T(f,65,1032,SRC,11.5,GREY); T(f,1015,1032,f"{n}/4",12.5,GREY,ha="right"); return f
def save(f,name):
    f.savefig("cards/"+name+".png",dpi=100,facecolor=BG); plt.close(f); Image.open("cards/"+name+".png").convert("RGB").save("cards/"+name+".jpg",quality=95)
def axes(f,r):
    a=f.add_axes(r,facecolor=BG); a.spines[["top","right"]].set_visible(False); a.tick_params(labelsize=13); return a

D=pd.read_csv("data/msleep.csv").dropna(subset=["bodywt","brainwt"]); Q=pd.read_csv("human_comparison.csv"); N=pd.read_csv("lines.csv",index_col=0); L=pd.read_csv("left_out_species.csv")
def H(f,y_,s): T(f,65,y_,s,19.5,OR,"bold")
f=card(1,"Is the human brain unusually large\nfor our body size?","Brain and body weights for 56 mammal species.")
for xx,big,small in [(65,"56","species, from a 5 g shrew\nto a 6,654 kg elephant"),(415,"1.32 kg","human brain, 2.1%\nof body weight"),(765,"10th","human rank by brain\nas a share of body")]:
    T(f,xx,315,big,34,OR,"bold"); T(f,xx,400,small,16,INK)
D["share"]=100*D.brainwt/D.bodywt; S=D.sort_values("share",ascending=False).head(12)[::-1]
a=axes(f,[0.36,0.125,0.59,0.44]); a.barh(S.name,S.share,color=[OR if n=="Human" else NAVY for n in S.name],height=.68); a.set_xlabel("brain as % of body weight (top 12 of 56)",fontsize=14)
save(f,"card1_question")
f=card(2,"Method and equations","A power law, fitted on 55 species with the human left out.")
H(f,270,"Brain weight E against body weight W")
T(f,65,350,r"$\log_{10}E_i=a+b\,\log_{10}W_i+\varepsilon_i$",25)
T(f,65,415,"If b = 1 the brain is a fixed share of the body. If b < 1 the share falls with size.",15.5,GREY)
H(f,500,"95% interval for a species not in the fit")
T(f,65,590,r"$\hat{y}_0\pm t_{n-2}\;s\,\sqrt{1+\frac{1}{n}+\frac{(x_0-\bar{x})^2}{\sum_i(x_i-\bar{x})^2}}$",24)
H(f,695,"The same line with a term for primates")
T(f,65,775,r"$\log_{10}E_i=a+b\,\log_{10}W_i+g\,P_i+\varepsilon_i$",24)
T(f,65,840,r"$P_i=1$ for a primate. A primate brain is $10^{g}$ times larger at the same body weight.",15.5,GREY)
T(f,65,935,"Related species are alike, so I also resample whole\norders of mammals 4,000 times.",16.5)
save(f,"card2_equations")
f=card(3,"Seven times the brain that\nother mammals predict","Each dot is one species. Both axes are logarithmic.")
a=axes(f,[0.13,0.215,0.82,0.54]); o=D[(D.order!="Primates")]; p=D[(D.order=="Primates")&(D.name!="Human")]; h=D[D.name=="Human"].iloc[0]; x=np.logspace(-2.5,4,60)
a.loglog(o.bodywt,o.brainwt,"o",color=NAVY,ms=7,alpha=.75,label="other mammals"); a.loglog(p.bodywt,p.brainwt,"s",color="#2a9d8f",ms=8,label="other primates"); a.loglog(h.bodywt,h.brainwt,"*",color=OR,ms=22,label="human (not in the fit)")
a.loglog(x,10**N.a["all"]*x**N.b["all"],color=INK,lw=2,label="fit on 55 species"); a.vlines(h.bodywt,Q.expected_kg[0],h.brainwt*.8,color=OR,lw=2,ls=":")
a.text(17,.68,"7.1x",color=OR,fontsize=17,fontweight="bold")
a.annotate("macaque",(6.8,.179),(1.1,.42),fontsize=13,color=GREY,arrowprops=dict(arrowstyle="-",color=GREY)); a.annotate("cow",(600,.423),(900,.13),fontsize=13,color=GREY,arrowprops=dict(arrowstyle="-",color=GREY))
a.legend(fontsize=13.5,frameon=False,loc="upper left"); a.set_ylim(1e-4,60); a.set_xlabel("body weight, kg",fontsize=14); a.set_ylabel("brain weight, kg",fontsize=14)
T(f,65,945,"Slope b = 0.75 (95% interval 0.70 to 0.81).",17.5)
T(f,65,985,"Ten times the body goes with 5.7 times the brain.",15,GREY)
save(f,"card3_chart")
f=card(4,"Against other primates,\nthe gap shrinks to about three","Expected human brain weight, with 95% prediction intervals.")
a=axes(f,[0.36,0.47,0.58,0.29]); yy=np.arange(3)[::-1]
a.hlines(yy,Q.lo95,Q.hi95,color=NAVY,lw=9,alpha=.25); a.plot(Q.expected_kg,yy,"o",color=NAVY,ms=11); a.axvline(1.32,color=OR,lw=2.5); a.text(1.36,2.55,"actual 1.32 kg",color=OR,fontsize=14,ha="center")
for v,q,r in zip(yy,Q.expected_kg,Q.ratio): a.text(max(q-.1,.04),v+.2,f"{q:.2f} kg, ratio {r:.1f}",fontsize=13,color=INK)
a.set_yticks(yy); a.set_yticklabels(["55 other mammals","55 mammals with\na primate term","8 other primates only"],fontsize=14); a.set_ylim(-.5,2.45); a.set_xlim(0,2.05); a.set_xlabel("brain weight, kg",fontsize=14)
T(f,65,690,"7.1 times a typical mammal, 2.9 times a typical primate.",18.5,OR,"bold")
T(f,65,815,"Limits: with only 8 other primates the interval includes the human.\nThe species come from a sleep dataset, not a random sample, and none\nare whales or dolphins. Relative brain size does not measure intelligence.",15.5,GREY)
T(f,65,950,"github.com/Dionlucil/mammal-brain-allometry",20,NAVY,"bold")
save(f,"card4_results")
