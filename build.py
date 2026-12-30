import nbformat as nbf
nb=nbf.v4.new_notebook(); C=[]
M=lambda s:C.append(nbf.v4.new_markdown_cell(s)); P=lambda s:C.append(nbf.v4.new_code_cell(s))
M(r"""# Is the human brain unusually large for our body size?
Data: the `msleep` table distributed with the R package ggplot2, body and brain weights in kilograms for mammals. Its documentation says the weights come from V. M. Savage and G. B. West, "A quantitative, theoretical framework for understanding mammalian sleep", PNAS 104 (3), 1051-1056, 2007.
https://github.com/tidyverse/ggplot2/blob/main/data-raw/msleep.csv

The human row is left out of every fit that is used to predict the human brain.""")
P("""import numpy as np, pandas as pd, matplotlib.pyplot as plt
from scipy import stats
raw=pd.read_csv("data/msleep.csv"); d=raw.dropna(subset=["bodywt","brainwt"]).reset_index(drop=True)
d["x"]=np.log10(d.bodywt); d["y"]=np.log10(d.brainwt)
hum=d[d.name=="Human"].iloc[0]; a=d[d.name!="Human"].reset_index(drop=True)
print("rows",len(raw),"| with both weights",len(d),"| used in the fit",len(a),"| orders in the fit",a["order"].nunique())
print("body: %.3f to %.0f kg | brain: %.5f to %.2f kg"%(a.bodywt.min(),a.bodywt.max(),a.brainwt.min(),a.brainwt.max()))
print("human: body %.0f kg, brain %.2f kg, %.1f%% of body"%(hum.bodywt,hum.brainwt,100*hum.brainwt/hum.bodywt))
s=d.assign(share=100*d.brainwt/d.bodywt).sort_values("share",ascending=False)[["name","bodywt","brainwt","share"]]
s["rank"]=range(1,len(s)+1); print(s.head(10).round(4).to_string(index=False)); print(s[s.name=="Human"].round(3).to_string(index=False))""")
M(r"""## 1. The power law
Brain weight $E$ and body weight $W$ are related by $E=c\,W^{b}$, a straight line after taking logs:
$$\log_{10}E_i=a+b\,\log_{10}W_i+\varepsilon_i .$$
$b=1$ would mean the brain is a fixed share of the body. With $b<1$ the share falls as animals get larger, so comparing raw shares is misleading.""")
P("""def ols(x,y):
    n=len(x); X=np.c_[np.ones(n),x]; XI=np.linalg.inv(X.T@X); c=XI@X.T@y; r=y-X@c; s=np.sqrt(r@r/(n-2)); return c,s,XI,n,r
c,s,XI,n,r=ols(a.x.to_numpy(),a.y.to_numpy()); tq=stats.t.ppf(.975,n-2); se=s*np.sqrt(np.diag(XI))
R2=1-(r@r)/((a.y-a.y.mean())**2).sum()
print("E = %.5f * W^%.3f"%(10**c[0],c[1])); print("slope 95%% interval %.3f to %.3f"%(c[1]-tq*se[1],c[1]+tq*se[1])); print("R2 on log scale %.3f, residual sd %.3f (a factor of %.2f)"%(R2,s,10**s))
print("ten times the body gives %.1f times the brain"%10**c[1])
for h in (2/3,3/4,1): print("test b = %.3f: t = %.2f, p = %.3g"%(h,(c[1]-h)/se[1],2*stats.t.sf(abs((c[1]-h)/se[1]),n-2)))""")
M(r"""## 2. Predicting a species that was not in the fit
For a new species with $x_0=\log_{10}W_0$ the 95% prediction interval is
$$\hat y_0\pm t_{n-2,\,0.975}\;s\sqrt{1+\tfrac1n+\frac{(x_0-\bar x)^2}{\sum_i(x_i-\bar x)^2}} .$$
Turned back to kilograms, $10^{\hat y_0}$ is a median, and the ratio $E_0/10^{\hat y_0}$ says how many times larger the brain is than expected.""")
P("""def predict(c,s,XI,n,x0):
    v=np.array([1,x0]); f=v@c; w=s*np.sqrt(1+v@XI@v); q=stats.t.ppf(.975,n-2); return f,w,10**f,10**(f-q*w),10**(f+q*w)
f,w,m,lo,hi=predict(c,s,XI,n,hum.x); t=(hum.y-f)/w
print("expected human brain %.3f kg, 95%% prediction interval %.3f to %.3f"%(m,lo,hi)); print("actual %.2f kg, ratio %.2f, t = %.2f, p = %.2g"%(hum.brainwt,hum.brainwt/m,t,2*stats.t.sf(abs(t),n-2)))
rows=[]
for i in range(len(d)):      # every species in turn is left out and predicted from the other 55
    k=np.arange(len(d))!=i; cc,ss,XX,nn,_=ols(d.x[k].to_numpy(),d.y[k].to_numpy()); f_,w_,m_,l_,h_=predict(cc,ss,XX,nn,d.x[i]); tt=(d.y[i]-f_)/w_
    rows.append((d.name[i],d["order"][i],d.bodywt[i],d.brainwt[i],m_,d.brainwt[i]/m_,l_<=d.brainwt[i]<=h_,min(1,len(d)*2*stats.t.sf(abs(tt),nn-2))))
L=pd.DataFrame(rows,columns=["name","order","body","brain","expected","ratio","inside95","p_bonferroni"]).sort_values("ratio",ascending=False)
L.to_csv("left_out_species.csv",index=False); print("species inside their 95% interval:",int(L.inside95.sum()),"of",len(L))
print(L.head(8).round(4).to_string(index=False)); print(L.tail(4).round(4).to_string(index=False))""")
M(r"""## 3. Related species are not independent
Animals in one order resemble each other, so 55 species carry less information than 55 independent points. I resample whole orders 4,000 times. I also compare the slope with reduced major axis regression, $b_{RMA}=s_y/s_x$, which treats both weights as noisy.""")
P("""rng=np.random.default_rng(30); g=[v[["x","y"]].to_numpy() for _,v in a.groupby("order")]; bs=[]; rat=[]
for _ in range(4000):
    z=np.concatenate([g[i] for i in rng.integers(0,len(g),len(g))]); b1,b0=np.polyfit(z[:,0],z[:,1],1); bs.append(b1); rat.append(hum.brainwt/10**(b0+b1*hum.x))
print("orders resampled, slope: %.3f to %.3f"%tuple(np.percentile(bs,[2.5,97.5]))); print("orders resampled, human ratio: %.1f to %.1f"%tuple(np.percentile(rat,[2.5,97.5])))
print("reduced major axis slope %.3f"%(a.y.std()/a.x.std()))""")
M(r"""## 4. Against other primates
The line above mixes shrews, cows and monkeys. Let $P_i=1$ for a primate and keep one slope:
$$\log_{10}E_i=a+b\,\log_{10}W_i+g\,P_i+\varepsilon_i .$$
$10^{g}$ is how much larger a primate brain is at the same body weight. The human is again left out.""")
P("""p=(a["order"]=="Primates").to_numpy(float); X=np.c_[np.ones(len(a)),a.x,p]; XI2=np.linalg.inv(X.T@X); c2=XI2@X.T@a.y.to_numpy(); r2=a.y.to_numpy()-X@c2; df=len(a)-3; s2=np.sqrt(r2@r2/df); q=stats.t.ppf(.975,df)
g_,sg=c2[2],s2*np.sqrt(XI2[2,2]); print("primates in the fit",int(p.sum()),"| slope %.3f"%c2[1]); print("primate factor %.2f (95%% interval %.2f to %.2f)"%(10**g_,10**(g_-q*sg),10**(g_+q*sg)))
v=np.array([1,hum.x,1]); f2=v@c2; w2=s2*np.sqrt(1+v@XI2@v); t2=(hum.y-f2)/w2
print("expected for a primate of 62 kg: %.3f kg, 95%% interval %.3f to %.3f"%(10**f2,10**(f2-q*w2),10**(f2+q*w2))); print("human ratio %.2f, t = %.2f, p = %.3f"%(hum.brainwt/10**f2,t2,2*stats.t.sf(abs(t2),df)))
pr=a[p==1]; c3,s3,X3,n3,_=ols(pr.x.to_numpy(),pr.y.to_numpy()); f3,w3,m3,l3,h3=predict(c3,s3,X3,n3,hum.x)
print("line through the 8 other primates only: slope %.3f, expected %.3f kg, interval %.3f to %.3f, ratio %.2f"%(c3[1],m3,l3,h3,hum.brainwt/m3)); print("heaviest other primate: %s, %.1f kg"%tuple(pr.sort_values("bodywt")[["name","bodywt"]].iloc[-1]))
pd.DataFrame([("all other mammals",m,lo,hi,hum.brainwt/m),("mammals + primate term",10**f2,10**(f2-q*w2),10**(f2+q*w2),hum.brainwt/10**f2),("8 other primates only",m3,l3,h3,hum.brainwt/m3)],columns=["compared_with","expected_kg","lo95","hi95","ratio"]).to_csv("human_comparison.csv",index=False)
pd.DataFrame({"a":[c[0],c2[0],c2[0]+c2[2]],"b":[c[1],c2[1],c2[1]]},index=["all","nonprimate","primate"]).to_csv("lines.csv")""")
P("""fig,ax=plt.subplots(figsize=(9,6)); xx=np.linspace(-2.5,4,50)
for o,col,lab in ((0,"C0","other mammals"),(1,"C1","primates")): ax.plot(a.x[p==o],a.y[p==o],"o",color=col,label=lab)
ax.plot(hum.x,hum.y,"r*",ms=16,label="human (not in the fit)"); ax.plot(xx,c[0]+c[1]*xx,"k",label="fit without human")
B=np.array([predict(c,s,XI,n,z)[3:] for z in xx]); ax.fill_between(xx,np.log10(B[:,0]),np.log10(B[:,1]),alpha=.12,color="k"); ax.legend(); ax.set_xlabel("log10 body, kg"); ax.set_ylabel("log10 brain, kg"); plt.tight_layout(); fig.savefig("figures/allometry.png",dpi=110); plt.show()""")
M("""## Limits
Each species is one pair of numbers with no information on sex, age or number of animals weighed. The 56 species are those in a sleep table, not a random sample of mammals, and there are no whales or dolphins with a brain weight in it. Resampling orders is a rough stand-in for a proper evolutionary tree. Only 8 other primates are available and the heaviest is lighter than the human, so the primate-only line is a small extrapolation. Brain size relative to body is not a measure of intelligence. I looked at the residuals of all 56 species before writing the held-out version.""")
nb.cells=C; nbf.write(nb,"mammal_brain_allometry.ipynb")
