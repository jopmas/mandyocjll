"""ponta da placa (anomalia fria < -250 C ligada ou nao) e convergencia por posicao, para todos os cenarios de 90 graus"""
import zarr,numpy as np,json
from pathlib import Path
B=Path.home()/"opt/anel_placas"; N="esp_a15 esp_a2 curto50 curto80 curto80_a2 curto150 curto200 slab400 d0_60 d80_30 d80_60 d80_100 t23_80 t23_150 sem_ecl_150 ecl_150 ecl_150_t0 tab_150 tab_150_t0 tab_80 tab2_150 morb_s2 jl_ecl_150 jl_tab_150 jl13_tab_150 prot_s1 prot_s2 arq_s1 arq_s2 morb_24 arq_15 fase_s1 fase_s2 fase_24 lat_s1 lat_24 ref15_lat ref7_lat ref7_fase ref7_sem ctl15_jl cref15_lat piloto_d".split(); R={}
for r in N:
    G=zarr.open(str(B/r/"temperature.zarr"),mode="r"); V=zarr.open(str(B/r/"velocity.zarr"),mode="r"); t=np.asarray(G["time"],float); x=np.asarray(G["x"],float); z=np.asarray(G["z"],float); m=x[-1]; j=int(np.argmin(abs(z+80e3))); f=z<-210e3; h=(x>.3*m)&(x<.7*m); fr=(z<-60e3-2600e3)
    P=[];C=[]
    for k in range(min(len(t),V["vx"].shape[0])):
        T=np.asarray(G["temperature"][k],float); w=np.gradient(x); o=np.argsort(T,1); 
        cw=np.cumsum(w[o],1); med=T[np.arange(len(z)),o[np.arange(len(z)),(cw<m/2).sum(1)]]   # mediana ponderada pelo tamanho do elemento
        c=((T-med[:,None])<-250)&h[None]; q=np.where(c.any(1)&f&~fr)[0]; P.append(-z[q].min()/1e3-60 if len(q) else 0)
        v=np.interp([.3*m,.6*m],x,np.asarray(V["vx"][k,j],float)*3.156e9); C.append(v[0]-v[1])
    P,C=np.array(P),np.array(C); q=t[:len(P)]>2; d=dict(t=t[:len(P)].tolist(),P=P.tolist(),C=C.tolist()); R[r]=d
    at=lambda tt:("%5.0f"%np.interp(tt,t[:len(P)],P)) if t[-1]>=tt-1.1 else "    -"
    print(f"{r:13s} fim {t[-1]:5.1f} | ponta 20:{at(20)} 27:{at(27)} 40:{at(40)} 59:{at(59)} | conv max(>2Myr) {C[q].max():5.2f} em {t[:len(P)][q][C[q].argmax()]:4.1f} | conv final {C[-3:].mean():5.2f}",flush=True)
json.dump(R,open("/private/tmp/claude-501/s/342116845612/scratchpad/medidas.json","w"))
