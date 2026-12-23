import numpy as np, re, sys
def read_edfd(path, want):
    b=open(path,"rb").read()
    ns=int(b[252:256]); nrec=int(b[236:244]); dur=float(b[244:252])
    h=b[256:256+ns*256]
    def field(off,w): return [h[off*ns+i*w: off*ns+(i+1)*w].decode().strip() for i in range(ns)]
    # offsets in units: label16 transducer80 physdim8 pmin8 pmax8 dmin8 dmax8 prefilt80 nsamp8
    o=0; lab=[h[i*16:(i+1)*16].decode().strip() for i in range(ns)]; o+=16*ns
    o+=80*ns
    dim=[h[o+i*8:o+(i+1)*8].decode().strip() for i in range(ns)]; o+=8*ns
    pmin=[float(h[o+i*8:o+(i+1)*8]) for i in range(ns)]; o+=8*ns
    pmax=[float(h[o+i*8:o+(i+1)*8]) for i in range(ns)]; o+=8*ns
    dmin=[float(h[o+i*8:o+(i+1)*8]) for i in range(ns)]; o+=8*ns
    dmax=[float(h[o+i*8:o+(i+1)*8]) for i in range(ns)]; o+=8*ns
    o+=80*ns
    nsamp=[int(h[o+i*8:o+(i+1)*8]) for i in range(ns)]
    recbytes=sum(nsamp)*2
    raw=np.frombuffer(b[256+ns*256:256+ns*256+recbytes*nrec],dtype="<i2").reshape(nrec,sum(nsamp))
    starts=np.cumsum([0]+nsamp)
    ai=lab.index("EDF Annotations")
    onsets=[]; ann=[]
    for r in range(nrec):
        t=raw[r,starts[ai]:starts[ai+1]].tobytes()
        tals=t.split(b"\x00")
        first=tals[0].split(b"\x14")[0]
        onsets.append(float(first))
        for tal in tals:
            parts=tal.split(b"\x14")
            if len(parts)>2 and parts[1]:
                for txt in parts[1:]:
                    if txt: ann.append((float(parts[0].split(b"\x15")[0]),txt.decode(errors="ignore")))
    out={}
    for ch in want:
        i=lab.index(ch); g=(pmax[i]-pmin[i])/(dmax[i]-dmin[i])
        x=raw[:,starts[i]:starts[i+1]].astype(float)
        out[ch]=(x-dmin[i])*g+pmin[i]
        unit=dim[i]
    fs=nsamp[lab.index(want[0])]/dur
    return np.array(onsets),out,fs,ann,unit
if __name__=="__main__":
    on,out,fs,ann,u=read_edfd(sys.argv[1],["Cz","Oz","O1","A1","A2"])
    print("fs",fs,"unit",u,"nrec",len(on))
    gaps=np.flatnonzero(np.diff(on)!=1.0)
    print("record onsets start",on[0],"end",on[-1])
    for g in gaps: print("  jump after rec",g,":",on[g],"->",on[g+1])
    print("annotations:",ann)
