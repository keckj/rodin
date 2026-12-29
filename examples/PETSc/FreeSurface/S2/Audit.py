# Distributed under the Boost Software License, Version 1.0.
"""Independent S2 gates on the computed history and predeclared references."""
from pathlib import Path
import math, os, csv, sys
from statistics import median

report=Path(os.environ["STORE"])/"report"
def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))

def save(tag,rows,keys=None):
    if not rows:
        return
    with (report/("s2-"+tag+".csv")).open("w") as f:
        w=csv.DictWriter(f,fieldnames=keys or list(dict.fromkeys(k for r in rows for k in r)),
            extrasaction="ignore",lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

def num(row,key):
    return float(row[key])
def show(row,keys):
    print(*(row[k] if k in ("law","mode","batch","stage","released","case","event") else
            format(float(row[k]),".7g") for k in keys.split() if row.get(k,"")!=""))

table=read(report/"s2-table.csv")
assert len(table)==len({(r["batch"],r["case"]) for r in table})
print("Attempts",len(table))
for status in ("done","invalid","failed"):
    print(status,sum(r["status"]==status for r in table))
placed=[r for r in table if r.get("samples")]
print("Missed placement",[(r["batch"],r["case"]) for r in table if not r.get("samples")])
print("Domains",sorted({r["domain"] for r in placed}))
for key in ("samples","miss","local","remote"):
    print(key,sum(float(r[key]) for r in placed))
assert not any(num(r,"miss") for r in placed)
for key in ("cpu_fraction","steps_s"):
    data=[num(r,key) for r in placed if r.get(key)]
    print(key,"median",median(data))
for row in table:
    if row["status"]!="done":
        continue
    path=Path("runs")/row["batch"]/row["case"]/"trace.csv"
    a=read(path)
    assert len(a)==int(row["n"])
    for k in ("lossP","lossF"):
        diff=max(abs(float(x[k])-float(x["wall"+k[-1]])+float(x["fluid"+k[-1]])) for x in a)
        assert diff<1.e-10
    assert max(abs(float(x["dE"])) for x in a)<1.e-7
    if row["method"] in ("dual","probe"):
        assert row["pass_energy"]=="True",row["case"]
        assert num(row,"min_mixStep")>=-1.e-9
        if row["law"] in ("off","vent"):
            assert abs(num(row,"pull"))<1.e-9
    if row["mode"]=="drop":
        coeff=[float(x["lift"])*len(a)*2/math.pi for x in a]
        n=len(a)//20
        rolling=max(sum(coeff[i:i+n])/n for i in range(len(a)-n+1))
        assert abs(rolling-num(row,"peak"))<1.e-10
        assert abs(sum(coeff[len(a)//2:])*2/len(a)-num(row,"late"))<1.e-10
    if row["mode"]=="shot" and row["event"]=="exit":
        x,y=a[-2:]
        fraction=(1-float(x["z"]))/(float(y["z"])-float(x["z"]))
        brake,lift=[sum(float(t[k]) for t in a[:-1])+float(y[k])*fraction for k in ("drag","lift")]
        u,r,m=num(row,"U"),num(row,"R"),num(row,"mass")
        angle=math.radians(2.6 if row["case"].startswith("W2") else 4.53)
        row["exit_brake_mNs"]=1.e6*r**3*u*brake
        row["exit_lift_mNs"]=1.e6*r**3*u*lift
        scale=1000*r**3*u/m
        assert abs(num(row,"vx_m_s")-u*math.cos(angle)+scale*brake)<1.e-8
        assert abs(num(row,"vz_m_s")+u*math.sin(angle)-scale*lift+9.81*num(row,"exit_ms")/1000)<1.e-8
print("Direct stage work, water, force and pressure checks complete")
corrected=[r for r in table if r["method"] in ("dual","probe") and r["status"]=="done" and r["mode"]!="still"]
for k in ("max_dm","max_dx","max_dz","max_dE","max_defect","max_filmDefect","body_dp","body_de","wall_check","fluid_check","ledger","min_lossP","min_lossF","min_mixStep"):
    data=[num(r,k) for r in corrected if r.get(k)]
    print(k,(min if k.startswith("min") else max)(data))
energy=[]
for batch in ("E3","Eoff","Event","Eon"):
    tests=[r for r in table if r["batch"]==batch]
    assert len(tests)==22
    for mode,stage in sorted({(x["mode"],x["stage"]) for x in tests}):
        c,f=sorted([x for x in tests if x["mode"]==mode and x["stage"]==stage],key=lambda x:-num(x,"h"))
        row=dict(batch=batch,mode=mode,stage=stage,law=c["law"])
        for k in ("gross_projection","gross_mixStep"):
            x,y=num(c,k),num(f,k)
            row[k+"_coarse"],row[k+"_fine"]=x,y
            assert y<x or max(x,y)<1.e-9
        energy.append(row)
save("energy",energy)
print("Joint refinements",len(energy),"all passed")
release=[r for r in table if r["mode"] in ("withdraw","brake","prewet")]
assert len(release)==24
save("release",release,"batch case mode law h dt end last_load peak_film last_film pull tail_pull tail_load final_load released gross_projection gross_mixStep ledger".split())
for r in release:
    if r["mode"]!="withdraw":
        show(r,"mode law h last_load tail_load pull released")
balance=[r for r in table if r["mode"]=="balance" and r["status"]=="done"]
for r in balance:
    show(r,"case n ledger correction combined min_lossP min_lossF gross_projection gross_mixStep")
save("balance",balance,"case law h dt n status last peak_fsi film_residual min_J min_capacity correction combined min_trial_lossP min_lossP min_lossF gross_projection gross_mixStep constraint ledger pass_energy".split())
forces=[r for r in table if r["mode"] in ("early","drop")]
save("forces",forces,"batch case mode law U h dt L n status brake_N lift_N peak late mean lateral steep bin1 bin2 bin3 bin4 bin5 projection_J mix_J ledger".split())
gates=[]
criteria=[]
for law in ("on","bound","off","vent"):
    group=[r for r in forces if r["law"]==law]
    if len(group)<13:
        print(law,"incomplete",len(group))
        continue
    assert all(r["status"]=="done" for r in group)
    gate=dict(law=law,release=all(x["released"]=="True" for x in release if x["law"]==law))
    def select(u,h,n,L):
        items=[r for r in group if num(r,"h")==h and int(r["n"])==n and int(float(r["L"]))==L and (not u or num(r,"U")==u)]
        assert len(items)==1
        return items[0]
    early=select(0,.025,80,3)
    changes=[select(0,1/30,80,3),select(0,.025,40,3)]
    def passed(r,others,k,v,tol,delta=None):
        value=num(r,k)
        level=abs(value-v)<=tol
        changes=[abs(value-num(o,k)) for o in others]
        stable=all(d<=delta for d in changes)
        criteria.append(dict(law=law,case=r["case"],metric=k,reference=v,allowance=tol,
                             computed=value,error=value-v,level_pass=level,
                             pitch_change=changes[0] if changes else "",
                             step_change=changes[1] if changes else "",
                             change_limit=delta if changes else "",
                             change_pass=stable if changes else "",passed=level and stable))
        return level and stable
    gate["early"]=passed(early,changes,"brake_N",.10584,.30*.10584,.015876) and passed(early,changes,"lift_N",1.470,.20*1.470,.147)
    show(early,"law mode brake_N lift_N")
    for u in (4,6):
        for L,h,n,label in [(8,.05,400,"wide"),(4,.05,400,"nominal"),(4,.04,100,"transfer")]:
            x=select(u,h,n,L)
            y=[select(u,1/15,400,8),select(u,.05,200,8)] if L==8 else []
            if u==4:
                passed4=all([passed(x,y,k,v,.25*v,.125*v) for k,v in [("peak",1.05),("late",.26706757)]])
                gate[label+"4"]=passed4 and abs(num(x,"steep"))>0
                show(x,"law U h L peak late mean steep")
            else:
                ref=[.8467968,.8013230,.4779515,.3156154,.2696384]
                bins=[passed(x,y,"bin"+str(i+1),v,max(.08,.2*v),max(.05,.1*v)) for i,v in enumerate(ref)]
                mean_ok=passed(x,[],"mean",.542265,.15*.542265)
                lateral_ok=passed(x,[],"lateral",0,.03)
                gate[label+"6"]=all(bins) and mean_ok and lateral_ok
                show(x,"law U h L bin1 bin2 bin3 bin4 bin5 mean")
    gate["eligible"]=all(gate[k] for k in gate if k!="law")
    print(gate)
    gates.append(gate)
save("gates",gates)
save("criteria",criteria)
steel=[r for r in table if r["mode"]=="shot"]
for r in steel:
    if r["event"]=="exit":
        w2=r["case"].startswith("W2")
        prev,theta,t=(52.798,2.483,2.028) if w2 else (39.709,4.206,3.624)
        obs,angle,tol=(50.86,2.68,.755) if w2 else (38.75,4.32,1.794)
        r.update(speed_change=num(r,"speed_m_s")-prev,angle_change=num(r,"theta_deg")-theta,
            time_change=num(r,"exit_ms")-t,speed_error=num(r,"speed_m_s")-obs,
            angle_error=num(r,"theta_deg")-angle)
        r.update(speed_pass=abs(r["speed_error"])<=tol,angle_pass=abs(r["angle_error"])<=.30)
    show(r,"case event last last_z vx_m_s vz_m_s speed_m_s theta_deg exit_ms depth speed_change angle_change projection_J mix_J")
save("steel",steel,"batch case method law event n depth vx_m_s vz_m_s speed_m_s theta_deg exit_ms speed_change angle_change time_change speed_error angle_error speed_pass angle_pass exit_brake_mNs exit_lift_mNs brake_Ns lift_Ns projection_J reported_projection_J mix_J energy_J ledger last_load final_load".split())
work=[]
for r in steel:
    terms=dict(case=r["case"],event=r["event"],steps=r["n"],pressure_gains=r["gains_lossP"],
               film_gains=r["gains_lossF"],transport_gains=r["gains_mixStep"])
    for k in ("wallP","fluidP","graph","norm","bodyNorm","gap","slack","carrier","frame","geometry",
              "lossP","wallF","fluidF","lossF","gross_projection","gross_mixStep","min_lossP","min_lossF"):
        terms[k+"_J"]=num(r,k)*num(r,"energy_unit_J")
    terms["wall_J"]=terms["wallP_J"]+terms["wallF_J"]
    terms["net_loss_J"]=terms["lossP_J"]+terms["lossF_J"]+num(r,"mix_J")
    terms["net_fraction"]=terms["net_loss_J"]/terms["wall_J"] if terms["wall_J"] else ""
    work.append(terms)
save("steel-work",work)
if "final" in sys.argv:
    assert len(criteria)==4*(2+3*(2+5+2))
    assert len(steel)==6 and len(gates)==4 and len(balance)==12
    for law in ("off","vent"):
        cases={r["case"]:r for r in balance if r["law"]==law}
        for h in (.125,.1):
            c,f=cases[f"balance-{law}-{h}-50"],cases[f"balance-{law}-{h/2}-25"]
            for field in ("gross_projection","gross_mixStep"):
                print("Solid paired refinement",law,h,field,num(c,field),num(f,field))
    for row in steel:
        if row["batch"]!="L35":
            continue
        assert abs(row["speed_change"])<.002 and abs(row["angle_change"])<.002
        if row["case"].startswith("W4"):
            assert abs(num(row,"reported_projection_J")+.112)<.002
            assert abs(num(row,"mix_J")-.335)<.002
            print("L1 W4 decomposition in joules")
            for key in ("wallP","fluidP","graph","norm","bodyNorm","gap","slack","carrier","frame","geometry","lossP","lossF","mixStep"):
                print(key,num(row,key)*num(row,"energy_unit_J"))
    assert len(table)==len(list(Path("runs").glob("*/*/result")))
    print("Final audit complete")
