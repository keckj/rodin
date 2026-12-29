# Distributed under the Boost Software License, Version 1.0.
"""Read finished batches, retaining failures. Keep proration separate from full-step energy."""
import ast
import math
import os
from pathlib import Path
import re
import shutil
import sys
import tempfile
from Reduce import data, reduce, save, store
from Sources import references

targets = dict(references())
names = {22:"spread limited", 23:"spread midpoint", 28:"radial clamp", 31:"scaled midpoint",
         33:"two layers", 35:"frozen", 36:"wall ambient", 37:"all ambient", 38:"vacuum",
         39:"saturated only", 40:"no film", 41:"push only", 42:"no spread", 43:"wide chart"}
observed = {r["case"]:r for r in data("e1-frozen.csv")}

def report(folder, job):
    r,_ = reduce(folder,job)
    name = r["run"]
    mode = job.split()[1]
    case,scheme = r["case"],r["scheme"]
    r["use"] = ("stale control" if r["binary"] == "Audit1" else
                "ITTC" if r["skin"] == "ITTC" else names[scheme])
    if not r["steps"]:
        return r
    rows = [{k:float(v) for k,v in row.items()} for row in data(folder/(name+".csv"))]
    last = rows[-1]
    if r["binary"] == "Audit1":
        assert "filmDissipation" not in last
        return r
    assert "filmDissipation" in last and all(math.isfinite(x) for a in rows for x in a.values())
    dt = r["dt_U_R"]
    radius, speed, mass = r["R_m"], float(job.split()[3]), r["mass_kg"]
    scale = 1000*radius**3*speed
    end = r["event"] == "exit"
    frac = (1-rows[-2]["z"])/(last["z"]-rows[-2]["z"]) if end else 1
    assert 0 < frac <= 1
    for k in ("pressureB","filmB","mixedB","filmPullB","pullB"):
        r[k+"_mNs"] = scale*1000*(math.fsum(a[k] for a in rows[:-1])+frac*last[k])
    r["min_stage_Pa"] = min(a["minStagePa"] for a in rows)
    r["min_total_Pa"] = min(a["minTotalPa"] for a in rows)
    r["max_wall_error"] = max(a["wallError"] for a in rows)
    r["min_film_dissipation"] = min(a["filmDissipation"] for a in rows)
    if r["skin"] == "slip":
        r["brake_split_error_mNs"] = abs(r["B_mNs"]-r["pressureB_mNs"]-r["filmB_mNs"])
    else:
        r["shear_mNs"] = r["B_mNs"]-r["pressureB_mNs"]-r["filmB_mNs"]
    r["export_J"] = last["exportK"]*scale*speed
    r["film_loss_J"] = math.fsum(a["filmDissipation"] for a in rows)*scale*speed
    r["film_increment_J"] = math.fsum(a["filmLoss"] for a in rows)*scale*speed
    r["numerical_J"] = r["projection_J"]+r["mixing_J"]
    r["water_error_J"] = r["work_J"]-r["numerical_J"]-r["export_J"]-r["energy_J"]
    if mass:
        initial_vz = -math.sin(math.radians(r["angle_in_deg"]))
        r["full_body_loss_J"] = .5*mass*speed**2*(1-last["vx"]**2-last["vz"]**2)
        r["weight_J"] = -mass*9.81*radius*(last["z"]-1+dt*(initial_vz-last["vz"])/2)
        r["body_error_J"] = r["full_body_loss_J"]+r["weight_J"]-r["work_J"]
    if mode == "steep" and r["status"] == "done":
        n = len(rows)
        assert n % 10 == 0 and abs(last["t"]-1)<1e-10
        bins = [10/math.pi*math.fsum(x["lift"] for x in rows[i*n//5:(i+1)*n//5]) for i in range(5)]
        r.update({f"C{i+1}":c for i,c in enumerate(bins)})
        r["mean_lateral"] = 2/math.pi*math.fsum(x["drag"] for x in rows)
        assert abs(sum(bins)/5-r["CF_integral"]) < 1e-10
        if case == "steep":
            r["levels_ok"] = (abs(r["CF_mean_peak"]/1.05-1)<=.25 and
                              abs(r["CF_late"]/targets[case][-1]-1)<=.25 and
                              abs(r["signed_steep"])>0)
        else:
            ref = targets[case]
            r["levels_ok"] = (all(abs(c-a)<=max(.08,.2*a) for c,a in zip(bins,ref)) and
                              abs(r["CF_integral"]/ref[5]-1)<=.15 and abs(r["mean_lateral"])<=.03)
    if mode == "early" and r["status"] == "done":
        r["levels_ok"] = abs(r["error_B_pct"])<=30 and abs(r["error_L_pct"])<=20
    if mode == "miloh" and r["status"] == "done":
        n = len(rows)
        assert n%5 == 0 and abs(last["z"]) < 1e-10
        for col,axis in [("drag","B"),("lift","L")]:
            bins = [10/math.pi/last["t"]*math.fsum(x[col] for x in rows[i*n//5:(i+1)*n//5]) for i in range(5)]
            r.update({f"{axis}{i+1}":c for i,c in enumerate(bins)})
            r[axis+"mean"] = sum(bins)/5
    if mode == "shot":
        r["direct_pct"] = 100*r["filmB_mNs"]/r["B_mNs"] if r["B_mNs"] else ""
        r["numerical_pct"] = 100*r["numerical_J"]/r["work_J"] if r["work_J"] else ""
        if end:
            p = observed[case]
            for k,field in [("speed","exit_speed_m_s"),("vx","vx_m_s"),("angle","exit_angle_deg")]:
                key = {"speed":"measured_exit_m_s","angle":"measured_exit_deg","vx":"measured_vx_out_m_s"}[k]
                r[k+"_error"] = r[field]-float(p[key])
            limit = max(.5,.1*(speed-float(p["measured_exit_m_s"])))
            r["levels_ok"] = max(abs(r["speed_error"]),abs(r["vx_error"]))<=limit and abs(r["angle_error"])<=.30
            r["inferred_B_mNs"] = float(p["inferred_brake_Ns"])*1000
            r["last_0.1ms_B_mNs"] = r["frame_before_dvx_m_s"]*mass*1000
    return r

def placement(folder, table):
    for group in folder.glob("group-*"):
        node = group.name.split("-")[-1]
        jobs = group.read_text().splitlines()
        runs = [table[folder.name,line.split()[0]] for line in jobs]
        steps = sum(r["steps"] for r in runs)
        longest = max((r["wall_s"] for r in runs if r["wall_s"]),default=0)
        samples = []
        last = 0
        for line in (folder/"placement").read_text().splitlines():
            t,pid,n,rest = line.split(" ",3)
            if n != node:
                continue
            last = float(t)
            pages = dict(re.findall(r"'N([0-9]+)': ([0-9]+)",rest))
            if not pages:
                continue
            cores = ast.literal_eval(rest.split(" Counter")[0])
            total = sum(map(int,pages.values()))
            samples.append((cores,float(rest.split()[-2]),total,total-int(pages.get(n,0))))
        # Launcher and shutdown can appear in the raw samples. Use the
        # longest concurrent case for throughput, even for brief tests.
        full = [s for s in samples if len(s[0]) == len(jobs)]
        item = dict(batch=folder.name,domain=node,workers=len(jobs),samples=len(samples),
                    steps_s=steps/longest if longest else "",team_samples=len(full))
        if full:
            item["team_CPUs"] = " ".join(map(str,sorted({c for s in full for c in s[0]})))
            item["team_remote_max"] = max(s[3] for s in full)
            item["team_peak_cpu"] = max(s[1] for s in full)
        if samples:
            item["CPUs"] = " ".join(map(str,sorted({c for s in samples for c in s[0]})))
            for i,k in enumerate(("peak_cpu","peak_pages","peak_remote"),1):
                item[k] = max(s[i] for s in samples)
        yield item

def score(table):
    tests = [(case,"C",targets[case],1) for case in ("drop6","fixed6")]
    for scale in [1,.5]:
        tests.extend([("miloh","B",[.0416233,.1717978,.3185891,.4584522,.5807783,.3142481],scale),
                      ("miloh","L",[.5469219,.6429375,.489,.282875,.0893125,.4102094],scale)])
    for case,axis,ref,scale in tests:
        group = [r for r in table if r["case"] == case and r["status"] == "done"]
        if not group:
            continue
        def at(pitch,steps):
            return next(r for r in group if r["h_R"] == pitch and r["steps"] == steps and r["outer_R"] == 8)
        try:
            f,m,t = at(.05,400), at(.06667,400), at(.05,200)
        except StopIteration:
            print("Incomplete comparison",case)
            continue
        cols = [axis+str(i) for i in range(1,6)] + ["CF_integral" if axis=="C" else axis+"mean"]
        for i,col in enumerate(cols):
            a,c = ref[i]*scale,f[col]
            brake = axis == "B"
            tol = max(.04,.3*a) if brake else max(.08,.2*a)
            change = max(.025,.15*a) if brake else max(.05,.1*a)
            if i==5:
                tol,change = (.25 if brake else .15)*a,None
            yield dict(case=case,interval=col,scale=scale,target=a,computed=c,error=c-a,allowance=tol,
                       mesh_delta=c-m[col],time_delta=c-t[col],change_limit=change,
                       inside=abs(c-a)<=tol and (change is None or
                           max(abs(c-m[col]),abs(c-t[col]))<=change))

def run(root, batches):
    table, samples = {}, []
    for batch in batches:
        folder = root/batch
        keys = ["program","inputs","placement"]
        for job in (folder/"inputs").read_text().splitlines():
            name = job.split()[0]
            keys.extend([name+".csv",name+".status"])
            assert (batch,name) not in table
            table[batch,name] = report(folder,job)
        for key in keys:
            assert (folder/key).read_bytes() == (store/"runs"/batch/key).read_bytes(), (batch,key)
        samples.extend(placement(folder,table))
    rows = list(table.values())
    shots = sorted((r for r in rows if r["case"].startswith("W")),
                   key=lambda r:(r["case"],r["scheme"],r["outer_R"],r["skin"]))
    for r in shots:
        base = next((b for b in shots if b["case"]==r["case"] and b["use"]=="frozen"
                     and b["outer_R"]==4 and b["event"]=="exit"),None)
        if base and r["event"]=="exit":
            r["dvx_m_s"] = r["vx_m_s"]-base["vx_m_s"]
            r["brake_removed_pct"] = 100*(1-r["B_mNs"]/base["B_mNs"])
        print(r["run"],r["event"],*(f"{r[k]:.7g}" for k in
            ("vx_m_s","vz_m_s","B_mNs","filmB_mNs","pullB_mNs","min_total_Pa","numerical_pct") if k in r))
    scores = list(score(rows))
    for k in ("max_dm","max_dx","max_dz","max_dE","closure_Ns","brake_split_error_mNs",
              "sector_error_Ns","water_error_J","body_error_J","max_wall_error"):
        if any(k in r for r in rows):
            print(k,max((abs(r[k]),r["run"]) for r in rows if k in r),flush=True)
    print(len(rows),"attempts",len(shots),"shots")
    for r in rows:
        if r["status"]!="done":
            print(r["batch"],r["run"],r["status"])
    for key,records in [("table",rows),("shots",shots),("placement",samples),("force",scores)]:
        if records:
            name = "v1-"+key+".csv"
            save(name,records)
            assert Path(name).read_bytes()==(store/name).read_bytes()

if __name__ == "__main__":
    if len(sys.argv)>1 and sys.argv[1]=="archive":
        with tempfile.TemporaryDirectory(dir=".") as scratch:
            root = Path(scratch)
            batches = sys.argv[2:] or sorted(p.name for p in (store/"runs").iterdir())
            for batch in batches:
                shutil.copytree(store/"runs"/batch,root/batch)
            run(root,batches)
    else:
        run(Path("runs"),sys.argv[1:])
