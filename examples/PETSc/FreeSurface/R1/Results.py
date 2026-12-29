# Distributed under the Boost Software License, Version 1.0.
"""Score accepted states, retain incomplete observations and verify archive copies."""
import csv
import filecmp
import math
from pathlib import Path
import shutil
import sys
import numpy as np
from Campaign import root, archive
from Compare import R, history, water, measured
from Reduce import placement, budgets
import Soft


def write(name, records):
    if not records:
        return
    local = Path("out")/("r1-"+name+".csv")
    with local.open("w") as stream:
        writer = csv.DictWriter(stream, list(dict.fromkeys(k for r in records for k in r)),
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    shutil.copyfile(local, archive/local.name)


def read(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def edges(data, first, last):
    # The outermost witness in each occupied azimuthal sector is a proxy
    # for the wetted edge. Do not silently fill missing sectors.
    k, nx, ny, nz = data.T
    polar = np.degrees(np.arccos(np.clip(-nz, -1, 1)))
    sector = np.minimum(5, (np.degrees(np.arctan2(abs(ny), nx))/30).astype(int))
    end = np.full((last-first, 6), -1.)
    keep = (k > first) & (k <= last)
    np.maximum.at(end, (k[keep].astype(int)-first-1, sector[keep]), polar[keep])
    for part in end.T:
        measured = part[part >= 0]
        if len(measured):
            yield dict(coverage=len(measured)/len(part), minimum=measured.min(),
                       median=np.median(measured), maximum=measured.max())
        else:
            yield dict(coverage=0.)


def force(path, row, a, data):
    name = path.name
    n = int(name.split("-")[-1])
    angle = math.radians(row["input_deg"])
    v = row["input_m_s"]
    scale = 500*v*v*math.pi*R**2
    dt = a.time[1]
    d = 1-a.z/R
    np.testing.assert_allclose(d, a.step/n, rtol=0, atol=1e-11)
    assert max(a.velocity_error_m_s) < 1e-10
    k = data[:, 0].astype(int)
    budgets(path, a, row, a.time[-1])
    row["input_work_J"] = -a.ix[-1]*a.vx[0]-a.iz[-1]*a.vz[0]
    if "mixing_sum" in row:
        row["mixing_fraction"] = row["mixing_sum"]/row["input_work_J"]
        row["loss_fraction"] = -row["afterTransfer_J"]/row["input_work_J"]
    pr, tr = (np.atleast_1d(np.genfromtxt(path/(key+".csv"), delimiter=",", names=True))
              for key in ("projection", "transfer"))
    load = data[:, 7]
    nx, ny, nz = data[:, 17:20].T
    assert np.allclose(load*nx, -data[:, 8], rtol=0, atol=1e-15)
    assert np.allclose(load*nz, -data[:, 9], rtol=0, atol=1e-15)
    polar = np.degrees(np.arccos(np.clip(-nz, -1., 1.)))
    touch = np.loadtxt(path/"touch.csv", delimiter=",", skiprows=1, ndmin=2)
    if not touch.size:
        touch = np.empty((0, 4))
    high = np.flatnonzero((load > 0) & (polar > 45))
    if len(high):
        row["first_past45_R"] = k[high[0]]/n
    B = -np.diff(a.ix)/(scale*dt)
    L = np.diff(a.iz)/(scale*dt)
    ca, sa = math.cos(angle), math.sin(angle)
    D, lift = B*ca+L*sa, L*ca-B*sa
    row.update(radius_steps=n, peak_D=max(D), peak_D_depth_R=d[D.argmax()+1],
               last_touch_deg=max(np.degrees(np.arccos(np.clip(-touch[touch[:,0]==len(B),3],-1,1))),
                                  default=None))
    for j in range(len(B)):
        curve.append(dict(run=name, depth_mid_R=(j+.5)/n, B=B[j], L=L[j], drag=D[j], lift=lift[j]))
    if len(B) == n:
        row.update(mean_B=B.mean(), mean_L=L.mean(), mean_drag=D.mean(), mean_lift=lift.mean())
        width = n//20
        row["peak_05R"] = max(np.convolve(D, np.ones(width)/width, "valid"))
        if row["input_deg"] == 90:
            for j in range(1, 5):
                row[f"C_{j}0"] = L[j*n//10-width:j*n//10+width].mean()
    for b in range(5):
        lo, hi = b*n//5, (b+1)*n//5
        if hi > len(B):
            break
        r = dict(run=name, depth_lo=b/5, depth_hi=(b+1)/5, B=B[lo:hi].mean(),
                 L=L[lo:hi].mean(), drag=D[lo:hi].mean(), lift=lift[lo:hi].mean())
        for sign, valid in (("push",load>0),("pull",load<0)):
            take = valid & (k>lo) & (k<=hi)
            rate = 2*load[take]/(scale*dt*(hi-lo))
            r[sign+"_B"] = rate@nx[take]
            r[sign+"_L"] = -rate@nz[take]
            r[sign+"_L_past60"] = -rate@(nz[take]*(polar[take]>=60))
        for key in ("B","L"):
            assert abs(r["push_"+key]+r["pull_"+key]-r[key]) < 1.e-10
        if min(len(pr), len(tr)) >= hi:
            # Divide each recorded half-domain work by the full dynamic
            # force scale times travel distance. A positive entry is loss.
            c = 2/(scale*v*(hi-lo)*dt)
            for key in ("contact", "pressure", "projection", "afterTransfer"):
                r[key+"_loss"] = -c*pr[key][lo:hi].sum()
            for key in ("mixing", "near", "total"):
                r[key+"_loss"] = c*tr[key][lo:hi].sum()
            assert abs(sum(r[key+"_loss"] for key in
                           ("contact","pressure","projection","total"))-
                       r["afterTransfer_loss"]) < 1.e-9
            r["remainder"] = r["drag"]-r["afterTransfer_loss"]
        bins.append(r)
        for label, src in (("geometric", touch), ("loaded", data[load>0][:, [0,17,18,19]])):
            for sector, stats in enumerate(edges(src, lo, hi)):
                separation.append(dict(run=name, depth_lo=b/5, depth_hi=(b+1)/5,
                                       kind=label, azimuth_lo_deg=30*sector, **stats))
        sides = ("all",) if row["input_deg"] == 90 else ("front", "rear")
        total = np.zeros(2)
        for part in sides:
            select = (k>lo) & (k<=hi)
            if part != "all":
                select &= (nx >= 0) if part == "front" else (nx < 0)
            for theta in range(0, 180, 10):
                take = select & (polar >= theta) & (polar < theta+10 if theta<170 else polar<=180)
                area = (2*math.pi*R**2/len(sides))*(math.cos(math.radians(theta))-
                                                    math.cos(math.radians(theta+10)))
                # Impulse normal to the sphere per entire spherical area-time.
                rate = 2*load[take]/((hi-lo)*dt)
                p = rate.sum()/area
                force_xz = np.array([rate@nx[take], -rate@nz[take]])/scale
                total += force_xz
                pressure.append(dict(run=name, depth_lo=b/5, depth_hi=(b+1)/5, part=part,
                                     polar_lo_deg=theta, polar_hi_deg=theta+10,
                                     p_Pa=p, Cp=p/(500*v*v), B=force_xz[0], L=force_xz[1]))
        np.testing.assert_allclose(total, [r["B"], r["L"]], rtol=0, atol=1e-10)
    print(name, row["status"], "depth", round(d[-1], 5), "B L",
          [(round(float(r["B"]),4),round(float(r["L"]),4)) for r in bins if r["run"]==name])


def rigid(path, row):
    cmd = (path/"command").read_text().split()
    args = cmd[cmd.index("-c")+3:]
    v, angle, h, hz, layer, reach, width, dt, end, spin, mu = map(float, args[:11])
    mode, label = args[11:]
    row.update(program=Path(cmd[cmd.index("-c")+2]).name, mode=mode, treatment=label,
               input_m_s=v, input_deg=angle, h_R=h, hz_R=hz, layer_R=layer,
               wall_R=width, dt_us=dt, floor_R=width if mode=="driven" else max(4.5,width))
    if row["program"] in ("PETSc_New", "PETSc_Pair"):
        row["excluded"] = "stale Motion.cpp object after E2 build"
    if not (path/"history.csv").exists() or (path/"history.csv").stat().st_size == 0:
        return
    a = history(path)
    if not len(a):
        return
    row.update(last_time_s=a.time[-1], last_vz_m_s=a.vz[-1], wall_s=a.wall[-1],
               depth_R=1-min(a.z)/R, last_z_R=a.z[-1]/R, nodes=a.nodes[0], cells=a.cells[0],
               min_quality=min(a.qmin), max_nodal_mass_defect=max(a.defect),
               max_penetration_m=max(a.penetration), steps=len(a)-1)
    if len(a) < 2:
        return
    if mode.startswith("driven") or mode == "reference":
        if row["status"] == "0" and a.time[-1] >= end*1e-6-1e-14:
            row.update(event="prescribed", mean_B_N=-a.ix[-1]/a.time[-1],
                       mean_L_N=a.iz[-1]/a.time[-1])
        if mode == "reference":
            row.update(physical_dt_us=dt*.02223/R, physical_radius_m=.02223)
            if row["event"] == "prescribed":
                row.update(physical_mean_B_N=row["mean_B_N"]*(.02223/R)**2,
                           physical_mean_L_N=row["mean_L_N"]*(.02223/R)**2)
    else:
        row.update(domain="layers")
        if path.name.startswith("W"):
            row.update(measured(int(path.name[1])))
        water(row, a, args, path)
        assert row["closure_Ns"] < 1e-9
        if mode == "through":
            down = (a.z <= -R) & (a.vz < 0) & (a.z/R+row["floor_R"]>2)
            steps = math.ceil(100/dt)
            ok = np.flatnonzero(np.convolve(down.astype(int), np.ones(steps+1),"full")==steps+1)
            if len(ok):
                row["immersion_s"] = a.time[ok[0]]
            if row["status"] == "0" and row["event"] != "exit":
                row["event"] = "depth limit" if row["depth_R"] >= 3.5 else "time limit"
    if row["status"] != "0":
        row["event"] = "failed"
    w = read(path/"window.csv")
    if w:
        for dst, src in (("shift_mass_kg","water_kg_change"), ("shift_px_Ns","px_Ns_change"),
                         ("shift_pz_Ns","pz_Ns_change")):
            row[dst] = sum(float(r[src]) for r in w)
        row["min_trailing_clearance_R"] = min(float(r["nearest_R"]) for r in w)
    change = np.zeros(len(a))
    for t in w:
        j = int(t["step"])+1
        if j < len(a):
            change[j] += float(t["water_kg_change"])/1000
    retry = (path/"retry.csv").read_text().splitlines() if (path/"retry.csv").exists() else []
    row.update(volume_residual_m3=max(abs(a.volume-a.volume[0]-change.cumsum())),
               retries=len(retry), deferred=sum("deferred" in line for line in retry),
               shifts=len(w), taper_within_radius=any(float(r["nearest_R"])<=1 for r in w))
    assert row["volume_residual_m3"] < 1e-12
    data = np.loadtxt(path/"cuts.csv", delimiter=",", skiprows=1, ndmin=2,
                      usecols=(0,7,8,9,17,18,19) if mode!="reference" else None)
    if data.size:
        data = data[data[:, 0] < len(a)]
        j = 8 if mode=="reference" else 2
        residuals = [2*np.bincount(data[:,0].astype(int), data[:,j+i],
                                   minlength=len(a)).cumsum()-u for i,u in enumerate((a.ix,a.iz))]
        row["cut_closure_Ns"] = max(np.hypot(*residuals))
        assert row["cut_closure_Ns"] < 1e-9
        if mode == "reference" and "excluded" not in row:
            force(path, row, a, data)
    if mode != "reference":
        print(path.name, row["status"], row["event"], row["last_time_s"], row["depth_R"],
              row["retries"], row["deferred"], row.get("vx_error_m_s"), row["stop"][:80])


rows, bins, curve, pressure, separation = [], [], [], [], []
soft = {}
verified = 0
folders = sorted((root/"runs").iterdir())
if any(p.name.startswith("S_") for p in folders):
    Soft.score()
    soft = {r["run"]:r for r in read("out/e1-soft.csv")}
for path in folders:
    name = path.name
    dest = archive/"runs"/name
    status = (dest/"code").read_text().strip() if (dest/"code").exists() else "active"
    row = dict(run=name, status=status, event="incomplete" if status=="active" else "failed")
    rows.append(row)
    if status == "active":
        print(name, "active")
        continue
    for f in path.iterdir():
        if f.is_file() and f.name != "code":
            assert filecmp.cmp(f, dest/f.name, shallow=False), f
            verified += 1
    row["stop"] = (path/"log").read_text().strip().split("\n")[-1][-220:]
    placement(path, row)
    if name in soft:
        row.update(soft[name])
        row.update(program="PETSc_Soft", mode="skip", h_R=.20, hz_R=.20,
                   input_m_s=row["speed"], input_deg=row["angle_deg"])
    else:
        rigid(path, row)
        if "excluded" in row:
            row["event"] = "excluded"
write("table", rows)
write("pressure", pressure)
write("separation", separation)
write("bins", bins)
write("curve", curve)
print("Archived files checked", verified)
for k in ("samples","cpu_miss","pages","remote"):
    print(k, sum(int(r.get(k,0) or 0) for r in rows))
for k in ("load","throughput","cut_closure_Ns","closure_Ns","volume_residual_m3"):
    values = [float(r[k]) for r in rows if r.get(k) not in (None,"")]
    if values:
        print(k, min(values), np.median(values), max(values))
if "--final" in sys.argv:
    assert not any(r["status"]=="active" for r in rows)
    assert {r["run"] for r in rows} == {p.name for p in (archive/"runs").iterdir()}
