# Distributed under the Boost Software License, Version 1.0.
"""Independent checks for the D1 laboratory comparisons. Run after Compare.py."""
import csv
import math
import numpy as np
from Compare import archive, history, mass, g, R


def save(name, rows):
    if not rows:
        return
    with (archive / name).open("w") as out:
        writer = csv.DictWriter(out, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def records(path):
    with (archive / path).open() as stream:
        return list(csv.DictReader(stream))


def reaction(row):
    # Reintegrate every half-domain water witness in SI, including the
    # fractional final step. Add the paired shear impulse independently.
    path = archive / "runs" / row["run"]
    a = history(path)
    t = float(row["exit_time_s"])
    k = np.searchsorted(a.time, t)
    fraction = (t-a.time[k-1]) / (a.time[k]-a.time[k-1])
    ids, nx, nz = np.loadtxt(path / "cuts.csv", delimiter=",", skiprows=1,
                             usecols=(0,8,9), unpack=True, ndmin=2)
    assert np.all(ids >= 1) and np.all(ids <= a.step[-1])
    w = np.where(ids<k, 2., np.where(ids==k, 2*fraction, 0.))
    x = float(w @ nx) + np.interp(t, a.time, a.tx)
    z = float(w @ nz) + np.interp(t, a.time, a.tz)
    brake = mass*(a.vx[0]-np.interp(t, a.time, a.vx))
    lift = mass*(np.interp(t, a.time, a.vz)-a.vz[0]+g*t)
    err = math.hypot(x+brake, z-lift)
    assert err < 1.e-10, (row["run"], err)
    return dict(run=row["run"], exit_time_s=t, momentum_brake_Ns=brake,
                momentum_lift_Ns=lift, cuts_brake_Ns=-x, cuts_lift_Ns=z, error_Ns=err,
                peak_loaded_area_mm2=max(a.wet[:k+1])*1.e6,
                min_bottom_mm=(min(a.z[:k+1])-R)*1.e3,
                max_reactions_per_step=int(max(np.bincount(ids[w>0].astype(int)))))


def prefixes():
    pairs = [("dense", key) for key in ("sparse","check-local","check-ring")]
    for i in range(1,5):
        suffix = "-m0-t0-s0-f0-b3-l240-layers"
        pairs.append((f"W{i}-local", f"W{i}"+suffix))
    pairs += [(f"W1-wide-{grid}{t}", f"W1-ring-{grid}{t}")
              for grid in ("c","t") for t in (0,1)]
    values = []
    for left,right in pairs:
        paths = [archive / "runs" / k for k in (left,right)]
        if any(not (p/"code").exists() for p in paths):
            continue
        a,b = map(history, paths)
        n = min(len(a),len(b))
        assert np.allclose(a.time[:n], b.time[:n], rtol=0, atol=1.e-14)
        values.append(dict(reference=left, other=right, time_s=a.time[n-1],
                           max_abs_vx_m_s=max(abs(a.vx[:n]-b.vx[:n])),
                           max_abs_vz_m_s=max(abs(a.vz[:n]-b.vz[:n])),
                           max_abs_z_mm=1.e3*max(abs(a.z[:n]-b.z[:n]))))
    save("d1-prefixes.csv",values)


def silicone(runs):
    measured = records("fig12.csv")
    save("d1-fig12.csv", measured)
    samples = []
    for h in (".53","1.53","2.26"):
        data = {}
        for n in (4,6,8):
            run = f"S-{float(h)}-n{n}-d10-p400"
            if runs.get(run,{}).get("event") != "dry":
                return
            a = history(archive / "runs" / run)
            data[n] = (1.e3*(a.time-float(runs[run]["peak_time_s"])),a.width)
        for m in measured:
            t = float(m["t_from_peak_ms"])
            if float(m["height_m"]) != float(h) or t > 50:
                continue
            row = dict(height_m=float(h), ms_from_peak=t,
                       measured_width_D=float(m["width_over_D"]))
            for n,(time,width) in data.items():
                assert time[0] <= t <= time[-1]
                row[f"computed_N{n}_width_D"] = np.interp(t,time,width)
            samples.append(row)
    save("d1-width.csv",samples)


def convergence(runs):
    rows = []
    pairs = [(i,"planned",0) for i in range(1,8)]
    pairs += [(1,"intermediate",0)] + [(i,"smaller_steps",1) for i in range(5,8)]
    for i,series,first in pairs:
        grid = [runs.get(f"W{i}-m{f}-t{t}-s0-f0-b3-l240-layers",{})
                for f in (0,1) for t in (first,first+1)]
        if series=="intermediate":
            grid[2:] = [runs.get(f"W1-middle-t{t}",{}) for t in (0,1)]
        if not all(r.get("event")=="exit" and r["complete_frame"]=="True" for r in grid):
            continue
        record = dict(case=f"W{i}", series=series, large_us=grid[0]["dt_us"],
                      small_us=grid[1]["dt_us"], coarse_h_R=grid[0]["h_R"], fine_h_R=grid[2]["h_R"])
        ok = True
        for key, suffix in (("exit_m_s","m_s"),("exit_deg","deg"),("exit_vx_m_s","vx_m_s")):
            a,b,c,d = [float(r[key]) for r in grid]
            dt = max(abs(a-b),abs(c-d))
            dh = max(abs(a-c),abs(b-d))
            record["step_change_"+suffix] = dt
            record["grid_change_"+suffix] = dh
            record["span_"+suffix] = max(a,b,c,d)-min(a,b,c,d)
            if i<=5 and key != "exit_vx_m_s":
                tolerance = float(grid[-1]["speed_limit_m_s"]) if key=="exit_m_s" else .3
                ok &= max(dt,dh) <= tolerance/2
        record["within_refinement_limits"] = ok if i<=5 else ""
        record["within_exit_limits"] = grid[-1]["within_exit_limits"]
        record["resolved_pass"] = ok and grid[-1]["within_exit_limits"]=="True" if i<=5 else False
        record["min_vx_error_m_s"] = min(float(r["vx_error_m_s"]) for r in grid) if i<=5 else ""
        record["brake_deficit"] = (float(grid[-1]["vx_error_m_s"]) >
             record["span_vx_m_s"] + float(grid[-1]["speed_limit_m_s"])) if i<=5 else ""
        rows.append(record)
    save("d1-refinement.csv", rows)


if __name__ == "__main__":
    runs = {r["run"]:r for r in records("d1-table.csv")}
    prefixes()
    silicone(runs)
    convergence(runs)
    audits = [reaction(r) for r in runs.values()
              if r["domain"] in ("layers","walls") and r["event"]=="exit"]
    save("d1-reactions.csv",audits)
    if audits:
        print("Exit histories",len(audits),"worst impulse discrepancy in N s",
              max(r["error_Ns"] for r in audits))
    for group in ("dry","layers","walls"):
        entries=[r for r in runs.values() if r["domain"]==group and r["samples"]
                 and r["process_status"]!="active"]
        if entries:
            print(group, len(entries), "CPU misses",sum(int(r["cpu_misses"]) for r in entries),
                  "remote pages",sum(int(r["outside_pages"]) for r in entries),
                  "of",sum(int(r["sampled_pages"]) for r in entries),
                  "median CPU fraction",np.median([float(r["cpu_fraction"]) for r in entries]))
