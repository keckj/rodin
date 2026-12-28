# Distributed under the Boost Software License, Version 1.0.
"""Reduce trajectories on the assigned node. No interpolation beyond a recorded step."""
import csv
import json
import math
import os
from pathlib import Path
import sys
import numpy as np
from Campaign import cases, root, archive

mass, g, R = .001397, 9.81, .0035
exits = [(56.81, .94, .0015), (50.86, 2.68, .0025),
         (47.42, 3.26, None), (38.75, 4.32, None), (6.22, 5.57, .046)]
dry = {.53: (1.338, .896, 22), 1.53: (1.627, .828, 28), 2.26: (1.663, .793, 30)}


def history(path):
    a = np.atleast_1d(np.genfromtxt(path / "history.csv", delimiter=",", names=True))
    assert np.all(np.diff(a["time"]) > 0) and a["time"][0] == 0
    return a.view(np.recarray)


def control():
    a, b = [history(root / "runs" / k) for k in ("dense", "sparse")]
    assert len(a) == len(b) and a.time[-1] >= 80e-6-1.e-12
    assert a.iz[-1] > 0 and b.iz[-1] > 0
    for key in ["vx", "vz", "ix", "iz", "closure"]:
        print(key, "dense", a[key][-1], "sparse", b[key][-1],
              "max difference", max(abs(a[key]-b[key])))
    # Same contact constraints up to the accepted gap. The end speed test
    # is 500 times tighter than the smallest experimental speed allowance.
    assert max(np.hypot(a.vx-b.vx, a.vz-b.vz)) < .001
    assert max(a.closure.max(), b.closure.max()) < 1.e-10


def measured(i):
    v, angle = cases[i-1]
    row = dict(case=f"W{i}", input_m_s=v, input_deg=angle,
               measured_event="exit" if i <= 5 else "entry")
    if i <= 5:
        u, beta, t = exits[i-1]
        vx2 = u * math.cos(math.radians(beta))
        brake = mass * (v * math.cos(math.radians(angle)) - vx2)
        dz = mass * (u * math.sin(math.radians(beta)) + v * math.sin(math.radians(angle)))
        row.update(measured_exit_m_s=u, measured_exit_deg=beta, observed_duration_s=t,
                   inferred_brake_Ns=brake, inferred_dpz_Ns=dz, measured_vx_out_m_s=vx2,
                   inferred_lift_Ns=dz + mass*g*t if t else None)
    return row


def water(row, a, args, path):
    h, hz, layer, reach, width, dt, end, spin, mu = map(float, args[2:11])
    depth = max(0., 1 - min(a.z)/R)
    chord = 2 * math.sqrt(max(0., 1 - max(0., 1-depth)**2))
    row.update(h_R=h, hz_R=hz, layer_R=layer, reach_R=reach, wall_R=width, dt_us=dt,
               spin_ratio=spin, shear_cap=mu, initial_nodes=a.nodes[0], initial_tets=a.cells[0],
               depth_R=depth, initial_dz_intervals=min(layer, depth)/hz,
               max_chord_pitches=chord/h, max_penetration_m=max(a.penetration),
               time_at_depth_s=a.time[np.argmin(a.z)], min_quality=min(a.qmin),
               max_nodal_mass_defect=max(a.defect), mmg_fits=int(a.fits[-1]),
               closure_Ns=max(a.closure), volume_drift=max(abs(a.volume/a.volume[0]-1)),
               last_time_s=a.time[-1], last_x_R=a.x[-1]/R, last_z_R=a.z[-1]/R,
               last_vx_m_s=a.vx[-1], last_vz_m_s=a.vz[-1], wall_s=a.wall[-1],
               last_brake_Ns=-a.ix[-1], last_lift_Ns=a.iz[-1])
    if len(a) > 1:
        row.update(peak_dvx_m_s=max(abs(np.diff(a.vx))), peak_dvz_m_s=max(abs(np.diff(a.vz))))
    if row["domain"] in ("window", "ale", "guard", "layers", "walls"):
        row["quality_warnings"] = 0
        if (path/"quality.csv").is_file():
            row["quality_warnings"] = len((path/"quality.csv").read_text().splitlines())
        row["outlet_repairs"] = 0
        if (path/"outlet.csv").is_file():
            row["outlet_repairs"] = len((path/"outlet.csv").read_text().splitlines())
        if (path/"window.csv").is_file():
            with (path/"window.csv").open() as stream:
                w = list(csv.DictReader(stream))
            if w:
                row.update(shifts=len(w),
                           shift_mass_kg=sum(float(t["water_kg_change"]) for t in w),
                           shift_px_Ns=sum(float(t["px_Ns_change"]) for t in w),
                           shift_pz_Ns=sum(float(t["pz_Ns_change"]) for t in w))
                if "nearest_R" in w[0]:
                    row["min_trailing_clearance_R"] = min(float(t["nearest_R"]) for t in w)
    ids = np.where((a.z[:-1] < R) & (a.z[1:] >= R) & (a.vz[1:] > 0))[0]
    if not len(ids):
        row["event"] = "entry" if a.time[-1] >= .050-1.e-12 and a.z[-1] < -R and a.vz[-1] < 0 else "censored"
        return
    k = ids[0]
    f = (R-a.z[k])/(a.z[k+1]-a.z[k])
    def at(v):
        return v[k] + f * (v[k+1]-v[k])
    vx, vz, t = at(a.vx), at(a.vz), at(a.time)
    speed, beta = math.hypot(vx, vz), math.degrees(math.atan2(vz, vx))
    expected_x = mass*(a.vx[0]-vx)
    expected_z = mass*(vz-a.vz[0]+g*t)
    assert math.hypot(expected_x+at(a.ix),expected_z-at(a.iz)) < 1.e-10
    assert math.hypot(at(a.tx),at(a.tz)) <= mu*at(a.normal) + 1.e-12
    row.update(event="exit", exit_time_s=t, exit_x_R=at(a.x)/R, exit_m_s=speed,
               exit_deg=beta, exit_vx_m_s=vx, exit_vz_m_s=vz, brake_Ns=-at(a.ix),
               lift_Ns=at(a.iz), sum_normal_Ns=at(a.normal), shear_x_Ns=at(a.tx),
               shear_z_Ns=at(a.tz), omega_rad_s=at(a.omega),
               observed_after_crossing_us=(a.time[-1]-t)*1.e6,
               complete_frame=a.time[-1]-t >= 100.e-6-1.e-12,
               after_delta_m_s=math.hypot(a.vx[-1], a.vz[-1])-speed,
               after_delta_deg=math.degrees(math.atan2(a.vz[-1], a.vx[-1]))-beta)
    if "measured_exit_m_s" in row:
        dv, da = speed - row["measured_exit_m_s"], beta - row["measured_exit_deg"]
        limit = max(.5, .1 * (row["input_m_s"] - row["measured_exit_m_s"]))
        row.update(speed_error_m_s=dv, angle_error_deg=da,
                   vx_error_m_s=vx-row["measured_vx_out_m_s"],
                   speed_limit_m_s=limit, within_exit_limits=abs(dv)<=limit and abs(da)<=.30)


def solid(row, a, args):
    height, dt, end, wall = map(float, args[1:5])
    peak, minimum, lag = dry[height]
    row.update(case="S", drop_m=height, estimated_launch_m_s=math.sqrt(2*g*height),
               measured_peak=peak, measured_min=minimum, measured_lag_ms=lag,
               solid_N=Path(args[0]).stem[1:], dt_us=dt, plate_G_per_R=wall,
               last_time_s=a.time[-1], max_penetration_m=-min(a.bottom),
               max_axis_difference=max(abs(a.width-a.width_y)), J_min=min(a.jmin),
               J_max=max(a.jmax), halvings=a.halvings[-1])
    if a.time[-1] < end * 1.e-6 - 1.e-12:
        row["event"] = "censored"
        return
    i = np.argmax(a.width[a.time<=.030])
    mask = np.where((a.time-a.time[i]>=.012) & (a.time-a.time[i]<=.038))[0]
    j = mask[np.argmin(a.width[mask])]
    t = (a.time[j]-a.time[i])*1.e3
    dp, dm, dlag = a.width[i]-peak, a.width[j]-minimum, t-lag
    with (archive / "fig12.csv").open() as stream:
        measured = [(float(r["t_from_peak_ms"]), float(r["width_over_D"]))
                    for r in csv.DictReader(stream) if float(r["height_m"]) == height
                    and float(r["t_from_peak_ms"]) <= 50]
    errors = [np.interp(a.time[i]+ms*.001, a.time, a.width)-w for ms,w in measured]
    row.update(width_rms_first_50ms=math.sqrt(np.mean(np.square(errors))),
               width_points=len(errors))
    row.update(event="dry", peak=a.width[i], minimum=a.width[j], peak_time_s=a.time[i],
               lag_ms=t, peak_error=dp, min_error=dm, lag_error_ms=dlag,
               within_dry_limits=max(abs(dp), abs(dm))<=.05 and abs(dlag)<=5)


def reduce():
    rows = []
    for path in sorted((archive / "runs").iterdir()):
        if path.name in ("dense", "sparse") or not (path / "command").exists():
            continue
        command = (path / "command").read_text().split()
        args = command[command.index("-c")+3:]
        status = (path / "code").read_text().strip() if (path / "code").exists() else "active"
        program = Path(command[command.index("-c")+2]).name
        row = dict(run=path.name, process_status=status, binary=program,
                   domain="dry" if path.name.startswith("S-") else
                   (args[-1] if args[-1] in ("window","ale","guard","layers","walls") else "strip"))
        if (path/"host").is_file():
            row["host"] = (path/"host").read_text().strip()
        if status != "active":
            log = (path/"log").read_text().strip().splitlines()
            row["stop"] = log[-1][:95] if log else "retired" if status=="-15" else status
        if path.name.startswith("W"):
            row.update(measured(int(path.name[1])))
        if not (path / "history.csv").exists() or status == "active":
            row["event"] = "unavailable"
        else:
            a = history(path)
            if path.name.startswith("W"):
                water(row, a, args, path)
            elif path.name.startswith("S-"):
                solid(row, a, args)
            else:
                continue
        samples = path / "placement.jsonl"
        if samples.exists():
            records = [json.loads(line) for line in samples.read_text().splitlines()]
            if records:
                last = records[-1]
                pages = sum(sum(s["pages"].values()) for s in records)
                remote = sum(p for s in records for n,p in s["pages"].items()
                             if int(n)!=s["node"])
                rate = last["rate"]
                if last["simulated"] > 1:
                    # The initial custom binary logger reported steps/s.
                    rate *= float(args[7])*1.e-6
                row.update(numa=last["node"], cpu=last["core"], cpu_fraction=last["load"],
                           sim_s_per_wall_s=rate, outside_pages=remote, sampled_pages=pages,
                           cpu_misses=sum(s["core"]!=s["cpu"] for s in records),
                           misplaced_samples=sum(int(s["core"]!=s["cpu"] or
                           any(int(n)!=s["node"] and p for n,p in s["pages"].items()))
                           for s in records), samples=len(records))
        rows.append(row)
    rows.sort(key=lambda r:(r.get("case",""), r["process_status"]!="0", r["run"]))
    main = ["case", "run", "binary", "domain", "process_status", "stop", "event",
            "input_m_s", "input_deg", "measured_event", "measured_exit_m_s", "measured_exit_deg",
            "exit_m_s", "exit_deg", "speed_error_m_s", "angle_error_deg", "vx_error_m_s",
            "inferred_brake_Ns", "inferred_dpz_Ns", "inferred_lift_Ns", "brake_Ns", "lift_Ns",
            "exit_time_s", "h_R", "hz_R", "dt_us", "spin_ratio", "shear_cap", "wall_R"]
    keys = main + list(dict.fromkeys(k for row in rows for k in row if k not in main))
    with (archive / "d1-table.csv").open("w") as out:
        writer = csv.DictWriter(out, keys, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    for row in rows:
        print(row["run"],row.get("event"),*[round(row[k],6) for k in
              ["exit_m_s","exit_deg","depth_R","peak","minimum","lag_ms"] if k in row])


def observations():
    rows = [measured(i) for i in range(1,8)]
    with (archive / "d1-observations.csv").open("w") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print((archive / "d1-observations.csv").read_text())


if __name__ == "__main__":
    if "observations" in sys.argv:
        observations()
    elif "control" in sys.argv:
        control()
    else:
        observations()
        reduce()
