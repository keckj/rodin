# Distributed under the Boost Software License, Version 1.0.
"""Independent kinetic balance from accepted states and reflected support loads."""
import csv
from collections import defaultdict
import numpy as np
from Compare import R


def records_on_disk(path, partial):
    """A stopped worker can leave its final buffered row incomplete."""
    with path.open() as stream:
        for line in stream:
            if not partial or line.endswith("\n"):
                yield line


def ledger(path, a, row, steps, sector_x=None):
    """Compare the mass-metric kick, transpose work and complete step separately."""
    speed = row["speed"]
    free = row["mode"] in ("drop", "sectorDrop")
    quadrant = row["mode"].startswith("sector")
    mirror = 2 if quadrant else 1
    mass = 1000 * R**3
    momentum = mass * speed
    energy = momentum * speed
    stages = defaultdict(list)
    partial = row.get("status", "active") in ("censored", "active")
    for record in csv.DictReader(records_on_disk(path/"budget.csv", partial)):
        stages[record["stage"]].append(record)
    pr, tr = (np.atleast_1d(np.genfromtxt(records_on_disk(path/(key+".csv"), partial),
                                          delimiter=",", names=True))
              for key in ("projection", "transfer"))
    n = min(len(pr), len(tr), len(a)-1, len(stages["end"]))
    row["ledger_steps"] = n
    if not n:
        return
    pr, tr = pr[:n], tr[:n]
    for data in (pr, tr):
        for field in data.dtype.names:
            if field != "step":
                data[field] *= mirror
    k = np.arange(1, n+1)
    for indices in (pr["step"], tr["step"]):
        np.testing.assert_array_equal(indices, k)

    def state(label, quantity="energy"):
        rows = stages[label][:n]
        np.testing.assert_array_equal([int(r["step"]) for r in rows], k)
        return mirror * np.array([float(r[quantity]) for r in rows])

    def residual(key, *terms, unit=energy):
        worst = np.maximum.reduce([np.abs(x) for x in terms]) / unit
        row[key] = max(worst)
        for record, value in zip(records, worst):
            record[key] = value

    records = [dict(run=path.name, step=i) for i in k]
    # The body velocities straddle two equal gravity half kicks. They
    # cancel in the arithmetic mean across the contact impulse.
    dt = np.diff(a.time[:n+1])
    vx, vz = a.vx[:n+1], a.vz[:n+1]
    ix, iz = np.diff(a.ix[:n+1]), np.diff(a.iz[:n+1])
    wall = -(ix*(vx[:-1]+vx[1:]) + iz*(vz[:-1]+vz[1:]))/2
    body = np.zeros(n)
    weight = np.zeros(n)
    if free:
        ratio = .02223 / R
        m = .578 / ratio**3
        kick = -9.81 * ratio * dt / 2
        weight = m * kick * (vz[:-1] + vz[1:])
        body = .5 * m * np.diff(vx**2 + vz**2)
        residual("body_impulse", m*np.diff(vx)-ix, m*(np.diff(vz)-2*kick)-iz,
                 unit=momentum)
        residual("body_work", body - weight + wall, (ix**2+iz**2)/(2*m) + 2*pr["recoil"])
    # PressureEnd comes from the independently contracted D^T p at
    # accepted u. The half-domain projection file uses p^T (D u).
    residual("adjoint_error", state("pressureEnd") - 2*pr["pressure"])
    sources = ("gravity", "explicit")
    loads = ("pressure", "ball", "floor", "walls")
    # Before x reflection the sector carries a horizontal impulse that
    # vanishes on the full body. Compare the local cut sum in that case.
    for field, imp in [("px", sector_x[:n] if quadrant else ix), ("pz", iz)]:
        residual(field + "_error",
                 state("predicted", field)-state("start", field)
                 -sum(state(s, field) for s in sources),
                 state("projected", field)-state("predicted", field)
                 -sum(state(s, field) for s in loads),
                 state("ball", field)+imp,
                 state("end", field)-state("projected", field), unit=momentum)
    residual("mass_error", state("end", "mass")-state("start", "mass"),
             state("end", "mass")-state("start", "mass")[0], unit=mass)
    delta = state("projected") - state("predicted")
    transfer = state("projected") - state("end")
    projection = wall - delta
    residual("predictor_error", state("predicted")-state("start")-sum(state(s) for s in sources))
    residual("projection_error", delta-sum(state(s) for s in loads),
             projection + 2*pr["net"],
             projection + 2*sum(pr[s] for s in ("contact", "pressure", "projection", "recoil")))
    residual("transfer_error", transfer - 2*tr["total"],
             state("projected")-state("donor")-2*tr["mixing"],
             state("donor")-state("balanced")-2*(tr["correction"]+tr["contraction"]),
             state("balanced")-state("end")-2*(tr["remesh"]+tr["remeshCap"]))
    change = state("end") - state("start") + body
    supply = state("gravity") + state("explicit") + (weight if free else wall)
    residual("step_error", change - supply - 2*pr["afterTransfer"],
             change - supply + projection + transfer)
    # The explicit viscosity and surface forces enter the kinetic identity,
    # but a positive predictor contribution is not external driving work.
    # Conservatively flag net kinetic gains over wall and gravity work.
    retained = state("gravity") + (weight if free else wall) - change
    series = dict(projection=projection, transfer=transfer, mixing=2*tr["mixing"],
                  full_loss=retained,
                  contact=-2*pr["contact"], stabilization=-2*pr["pressure"],
                  water_kick=-2*pr["projection"], recoil=-2*pr["recoil"],
                  correction=2*tr["correction"], contraction=2*tr["contraction"],
                  wall=wall, body_weight=weight, water_gravity=state("gravity"),
                  explicit=state("explicit"), kinetic_change=change)
    for label, values in series.items():
        scaled = values / energy
        assert np.isfinite(scaled).all()
        row[label+"_sum"] = scaled.sum()
        row[label+"_gross"] = abs(scaled).sum()
        row[label+"_min"] = min(scaled)
        if label in ("projection", "transfer", "stabilization", "mixing", "full_loss"):
            row[label+"_gains"] = int(np.sum(scaled < -1e-9))
            row[label+"_worst_step"] = int(k[scaled.argmin()])
        for record, value in zip(records, scaled):
            record[label] = value
    errors = [row[key] for key in records[0] if key.endswith("_error")]
    errors.extend(row.get(key, 0) for key in ("body_impulse", "body_work"))
    row["max_residual"] = max(errors)
    row["prefix_balance_ok"] = (n == len(a)-1 and max(errors) < 1e-7 and
                                min(row[key+"_min"] for key in
                                    ("projection", "transfer", "stabilization", "mixing")) >= -1e-9)
    row["energy_ok"] = (row.get("status") == "complete" and row["prefix_balance_ok"]
                        and row["full_loss_gains"] == 0)
    steps.extend(records)
