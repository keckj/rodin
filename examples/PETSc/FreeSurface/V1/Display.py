# Distributed under the Boost Software License, Version 1.0.
"""Display the transfer controls and a dimensional shot ledger."""
from Reduce import data
import sys
import math

if len(sys.argv)>1:
    shots = data("v1-"+sys.argv[1]+".csv")
    for r in shots:
        if r["event"] != "exit":
            print(r["run"],r["event"])
            continue
        def emit(*keys):
            print(*(round(float(r[k]),8) if r.get(k) else "-" for k in keys))
        print(r["case"],r["scheme"],r["use"],r["outer_R"],end=" ")
        emit("vx_m_s","exit_speed_m_s","exit_angle_deg","time_ms","depth_R","B_mNs","pressureB_mNs",
             "filmB_mNs","mixedB_mNs","filmPullB_mNs","pullB_mNs","direct_pct","min_stage_Pa","min_total_Pa",
             "dvx_m_s","brake_removed_pct","numerical_pct")
        if r["use"]=="frozen":
            emit("vz_m_s","L_mNs","inferred_B_mNs","final_B_N","final_L_N","frame_before_dvx_m_s",
                 "last_0.1ms_B_mNs","vx_error","speed_error","angle_error","mean_film_mm2","mean_full_mm2")
            emit("body_loss_J","full_body_loss_J","weight_J","work_J","energy_J","export_J",
                 "projection_J","mixing_J","numerical_J","film_loss_J","film_increment_J")
            print("difference vs no projection",[
                (float(r["B_mNs"])-float(c["B_mNs"]), float(r["pressureB_mNs"])-float(c["pressureB_mNs"]))
                for c in shots if c["case"]==r["case"] and c["scheme"]=="40" and c["event"]=="exit"])
else:
    for r in data("v1-table.csv"):
        if r["scheme"]=="35" and r["skin"]=="slip" and r["case"]=="steep" and r["binary"]=="Audit2":
            print(r["run"],*(round(float(r[k]),7) for k in ("actual_outer_R","CF_mean_peak","CF_late","CF_integral","C5")))
    for name in ("drop6","steep"):
        from Sources import references
        print(name,"measured mean force in N",dict(references())[name][5]*500*math.pi*.02223**2*(6 if name=="drop6" else 4)**2)
