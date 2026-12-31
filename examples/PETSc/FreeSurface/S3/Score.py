# Distributed under the Boost Software License, Version 1.0.
"""Apply the prelaunch ranges to matched pairs only."""
import csv
from Reduce import out, write
from Batch import laws, steel

reference = {'W1':(56.81,.94), 'W2':(50.86,2.68), 'W3':(47.42,3.26), 'W4':(38.75,4.32)}
targets = {'A':[('et',.825,.785,.865,.020), ('en',.700,.660,.740,.020)],
           'B':[('contact_ms',15,13,17,1)],
           'V2':[('fit_et',.475,.439,.517,.020), ('fit_en',.573,.533,.650,.020)]}
for case, (speed, angle) in reference.items():
    band = max(.5, (steel[case][0]-speed)/10)
    targets[case] = [(event+'_'+kind, value, value-width, value+width, width/2)
                     for event in ('plane','load')
                     for kind, value, width in [('speed_m_s',speed,band),('deg',angle,.30)]]

rows = []
for table in ("shots","steel"):
    with (out/("s3-"+table+".csv")).open() as f:
        rows.extend(csv.DictReader(f))

scores = []
for case, fields in targets.items():
    for law in laws:
        hard = case in steel
        subset = [r for r in rows if r['case']==case and r['law']==law]
        if not subset:
            continue
        def value(h, dt, outer=4, mesh=4):
            matched = [r for r in subset if float(r['h_R'])==h and
                       float(r["dt_tau" if hard else "dt_us"])==dt and
                       int(r["outer_min_R"])==outer and (hard or int(r["mesh"])==mesh)]
            assert len(matched)<=1
            if matched and matched[0].get('eligible')=='True' and matched[0].get(field):
                return float(matched[0][field])
        for field, measured, lo, hi, tol in fields:
            item = dict(case=case, law=law, observable=field, reference=measured, lo=lo, hi=hi,
                        max_change=tol, role="primary" if law in laws[:2] else "control")
            scores.append(item)
            if hard and (case in ('W1','W3') or law in laws[2:]):
                x = value(.04,.01)
                item.update(base=x, base_difference=x-measured if x is not None else None,
                            verdict="one setting" if x is not None else "unresolved")
                continue
            h0, h1, t0, t1 = (.04,1/30,.01,.005) if hard else (.0625,.05,50,25)
            a, b, c, d = (value(h,t) for h,t in [(h0,t0),(h0,t1),(h1,t0),(h1,t1)])
            wide = value(h0,t0 if hard else t1,8)
            def delta(x,y):
                return x-y if x is not None and y is not None else None
            checks = [delta(wide, a if hard else b)]
            item.update(base=a, step_only=b, pitch_only=c, joint=d,
                        base_difference=delta(a,measured), joint_difference=delta(d,measured),
                        d_step_base=delta(b,a), d_step_fine=delta(d,c), d_pitch_base=delta(c,a),
                        d_pitch_fine=delta(d,b), d_joint=delta(d,a), wide=wide,d_wide=checks[0])
            if not hard:
                mesh = value(h0,t1,4,6)
                checks.append(delta(mesh,b))
                item.update(mesh6=mesh, d_mesh=checks[-1], h10_50=value(.1,50), h10_25=value(.1,25),
                            d_h10_to_h0625_50=delta(a,value(.1,50)), d_h10_to_h0625_25=delta(b,value(.1,25)))
            group = [a,b,c,d]
            if None not in group:
                item['range4'] = max(group)-min(group)
            if None in checks+group:
                verdict = "unresolved"
            elif max(item['range4'], *map(abs,checks))>tol:
                verdict = "unsettled"
            else:
                ensemble = group+[wide]+([] if hard else [mesh])
                if min(ensemble)>hi:
                    verdict = "high"
                elif max(ensemble)<lo:
                    verdict = "low"
                elif min(ensemble)>=lo and max(ensemble)<=hi:
                    verdict = "pass"
                else:
                    verdict = "straddles"
            item['verdict'] = verdict
            if hard and a is not None and d is not None:
                item["error_change"] = abs(d-measured)-abs(a-measured)
            print(case, law, field, verdict, *(f"{v:.6g}" if v is not None else "-" for v in group+checks))
write("changes", scores)
