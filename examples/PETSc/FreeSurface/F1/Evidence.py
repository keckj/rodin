# Distributed under the Boost Software License, Version 1.0.
"""Locate the first non-radial endpoint in saved S3 traces, without a new shot."""
import csv
import hashlib
import json
import math
from pathlib import Path
import os
import shutil

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

manifest = Path("MANIFEST.sha256")
assert digest(manifest) == "87bd6ee1743fc2f2a6caeac8fb7bba3c079fc8a43c13c75cb2ff0b16314d614e"
expected = {Path(p): d for d, p in (l.split(None, 1) for l in manifest.read_text().splitlines())}
base = Path("saved")
published = {r["run"]: r for r in csv.DictReader(open("src/examples/PETSc/FreeSurface/S3/s3-shots.csv"))
             if r["case"] == "V2"}
records = []
for path in sorted(base.glob("runs/*/V2-*/trace.csv")):
    folder = path.parent
    for p in folder.iterdir():
        assert digest(p) == expected[p.relative_to(base)], p
    meta = json.loads((folder/"meta.json").read_text())
    run = str(folder.relative_to(base/"runs"))
    ref = published[run]
    series = [{k: float(v) for k,v in row.items()} for row in csv.DictReader(path.open())]
    i = next(i for i,s in enumerate(series) if s["endpointHits"])
    j = next(i for i,s in enumerate(series) if s["multiple"])
    r = series[i]
    speed = meta["U"]
    w = speed*math.sin(math.radians(meta["down"]))
    touch = 4/(w+math.sqrt(w*w+.004*9.81))
    def ms(row):
        return round(row["t"]*26.2/speed, 8)
    assert i < j and r["endpointSpread"] > 1e-11
    assert abs(ms(r)-float(ref["first_endpoint_fold_ms"])) < 1e-9
    assert abs(ms(series[j])-float(ref["first_water_fold_ms"])) < 1e-9
    records.append(dict(run=run,law=meta["law"],mesh=meta["mesh"],h_R=meta["h"],
        step_us=meta["step"],outer_R=meta["outer"],skin_faces=len((folder/"skin.dat").read_text().splitlines()),
        step=i+1,previous_ms=ms(series[i-1]),endpoint_ms=ms(r),sample_ms=ms(series[j]),
        from_tangency_ms=round(ms(r)-touch,6),hits=int(r["endpointHits"]),
        spread_R=r["endpointSpread"],centre_z_mm=round(26.2*r["z"],6),
        bottom_z_mm=round(26.2*(r["z"]+r["low"]),6),compression_pct=round(100*r["compression"],6),
        min_J=r["minJ"],coupling_iterations=int(r["fsi"])))
assert len(records) == len(published) == 32
records.sort(key=lambda r:(r["mesh"], r["outer_R"], -r["h_R"], -r["step_us"], r["law"]))
with open("report/f1-fold.csv","w") as out:
    table = csv.DictWriter(out,records[0].keys(),lineterminator="\n")
    table.writeheader()
    table.writerows(records)
for r in records:
    print(r["run"],r["endpoint_ms"],r["sample_ms"],r["hits"],round(r["spread_R"],6),
          round(r["centre_z_mm"],3),round(r["bottom_z_mm"],3))
# Each bar runs from the accepted probe to the first ordinary sample.
svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="870" height="560" viewBox="0 0 870 560">',
       '<style>text{font:14px Manrope,sans-serif;fill:#25344a}.bold{font-weight:bold}'
       '@media(prefers-color-scheme:dark){text{fill:#edf3fb}}</style>',
       '<text x="12" y="24" style="font-size:20px;font-weight:bold">V2 · First fold in the S3 ball</text>',
       '<text x="12" y="51">Filled dots show the accepted skin. Open dots show water samples.</text>',
       '<g class="bold"><text x="12" y="84">Ball</text><text x="58" y="84">Pitch</text><text x="125" y="84">Step</text><text x="179" y="84">Shell</text></g>']
def x(t):
    return 222 + 207*(t-3.25)
for k in range(6):
    t = 3.5+.5*k
    svg.append(f'<path d="M{x(t)} 92v405" stroke="#99a9b5" opacity=".45"/>'
               f'<text x="{x(t)}" y="84" text-anchor="middle">{t:.1f}</text>')
for g in range(8):
    y = 116+50*g
    rows = records[4*g:4*g+4]
    r = rows[0]
    for a,s in zip([12,58,125,179],[f'N{r["mesh"]}',r["h_R"],r["step_us"],r["outer_R"]]):
        svg.append(f'<text x="{a}" y="{y+5}">{s}</text>')
    svg.append(f'<path d="M12 {y+25}H850" stroke="#99a9b5" opacity=".25"/>')
    for n,(law,color) in enumerate(zip(["off","vent","bound","on"],["#5662d7","#13977e","#e48b18","#cf3930"])):
        q, = [v for v in rows if v["law"] == law]
        a,b,c = x(q["endpoint_ms"]),x(q["sample_ms"]),y+10*n-15
        svg.append(f'<g stroke="{color}" stroke-width="2"><path d="M{a} {c}H{b-3}"/>'
                   f'<circle cx="{a}" cy="{c}" r="2.6" fill="{color}"/>'
                   f'<circle cx="{b}" cy="{c}" r="2.6" fill="none"/></g>')
        if g == 0:
            svg.append(f'<text x="{535+79*n}" y="51" style="fill:{color};font-weight:bold">{law}</text>')
svg += ['<text x="12" y="524">Pitch and shell in radii    ·    Step in μs    ·    Time in ms from initialization</text>',
        '<text x="12" y="548">Within each group, read off, vent, bound and on from top to bottom.</text></svg>']
Path("report/f1-fold.svg").write_text("\n".join(svg)+"\n")
for name in ["f1-fold.csv","f1-fold.svg"]:
    shutil.copyfile(Path("report")/name,Path(os.environ["STORE"])/"report"/name)
