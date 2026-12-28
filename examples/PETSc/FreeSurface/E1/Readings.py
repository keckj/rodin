# Distributed under the Boost Software License, Version 1.0.
"""Illustrative consistency tests on Fig. 2, using manual readings in image pixels."""
from pathlib import Path
import sys
import numpy as np
from Compare import R, history


def readings(row, a):
    # Approximate horizontal centre coordinates in published 1504 x 1772 composite.
    # Positions correspond to t=0, 1, 2, 2.5/3 and 4/4.5 ms.
    xs = {'W2':(960,1084,1201,1257,1424), 'W3':(228,349,458,509,662),
          'W4':(872,1007,1125,1228,1374)}
    case = row['case']
    first, one, two, last, dry = xs[case]
    dx1, dx2 = one-first, dry-last
    bar = 101   # nominal 50 mm bar
    ratio = (dx2/1.5)/dx1
    # ±3 pixels at each centre, ±1 pixel on bar width. These are scenarios.
    dx = 6
    ux = a.vx[0]
    entry = np.interp(.001,a.time,a.x)*1e3
    dB = row['measured_vx_out_m_s']
    outgoing = row['exit_vx_m_s']
    # Under a fixed calibration and monotone deceleration, the first
    # millisecond's displacement in mm lies between exit and launch vx.
    cavity = {'W2':114.8, 'W3':134.7, 'W4':172.6}[case]
    duration = row['exit_time_s']
    return dict(case=case, frame_x_px=' '.join(map(str,xs[case])),
                first_bar_m_s=50*dx1/bar, last_bar_m_s=50*dx2/(1.5*bar),
                first_low_m_s=50*(dx1-dx)/(bar+1), last_low_m_s=50*(dx2-dx)/(1.5*(bar+1)),
                last_high_m_s=50*(dx2+dx)/(1.5*(bar-1)), observed_ratio=ratio,
                ratio_low=(dx2-dx)/(1.5*(dx1+dx)), ratio_high=(dx2+dx)/(1.5*(dx1-dx)),
                max_out_m_s=ux*ratio, max_out_with_reading_m_s=ux*(dx2+dx)/(1.5*(dx1-dx)),
                model_ratio=outgoing/entry, model_first_mm=entry, table_vx_m_s=dB,
                model_vx_m_s=outgoing, launch_vx_m_s=ux, inferred_cavity_mm=cavity,
                model_exit_x_mm=R*1e3*row['exit_x_R'], min_if_track_ms=cavity/ux,
                max_if_track_ms=cavity/dB, model_ms=duration*1e3,
                vx_speed_difference_m_s=row['measured_exit_m_s']-dB,
                frame_blur_mm=.01*dB, max_duration_gravity_mNs=.001397*9.81*10)


if __name__ == '__main__':
    cross = sys.argv[1:] == ['cross']
    for i in (2,4):
        source = (Path('runs')/f'W{i}-repair-00' if cross else
                  Path('saved')/f'W{i}-m0-t0-s0-f0-b3-l240-layers')
        a = history(source)
        dt = np.diff(a.time)
        with open(f'{"cross" if cross else "path"}{i}.txt', 'w') as stream:
            for k, (vx,vz) in enumerate(zip(np.diff(a.x)/dt, np.diff(a.z)/dt), 1):
                print(k, vx, vz, file=stream)
