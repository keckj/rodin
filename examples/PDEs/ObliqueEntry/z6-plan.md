# Does S2 give enough brake for the lift on the same path?

Freeze the comparisons before running either solver. Use the S3 refined **off** records, pitch 1/30, step .005, minimum radius 4. Start at tangency. Integrate the saved end velocities as S3 did. Check against every recorded height. Use W2 first (58.41 m/s, 2.60° down), then W4 (56.69, 4.53°). Stop scoring at the first rising bottom return. Use R = 3.5 mm, m = 1.397 g, water density 1000 kg/m³ and gravity 9.81 m/s². No recoil, spin, shear, exit fit or new launch.

## Independent calculation

Scale by R, incident speed, water density. Reflect y ≥ 0. Fit a new 3D water mesh between the bottom and a moving upper boundary at every step. Use Rodin elements for the Dirichlet integral. Solve Laplace's equation with slip, u = ∇φ. With surface height η and trace ψ, vertical flux q = u_z − u_h·∇η and G = gR/U², in laboratory coordinates use

    η_t = q
    ψ_t = q u_z − |u|²/2 − Gη − p
    η ≤ sphere underside, p ≥ 0, p (underside − η) = 0.

A translating grid adds horizontal transport. Use an active set for wet contact and immediate release if maintaining slip would require tension. A free node has atmospheric pressure. This tests the continuous no-tension interpretation of off. S2 additionally discretizes bulk pressure, attachment and dilute film. Compare totals first. The fitted graph allows disconnected contact and recontact. It cannot resolve an overturned sheet. Check for loss of regularity, volume, momentum and work. A failed continuation is diagnostic only. If needed test a short tow near maximum load, labelled separately.

## Before the paths

* E1 imposes (30,0,−10) m/s to 10.5 μs. Check disk quadrature, then nonlinear mean brake and lift against .10584 and 1.470 N. Use E1's 30% and 20% bands and 15% and 10% of reference for separate pitch and step changes.
* Compare 6 m/s vertical entry through .2 in scaled time with Z2 prescribed (R = 22.23 mm, mean .9381) and Z4 before the lip (R = 29.64 mm, .537 kg, mean .9204). Prescribe the latter descent using its recorded or reconstructed history. Normalize by ½ρπR²U². Allow .08 on the means, .04 per refinement. Also check early subintervals where available.
* Report raw balances, including numerical losses. Require volume error ≤ .005 R³, each momentum error ≤ .02 ρR³U and energy error ≤ .02 ρR³U² throughout. Also require momentum error below 10% of resultant and energy error below 15% of cumulative absolute work at a scored endpoint. Include tank and moving-window terms. Report early relative errors even on a failed test. Resolve linear equations to relative or scaled absolute residual ≤ 1e−7. Stop at invalid geometry, loss of a single surface, solver failure or an absolute budget crossing. Record the first crossing and last good sample. Publish validation before comparing W2. Failed validation restricts the rest to diagnostics.

## Paired observations and decision

For S2 use the saved trace as a check and replay with zero inverse mass for shape and sector data. Compare B = −∫F_x dt and L = ∫F_z dt, θ = atan2(B,L) from vertical, contact area, leading rise and wake depression. Keep S3's dominant-normal sectors, showing sides and top separately or with belly. Use common times and identical displacements. Check pitch and step separately. Include domain or remeshing changes where practical. Report the fractions of each full S3 impulse actually sampled.

Estimate numerical uncertainty by adding absolute changes from the last pitch and step for each method, domain effect where tested, and balance uncertainty. Treat this as sensitivity, with no assumed order. Seek ≤ 3° total angular uncertainty and ≤ 10% on impulse magnitude. For (a) require a resolved direction difference beyond uncertainty over full contact and locate it by time, sector and stage. For (b) require full agreement within uncertainty that also excludes the roughly 10° missing tilt. Otherwise choose (c). An incomplete interval gives no whole-event verdict. Estimate the speed change by applying (−ΔB,ΔL)/m to the S3 crossing velocity with all other impulse fixed. Do not extrapolate a short prefix. Keep the published speeds and E1's inferred angles separate.
