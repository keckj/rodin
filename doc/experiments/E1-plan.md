# E1 · Frozen tests before running

Start from skipping-ball-braking at 6e12ecf96. Use only the Rodin fitted water finite elements in the dedicated Kraken reservation. Archive on the node then copy out. Keep the D1, C1 and Q10 work read-only. Do not select any coefficient by agreement.

## Impulse audit and observations

Use D1 Layers W2–4, both grids and both steps. Score at first upward return of the bottom to still water with proportional last step. Reconstruct full brake B = −2ΣIx and lift L = 2ΣIz from the half-domain cuts and compare with mΔv including gravity (10⁻¹⁰ N s allowance). Infer experimental B and vertical momentum change from Table 1, adding weight only for a reported duration. Check a camera frame either side. Use the middle third of *each half* of the depth history nearest the deepest point as one turning interval (last third of descent and first third of ascent in time), the rest as entry and recoil. Split by the largest absolute normal component on the sphere into front (+x), rear (−x), sides (±y) and belly (z, check for upper loads). Sum signed contributions. Check area conventions, energy and volume accounts and estimate missing force, direction, pressure scale and bounds for direct skin and contact-line loads.

## Independent comparison

Prescribe a rigid sphere from first touch, R = 3.5 mm, U = 30 m/s forward, W = 10 m/s down, ρ = 1000 kg/m³, no imposed shear. Stop at T = 10.5 μs (WT/R = .03). Compare mean forces over the entire interval, retaining the nonzero horizontal force. Use the circular paraboloid limit of [Scolan and Korobkin, §§3–5](https://pmc.ncbi.nlm.nih.gov/articles/PMC4985040/). The linear Wagner approximation for an expanding disk gives a² = 3RWt, a(T) = .30 R and U/a′ ≤ .60. With x relative to the translating pole and s = (a²−x²−y²)₊, the negative displacement potential is 4s^(3/2)/(9πR). Take two time derivatives at fixed laboratory coordinates for p/ρ. For its first derivative the zeroth moment M is 4Wa³/3 and the x moment is (2Ut/5)M. Thus L = ρM(T), B = ρ∫[d(2Ut M/5)/dt + UM]dt/R = (4UT/5R)L. The surface slope x/R converts pressure to brake.

|Reference|Brake|Lift|
|---|---:|---:|
|Impulse, μN s|1.11132|15.435|
|Mean force, N|0.10584|1.470|
|Relative allowance|30%|20%|

These are engineering screens for finite slope, nonlinearity and discretization. Use h/R .075 and .05, hz = h/2, 10 and 20 steps with further refinement if needed. Require both components inside the allowances and changes below half the allowances on refinement for a resolved pass. Report signed errors even on failure. Confirm the moment identity independently. A shallow expanding contact cannot validate the wake or separation at skip incidence.

## Attribution and stopping

Screen D1 controls first. Test remaining numerical mechanisms one at a time at D1 base grid and step on W2 and W4, retaining all failures. Test matched reference variants where applicable. Predictions for a braking deficit are that suppressing rounding preserves steep forward water, reducing redistribution or transport diffusion preserves pile-up, and deeper fine layers could reduce excess early lift and allow deeper immersion. Test projection, step and cut sensitivity separately. Recheck any promising change at smaller step and finer pitch. Require increased B/m exceeding the D1 four-run spans (0.138882 and 0.533980 m/s), no loss of lift agreement beyond the D1 angle allowance 0.30°, and reduced absolute horizontal reference error without sacrificing the lift check. A sensitivity alone does not establish a defect. If a repair follows from the equations or a documented missing law with published coefficients, freeze it, rerun W1–4 then V2, A, B. Otherwise report unresolved cause and leave production unchanged. Do not pool steel and rubber.
