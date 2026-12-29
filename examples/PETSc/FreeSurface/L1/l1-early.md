# L1 · First prescribed oblique forces

P1b, donor phase, slip, outer radius 3 R. The computed full-duration means in N are

|h/R|Steps|Brake|Lift|
|---|---:|---:|---:|
|.05|40|.112637|1.175142|
|.05|80|.116547|1.196781|
|.03333|40|.107318|1.175514|
|.03333|80|.110880|1.190024|

E1's analytical targets are .10584 and 1.470 N. At the finer pitch and shorter step the signed errors are about +4.8% and −19.0%. The final changes across pitch and step separately are inside 15% for brake and 10% for lift. The two 40-step lifts miss the 1.176 N lower limit. Only the refined result passes. The distance from that limit is small. This test precedes the steep vertical check and cannot establish deep-entry accuracy.

The 100-step still check passed after tightening the pressure solve. Open-boundary donor transport passed mass, x and z momentum and energy accounting. A trial reconstruction produced a net energy gain at projection in the moving verification and is excluded. See l1-status.md and the final table for subsequent checks.

## After the horizontal control

The first scheme failed the later horizontal control. With the cut horizontal flux (P2 scheme 3, slip) the .05 R values are .099914 / 1.223416 N at 40 and .104092 / 1.247771 N at 80. The .03333 R values are .096102 / 1.207665 and .098612 / 1.222622 N. Both component and separate refinement checks pass. At .15 R the 80-step lift misses the allowance. Use .10 and .06667 R for the new independent shot comparison, both inside the component bands here. This change uses no fit to the measured velocities.
