# Frozen launch comparisons

The planned force comparisons failed with the original donor, central transport, exact flux quadrature with each transport and the material surface speed. I kept E1's water inputs and used the repaired window on steel. No shot was used to adjust a coefficient. See [settings and observations](R1-reproduce.md), [complete trajectories](r1/r1-table.csv) and [water tests](R1-steep.md).

## Steel

The measured exit speed and angle are from [Lyu, Yun and Wei, Table 1](https://html.rhhz.net/jmsa/html/20210410.htm). Experimental horizontal impulse is inferred from the two velocities and mass, with no aerodynamic correction. Positive horizontal error means departure was too fast. Impulses are in mN s, speeds in m/s, angles in degrees.

|Shot|Measured speed / angle|Computed speed / angle|Horizontal error|Inferred brake|Computed brake|
|---|---:|---:|---:|---:|---:|
|W1|56.81 / .94|57.40 / 1.05|+.585|2.470|1.653|
|W2|50.86 / 2.68|53.36 / 2.46|+2.509|10.541|7.036|
|W3|47.42 / 3.26|49.72 / 3.44|+2.291|15.640|12.439|
|W4|38.75 / 4.32|44.76 / 4.23|+5.998|24.969|16.589|

All four reach the ascending crossing and one subsequent frame. Each has a minimum trailing clearance of at least 1.55 R and no taper retry. Their exit angles are within .30° of the reported values. All four speeds exceed the E1 allowances. These comparisons repeat the same numerical settings. They do not narrow E1's discretization uncertainty. A high upward drag in vertical entry alone does not determine the horizontal impulse on a glancing trajectory.

## Soft ball

The three soft runs started after all four steel exits. They completed 30 ms without a retry. The comparison values below are E1/Q10's optical and timing estimates from [Belden et al.](https://www.nature.com/articles/ncomms10551) and [the supplement, p. 18](https://pmc-oa-opendata.s3.amazonaws.com/PMC4743002.1/ncomms10551-s1.pdf#page=18). Horizontal and upward ratios divide the corresponding departure component by incoming horizontal and downward speed.

|Observable|Reported or estimated|Computed|
|---|---:|---:|
|V2 horizontal ratio, position fit|.475 (.439–.517)|.572|
|V2 upward ratio, position fit|.573 (.533–.650)|.522|
|A horizontal ratio at departure|.825 ± .040|.883|
|A upward ratio at departure|.700 ± .040|.677|
|B contact span|15 ± 2 ms|18.0 ms|

V2's fit gives 11.904 m/s at 29.61°. A departs at 14.214 m/s and 12.10°. For B, the time to 99% of absolute normal impulse is 15.4 ms, a different observable from the specified contact span. Soft contact uses a fixed tank and a deformable body. The agreement in the sign of a horizontal discrepancy does not demonstrate a shared mechanism with steel.

All seven recorded histories match E1 exactly excluding wall times. See [the comparison log](r1/r1-repeat.txt).
