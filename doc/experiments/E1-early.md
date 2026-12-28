# Where the steel sphere loses momentum

**The resultant needs to tilt about 10–13° farther towards the horizontal.** The largest brake is on the front around maximum depth. There is essentially no forward push at the rear to remove. A missing tensile force there is a different hypothesis. The first prescribed-motion check is low in both components. It does not yet isolate the cause.

## First independent water check

At h = .075 R and hz = h/2, 10 steps of prescribed entry give 0.06861 N mean drag and 1.10047 N lift. Twenty steps give 0.07913 and 1.15826 N, or −25.2% and −21.2%. The second drag is inside the planned 30% band, lift outside 20%. The independent integral of the analytical pressure gives 0.10584 and 1.470 N. See [the frozen plan](E1-plan.md). The reference uses an expanding wet disk and small slopes. The W shots reach a retreating edge and much steeper slopes.

## Measured and computed budgets

All impulses in mN s. Table 1 of [Lyu, Yun and Wei](https://html.rhhz.net/jmsa/html/20210410.htm) gives velocity endpoints. For W2 the vertical momentum change is 7.024 plus 0.034 for weight during 2.5 ms. For W3 and W4 the starred numbers omit weight because durations are unknown. Their inferred tilt angles are upper estimates. Tilt is measured from upward towards backward.

|Shot|Inferred B / L|Rodin B / L|Tilt inferred / Rodin|Missing B|Mean extra brake over Rodin contact|
|---|---:|---:|---:|---:|---:|
|W2|10.541 / 7.058|6.442 / 6.862|56.2 / 43.2°|4.099|2.20 N|
|W3|15.640 / 9.041*|11.234 / 9.438|60.0* / 50.0°|4.406|2.14 N|
|W4|24.969 / 10.333*|15.300 / 10.870|67.5* / 54.6°|9.669|4.03 N|

These are D1 Layers fine, smaller step. Across all twelve W2–4 histories the half-tank cut sums doubled to full scale and the gravity-corrected momentum changes agree within 10⁻¹⁰ N s. Interpolate the last step at first return of the bottom to still water. Allocate step impulses in proportion to overlap. The turn covers the last third of descent and first third of ascent in time. Partition by largest absolute normal component. Rear (−x dominant) and upper (+z dominant) are zero here. Even summing all cuts with negative x normal gives under 0.00004 mN s in magnitude per shot.

|Shot, phase (ms)|Front B / L|Belly B / L|Sides B / L|
|---|---:|---:|---:|
|W2 entry 0–.591|.670 / .548|1.012 / 1.559|.024 / .036|
|turn to 1.213|2.333 / 1.728|.941 / 1.249|.119 / .144|
|recoil to 1.865|.544 / .451|.780 / 1.121|.018 / .026|
|W3 entry 0–.639|1.968 / 1.373|1.144 / 1.721|.138 / .152|
|turn to 1.325|4.612 / 2.719|.730 / .978|.372 / .358|
|recoil to 2.059|1.453 / 1.037|.732 / 1.008|.084 / .092|
|W4 entry 0–.731|3.295 / 2.032|1.170 / 1.750|.254 / .250|
|turn to 1.530|6.412 / 3.138|.677 / .915|.526 / .403|
|recoil to 2.397|2.183 / 1.382|.631 / .851|.151 / .149|

## Necessary changes and direct-force bounds

The mean loaded water triangle areas are 4.85, 6.09, 7.20 mm². Count a face once per step, sharing area among cuts by load. These are proxies for pressure support. The corresponding integrated normal load per area-time is 1.12, 1.28, 1.21 MPa, rising to 2.07, 2.03, 1.81 MPa on the front during the turn. The cut logs measure impulses. Dividing by supporting area and time estimates pressure, with no pointwise or complete wetting information.

* At incident dynamic pressure, a perfectly horizontal addition lasting the computed contact needs 1.29, 1.24, 2.51 mm² of extra projected area. Scaling the existing field alone preserves its tilt. Pure braking over the existing support requires at least 453, 351, 561 kPa of mean traction or 40%, 27%, 46% of scalar normal impulse. A tangential direction generally has a smaller horizontal projection and changes lift.
* With length 7 mm, ν = 10⁻⁶ m²/s and incident speed, Re = 3.97–4.11 × 10⁵. Use the [ITTC-1957 correlation](https://ittc.info/media/5516/03.pdf#page=27), Cf = .075/(log₁₀ Re − 2)² ≈ .0058. Assign Cf times incident dynamic pressure everywhere, all backwards. On the loaded support this gives 0.089, 0.124, 0.161 mN s. Even a whole sphere throughout the computed interval gives 2.82, 3.13, 3.43 mN s. This is a conditional area and speed bound under a smooth-wall correlation extrapolated to transient contact. Transition, spin, roughness, jets and pressure changes through separation are outside that bound.
* Integrating the line force in [Vella, §2](https://files.core.ac.uk/download/pdf/1319141.pdf#page=28) bounds its magnitude by σ times contact length. For one circle of radius at most R and σ = .072 N/m the ceiling is 1.58 mN or .0030, .0033, .0038 mN s. Matching the deficit directly needs mean line lengths 30.5, 29.7, 56.0 m. Many fragmented contacts break the single-circle assumption. A change to wetting or release may influence pressure indirectly.

The result concerns bare steel. The soft-ball observations do not establish the same mechanism.
