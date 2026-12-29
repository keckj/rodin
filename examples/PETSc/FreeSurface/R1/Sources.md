# Public inputs

Download the original [Miloh PDF](https://www3.eng.cam.ac.uk/~hemh1/dambusters/calcs/Miloh1.pdf) as Miloh1.pdf and the following files from the [WaterEntrySHO repository](https://github.com/harrislab-brown/WaterEntrySHO/tree/2334a0effd2a035de13272a1c9b0b82a3102b862) into cluster/r1-ref in the work folder.

* shiffman_corrected_dmdx.csv supplies the normalized derivative directly.
* V2_rigid_R2223.csv through V6_rigid_R2223.csv supply accelerations and pointwise standard deviations in g. Convert to force coefficients using 2 M g / (ρπR²V²). The accelerometer reads specific force and its mean starts near zero during free fall.

Reference.py integrates linearly between samples in Vt/R. The mean SD columns are averages of reported pointwise deviations. Unknown time correlations prevent treating them as standard errors of integrated forces. See [Antolik et al.](https://doi.org/10.1017/jfm.2023.820), especially §§2–3 and Fig. 3. The speed-dependent scale and horizontal-axis uncertainty, finite recoil and difference between hemisphere and full sphere remain separate limitations.

## Normalization check made before any trajectory

For Miloh I read Figs. 2 and 5 manually in units of .2 per major horizontal tick and .1 per vertical tick and used the expanded scale in Fig. 3 near zero. Miloh.csv contains those readings. Estimate ±.01 in ordinates away from the origin, ±.03 near the steep start, excluding model and normalization errors. I use linear interpolation and integrate in depth. The last printed decimal of any reduced coefficient is computational.

There is an internal discrepancy. Integrating the plotted derivatives from zero to one gives approximately .36 and .67. Yet Eq. 35 implies Cᵢ(1) = 2 λᵢ(1)/3, with λ₁(1) = .2732 on p. 87 and λ₂(1) ≈ .51 from Fig. 4. Thus the plots integrate to roughly twice the expected added masses. The vertical peak in Fig. 5 is also about twice the text's .47 on p. 85. Keep the protocol's literal Figs. 2 and 5 plus Eq. 6 comparison. Also report the values obtained by halving both plotted derivatives, as suggested by Eqs. 7 and 35. This is a source consistency check, with no numerical result from the fitted solver used to choose the scale. Neither interpretation is an experimental standard for a separating free surface.
