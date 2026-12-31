# How can the liquid carry a tensile load?

A layer against a curved wall must turn. When the liquid has to follow that wall, the pressure at the wall can be lower than the atmospheric pressure on its outer face. The calculation must represent both faces and the water between them. The diagnostic in the [log](z2-status.md) shows why the thickness scale matters in Z1. Here the water occupies a fitted two-dimensional domain. A rotating copy about the vertical axis gives the volume. There is no fill fraction, wall film model, viscous stress, surface tension, air inertia or cavitation model.

## Harmonic extension

Use R=.02223 m, initial U of 4 or 6 m/s, ρ=1000 kg/m³, gravity G=9.81R/U² and body mass M=.578/(ρR³). In scaled coordinates let z be height above the undisturbed level, d downward penetration, V=d′ and W=−V e_z. On the lower hemisphere the boundary is (sin θ, 1−d−cos θ), starting at the bottom. Continue it either on the sphere or by (1, 1−d+θ−π/2). On the cylinder, angles beyond the equator measure arc length divided by R. They have no interpretation as a change in normal direction. The tank has radius and depth 6 or 9. Impose no flow through the fixed bottom and side. The axis has zero weighted area.

For a prescribed surface trace solve

    K(φ,v) = ∫wall W·n v dS + ∫cut u·n v dS,
    K(φ,v) = 2π ∫water r ∇φ·∇v dr dz.

The boundary runs from the pole up the body and back to the far field on the surface. Its tangent is T and the normal out of the liquid is n=(−T_z,T_r). The wall data enforce slip. Use r≥0 and no swirl. Triangle refills the polygon with unstructured triangles at each stage. The surface and body supply quadratic midside points. Check the Jacobian at the six interpolation points. This test can detect folding but is not a positivity certificate over a curved cell.

[Element.cpp](https://github.com/keckj/rodin/blob/skipping-ball-axis/examples/PDEs/SharpEntry/Element.cpp) assembles the Rodin quadratic reference forms with Integral(metric * Grad(phi), Grad(v)). Six shape components times three symmetric metric components suffice. Interpolating each quadratic polynomial into Rodin gives the change of basis. [Meridian.py](https://github.com/keckj/rodin/blob/skipping-ball-axis/examples/PDEs/SharpEntry/Meridian.py) contracts the resulting matrices with the six nodal metrics per cell and assembles the harmonic matrix. This approximation integrates the interpolated metric exactly. A curved metric itself is generally rational. Solve by sparse direct factorization after Dirichlet elimination. Check the residual on the free rows relative to the larger of one and the norm of the reduced load. For acceleration the cut changes to Dirichlet, and both right sides use the same new factorization. See the [static, impulse and wave checks](z2-checks.md).

## Initial condition and time evolution

At τ₀=d₀ use the disk impulse J₀=4(3d₀)^(3/2)/3 and V₀=1+Gd₀−J₀/M in free motion. Keep V=1 for prescribed motion. Count J₀ in the first fifth, with J proportional to τ^(3/2) up to τ₀. This interval has no resolved pressure samples or budget. The configuration and depth in it are leading-order approximations. The disk radius a=√(3d₀) incorporates the rise of the free surface at small immersion. For C=1.5/a and k=a/(2π²C²), the local jet construction in the [plan](z2-plan.md) matches the square-root velocity singularity. On the exterior plane at r>a set t=a/r. The outer height obtained by integrating the disk velocity is

    r² [(3−2t²) asin(t) − 3t √(1−t²)] / (3π).

Blend the inner correction to this profile by exp(−kμ²/a) and initialize the trace by 2kC log(1+a/(kμ²)). Its leading logarithmic derivative matches the moving jet. The initial parameter starts at tan(4°). The blending length and constant are approximations, tested by changing start time. The harmonic solve supplies the compatible interior velocity. Only the curves and potential traces persist.

Recover surface normal velocity from the weak residual of the harmonic solve against linear boundary hats, including half the reaction at each adjacent edge midpoint. Divide by the corresponding weighted area. Compute the tangential derivative of the cubic trace in chord length. Enforce zero radial speed on the outer side. Advance by explicit midpoint using

    x′ = u = ∇φ,    Dφ/Dτ = |u|²/2 − Gz.

Rebuild the mesh at the midpoint. The cap is .002 or .001, further reduced to .58 or .29 times the smallest ratio of local chord length to one plus speed. The advancing first panel target is h min(1,12d^(3/2),10δ) with δ the exit gap. Spacing grows geometrically by 1+.105√(h/.04), up to h on the wall and 2h times tank width offshore. The count is rounded to span the available length. Regrid by cubic splines. On the two faces apply .55/64 times the centered sixth difference of the position and potential at nodes with three neighbours on either side. This removes high-frequency alternation and has no separate physical interpretation. Any work or mass error enters the independently measured defects. The wave check isolates the harmonic discretization from the moving-curve update.

## Pressure and body acceleration

Solve separately for the **Eulerian** derivative Φ=φ_t. On the free face Φ=−|u|²/2−Gz. Use the same end value across the attached cut or a linear variation between end values for the detached cut. On the fixed tank the normal derivative is zero. On the translating body,

    ∂nΦ = −V′ n_z − n·(W·∇)u
         = −V′ n_z + div_surface[(W·n) q T],    q=(u−W)·T.

The second equality uses incompressibility and slip. Equivalently, on the body write the divergence as r⁻¹∂s(r (W·n) q) with meridian arc s. Integrate by parts on the wall. The test trace vanishes at its upper endpoint and the axis has zero weight. The acceleration-independent wall load is therefore ∫ V n_z q ∂s v dS. This is the second-potential method discussed by [Battistin and Iafrati, equations 10–13](https://doi.org/10.1016/S0889-9746%2803%2900010-0).

Write Φ=ψ+V′χ with χ solving the zero-trace problem loaded by −n_z on the wall. The pressure is −Φ−|u|²/2−Gz using the wall tangent from the potential and the prescribed normal. Denote the upward force ∫wall p n_z dS at V′=0 by F₀. For A=−∫wall χ n_z dS the simultaneous solution is

    V′ = (MG−F₀)/(M+A),    F = F₀+A V′,    L = 2F/π.

The recorded wall load uses the pressure after this substitution, with four Gauss points on each quadratic panel. Use V′=0 in prescribed motion. No time difference enters the pressure estimate. Minima in z2-table.csv refer to stored full-step wall samples in kPa gauge. The [stage replay](z2-stages.csv) also checks midpoints and the state just before each change of contact. Negative values are retained.

## What the artificial outlet removes

Before release the cut is normal to the body at the wall projection of the first surface node. Its foot slides on the wall. This is a moving section through a sheet. The actual tip beyond that section is unresolved. Use the longitudinal derivative of φ+Vz extrapolated from the end of the outer face as relative flux speed across the cut, subtracting V n_z for laboratory flux. The wall tangent velocity at the foot follows from the wet trace. The normal velocity of the wall there is always W·n.

After a step locate the first minimum of wall coordinate along the outer surface starting from the cut. Use a local parabola in arc length. Trim the length in excess of .85 times the gap there (1.15 in the alternate run). Beyond depth .25 limit trimming to .20 of the slip distance per step (.25 alternate). Without this limit the cut eventually consumes the crown. For the trimmed segment integrate the ring volume with factor 2π sin θ δ(1+δ+δ²/3) on the sphere or 2πδ(1+δ/2) on the extension, using midpoint quadrature in wall angle. Use surface velocity and height for the thin discarded strip.

Independently integrate relative transport through the moving section during the step. On a sphere at distance y from the wall the tangential section speed relative to the body is the tangential tip speed relative to the body times (1+y)/(1+δ). On a straight side the factor is one. Interpolate the transverse velocity from the wall to the surface during this flux evaluation. Accumulate signed mass, vertical momentum and kinetic plus gravitational energy. This is a plug approximation for a thin exit. The greatest cumulative backflow over accepted runs was 2.58e−6 R³ or less.

## Release criterion

The attached solution has a single connected wetted arc up to the moving section. The released solution starts on the same trajectory. At a stored state, exclude the last wall panel at the imposed atmospheric end. Require a contiguous patch of negative panel-mean pressure on the next three or more panels covering at least two cut thicknesses. The panel diagnostic is the arithmetic mean of four Gauss samples. Convert the trace from the start of this patch through the end into a second free boundary with its existing potential. Re-solve on the new domain. The common trajectory is saved to .2. [Pressure replays](z2-warnings.csv) check all plausible earlier triggers.

Move the contact with wall slip, convert further panels when the terminal pressure mean becomes negative and absorb recontact into the wetted arc. Both free faces obey the same transport equations. The upper exit connects their ends. Interpolate the estimated longitudinal derivatives across the exit and advect both ends. Trim .30 of the estimated outgoing relative travel (.33 alternate), adjusting the two lengths by opposite half-skew corrections to keep the cut transverse. Count the swept quadrilateral using its mean radius and end velocities. Include the flux relative to the moving exit, using the interpolated end motion. This treatment requires a resolved inner face. It fails if the contact catches the exit. Those runs are excluded.

The dry-side spline can overshoot after contact removal. The largest saved intrusion at curve nodes was 4.80e−6 R or less. Examining all stages and quadratic interpolation points raised this to 5.94e−5 R. Projecting the post-redistribution and quadratic trace points to the wall in a separate control changed the primary fifths by at most .000142. None of the released wet arcs reaches the equator, so the two upper geometries have a single released calculation. For the attached branch, the rear sphere and cylinder are distinct.

## Control volume and work

All extensive diagnostics use the full azimuth and units ρR³ for mass, ρR³U for momentum and ρR³U² for energy. Use z positive up for liquid momentum. Subtract the undisturbed column to avoid cancellation. With Γ the wall, free faces and cut together, the state quantities and accumulated loads are

    D = ∫Γ z n_z dS,    P = zᵀKφ,    E = (φᵀKφ + G ∫Γ z² n_z dS)/2,
    J = J₀ + ∫ F dτ,    Wb = ∫ FV dτ,
    C = ∫ [∫bottom (−Φ−|u|²/2) dS − G D] dτ.

Here D is the volume anomaly. C is the upward impulse of the tank and gravity together. The side has zero vertical normal. The bottom hydrostatic contribution cancels gravity on the reference column. The body exerts downward force F on the liquid. Use midpoint pressure, speed, bottom force and section transport. The outflow variables mₒ, Pₒ and Eₒ include both motion of the cut and explicit trimming. With Δ measured from the first resolved state, test

    ΔD + mₒ,    ΔP + Pₒ + J − J₀ − C,    ΔE + Eₒ − Wb.

The momentum and kinetic energy come from the instantaneous field independently of the accumulated loads. In each fifth also integrate the force inferred from increments of J over the overlap of each step. Compare it to ΔC−ΔP−ΔPₒ and compare work to ΔE+ΔEₒ. The first interval starts at τ₀ for this check. Only the force scores include J₀. Compare J with M(1+Gτ−V) in free motion. The body energy check uses M[(V₀²−V²)/2+G(d−d₀)] for the resolved part. A secondary force quadrature uses the endpoint trapezoid, including for the ring diagnostics. It can differ slightly from the scored midpoint values.
