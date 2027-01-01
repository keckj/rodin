|Question|Evidence|Decision|
|---|---|---|
|Is the V2 fold physical?|The spray hides the underside in the side view.|Unresolved|
|Does S3 lose the single radius?|32/32 saved runs. First detection at 5.150–5.700 ms on N4 and 3.450–4.175 ms on N6.|Yes|
|Can fitted water follow the prescribed crease?|All three hits recovered. Volume error ≤2.14e−14 over 12 cycles with a liquid fraction per tetrahedron.|Balances pass|
|Is that fraction sufficient?|Two water geometries give identical stored data and require impulses .207157 and .090000.|No|
|Can separate pieces move through release?|Both planar impulses recovered. Six traces enter the moving solid on the second crease update.|Verification failed|
|Cap, oblique entry, A and V2|Blocked before validation.|No new shots or scores|

**The blocker is immediate recontact along a newly released edge.** On the finer crease grid, 16 triangles open in the first step. Fitting the gaps conserves volume. Even with the next step cut to 1/1024, water next to edge 275–285 moves into the wall at relative normal speed −.406390 in test units. All new surface centroids clear the wall. A check inside the water tetrahedron confirms the predicted crossing.

An extra edge reaction stops the crossing but applies .090895 impulse without adjacent positive wall pressure. Restricting that reaction to pressure-supported edges leaves six crossings. I rejected the step. The tested update needs to solve for the changing contact patch and the water impulse together. This result applies to the tested discretizations.

**What can be reused.** The Rodin face impulse and conservative transfer pass prescribed-motion balances. The exact wall impulse error falls from .003996 to .000482 on refining the cube from 3 to 9 divisions. The instantaneous constrained N4 kick closes the combined energy balance to 5.56e−16. A complete moving free surface and nonlinear ball step remain unverified. All 239 numerical checks reproduced on a second run.

**What V2 tells us.** At matched vent settings, N6 detects the fold 1.150 ms earlier than N4. S3 did not save its position on the skin or whether it was wet. The measured horizontal and upward ratios remain .475 [.439,.517] and .573 [.533,.650]. Neither entered a solve.

[Figure](f1-fold.svg) · [Details](f1-details.md) · [Methods](f1-methods.md) · [Tests](f1-table.csv) · [Fold times](f1-fold.csv) · [Crossing](f1-witness.csv) · [Gates](f1-gates.md) · [Plan](f1-plan.md) · [Log](f1-status.md)
