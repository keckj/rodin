# The fitted graph fails validation

|At the planned endpoint|Reference|Base|Finer pitch|Half step|Wider|
|:--|--:|--:|--:|--:|--:|
|Oblique brake N, translating cubic|.10584|.09637|.09851|.09824|.09633|
|Oblique lift N, translating cubic|1.470|1.2767|1.2808|1.2851|1.2763|
|Oblique brake N, stationary grid|.10584|.09855|.09952|.10105|.09852|
|Oblique lift N, stationary grid|1.470|1.2768|1.2896|1.2869|1.2764|
|Z2 vertical mean to .2|.9381|1.2247|1.2049|1.2308|1.2236|
|Z4 vertical mean to .2|.9204|1.2081|1.1821|1.2128|1.2072|

**Diagnostic endpoints only. No run passes the work check.** The force comparisons alone pass E1, including the independent step and pitch tests. Both vertical means miss the .08 allowance on all grids. The second uses the Z4 descent saved before the cap reaches its edge. Through .01, .02, .05 and .10 the first gives .363, .542, .827 and 1.073 against the Z2 .005 start values .407, .528, .724 and .865. The excess develops after the initial contact.

[Disk quadrature](https://github.com/keckj/rodin/blob/skipping-ball-axis/examples/PDEs/ObliqueEntry/Early.py) gives both E1 references within 1e−11 N at orders 24, 48 and 96. Use the normal speed 10 m/s as scale in that test, so 10.5 μs is .03. The vertical scale is 6 m/s. The reported vertical means divide lift by ½ρπR²U². Base oblique pitch and step are .030 and .0005, fine pitch .0225. Vertical uses .050 and .002, fine pitch .040. [All 25 calculations](z6-early.csv) include a linear remap control.

## Where the energy goes

On the fixed E1 mesh, work is .03851 and stored energy .01696. The squared change in field gradient accounts for .01557 in the backward step. Applying pressure over the initial gap accounts for .00761 more. Changes of trace and geometry add back about .00163. In vertical Z2 the corresponding terms are .17008, .08327 and .05407. The wall constraints dissipate energy as the contact advances. A single height also omits overturned spray. No lost work is credited to a physical jet. The two effects cannot be separated from these tests.

The cubic moving grid reaches the .02 absolute energy limit at .0295 in E1. At .03 the energy shortfall is 55.4% of work, against 15% allowed. The vertical base runs first cross at .036. Their deficits at .2 are 51.8% and 52.4%. All residual norms stay below 1.1e−9. Volume stays within 6e−6. Refinement and changing horizontal transport leave large energy errors.

**Consequence for W2 and W4.** Run the prescribed tests as diagnostics only. Use cubic translation to keep the impact on the fine mesh. Keep independent step, pitch, width and linear translation controls. Report the first absolute stop, the relative tests and the rejected continuation separately. An apparent angle difference cannot locate an S2 error.
