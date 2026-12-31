# What the measurements support

## Force records

[WaterEntrySHO, revision 2334a0e](https://github.com/harrislab-brown/WaterEntrySHO/tree/2334a0effd2a035de13272a1c9b0b82a3102b862) gives time, mean and standard deviation in g for each rigid R2223 case. All 38 means in the brief reproduce to three places. [Antolik et al. v3, §2.2, Figs. 2–3 and Appendix B](https://arxiv.org/pdf/2304.08672v3) sampled at 20 kHz. They removed the free-fall mean, aligned peaks by cross-correlation and placed zero at discernible departure from free fall. Peak errors use a window across trials and propagated input errors where applicable. Figure 2 reports five trials, Figure 3b at least three. Neither the files nor the text specify a digital filter response or exact trigger uncertainty. The samples are 49–51 µs apart. The CSVs start at zero and contain no baseline or independent drift trace. A flat tail is a loaded measurement.

The authors used the diameter and nose displacement over the preceding 50 camera frames (2.5 ms) and quote at most 2.5% speed uncertainty relative to nominal. Per-trial speeds and time shifts are absent. [Records](z3-records.csv) gives the full range from varying U by ±2.5% in both normalization and clock with the published mean held fixed. This is a sensitivity, as are shifts by one sample. Support is required throughout. At 6 m/s the fifth mean spans .258–.283 for speed and changes by at most .0010 for a ±50 µs shift. A 50 µs later start raises the first mean by .063. At 5 m/s the first point is already .271 g, equivalent to .079 in L. Treating it as a constant offset would move every mean by that much without evidence. A residual .01 g would shift all means by .0183, .0081, .0046, .0029 and .0020 in speed order. No correction was applied.

**Upper bound on the between-trial SD of a fifth in L**, conditional on the published pointwise SDs applying to the same aligned trials throughout. For nonnegative integration weights summing to one, the triangle inequality on centered trial vectors gives SD(ΣwᵢLᵢ) ≤ Σwᵢ SD(Lᵢ). Exact errors and confidence intervals are unavailable without covariances, trial histories and systematic errors. A band on a peak does not transfer to a time integral.

|m/s|1|2|3|4|5|6|7|8|
|--:|--:|--:|--:|--:|--:|--:|--:|--:|
|2|.0904|.0962|.0828|.0813|.1041|.0853|—|—|
|3|.0434|.0419|.0428|.0365|.0414|.0513|.0412|.0370|
|4|.0296|.0237|.0190|.0192|.0251|.0216|.0213|.0241|
|5|.0269|.0102|.0170|.0286|.0544|.0475|.0542|.0421|
|6|.0329|.0082|.0126|.0182|.0183|.0144|.0145|.0158|
