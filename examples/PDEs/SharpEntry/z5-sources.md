# What orders cavity detachment?

Measure from the upstream pole. Distinguish the first gas on the wall from upstream separation of the liquid boundary layer and from the microscopic contact angle. Use diameter Reynolds number Re = UD/ν and σ = (undisturbed pressure at centre height − cavity pressure)/(ρU²/2). Re estimates below assume water at ν = 10⁻⁶ m²/s. They are approximate.

## Direct observations

[Hsu & Perry, Caltech E-24.9 (1954), pp. 1–2 and Fig. 3](https://authors.library.caltech.edu/records/0z4a3-w7169/files/E-24.9.pdf#page=6) photograph the upstream edge of a scalloped air cavity on polished spheres. The legend distinguishes 16, 17 and 18 ft/s for the slow series. I checked the scan against S4. At 1450 px page height I read σ from x ≈ 144–924 for 0–.14, angle from y ≈ 973–598 for 75–82°, drag from y ≈ 1134–198 for 0–.35. Allow .002, .3° and .004 respectively for reading. The authors give no statistical errors or advancing contact angles. Drag marks and angle marks need not be simultaneous.

|D mm|m/s|Re/1000|σ approximately|First gas °|Drag nearby|
|---:|---:|---:|---:|---:|---:|
|25.4|7.62|194|.032–.039|unmarked|.269–.273|
|25.4|5.49|139|.044–.052|unmarked|.265–.267|
|38.1|7.62|290|.042–.049|77.7–78.0|.278–.280|
|50.8|7.62|387|.050–.061|76.2–77.1|.283–.287|
|50.8|4.88|248|.083–.139|80.0–81.3|about .30–.32|

At the same 7.62 m/s, near σ=.055 the smaller sphere gives about 78.5°, the larger about 76.7°. Speed alone loses this difference. The slow triangles have no overlap in σ with the first fast triangles. Near .09 the faster large sphere gives about 77°, the slower about 80.5°. Neither σ alone nor diameter alone suffices.

[Brennen, JFM 37 (1969), pp. 683–687, Figs. 9–11](https://authors.library.caltech.edu/records/46gc9-rw507/files/BRE006.pdf#page=13) adds his 1½ and 3 inch sphere measurements (legend 16–45 ft/s overall). At σ near .2 the 3 inch observations are around 73–76°, several 1½ inch points near 84–88°. He associates two trends with Re of 340 and 520 thousand and finds poor ordering by Weber number. The smooth potential calculation at σ=.2 puts departure around 59–60° and drag divided by 1+σ near .34. The experimental drag lines in Fig. 11 are other authors’ data. He suggests a nearly constant pressure region, some undershoot before recovery or error in cavity pressure. His photograph suggests a slope difference of about 7°.

[Brennen, Cavitation and Bubble Dynamics, §8.3, Figs. 8.5–8.7](https://media.library.caltech.edu/CaltechBOOK%3A1995.001/chap8.htm) interpolates metal sphere data at fixed σ. On [Fig. 8.6](https://media.library.caltech.edu/CaltechBOOK%3A1995.001/figs/fig806.gif) the σ=.1 triangles fall from about 90° at Re≈40,000 to 71° near 800,000. The .25 circles lie several degrees higher. On the 390×322 graphic x=49–375 covers two decades from 10⁴, y=204–75 covers 70–100°. Triangles near (176,136), (267,161), (300,173) give about (60k,86°), (220k,80°), (350k,77°). Allow about 1° for symbol width and rounding. This is a compilation including earlier data. Counting the same Hsu observations twice would exaggerate the evidence.

**Inference.** Use Re at comparable σ for the same surface class. Even within that class, lowering σ by .05 could easily move the result by a degree or two (Brennen Fig. 9). A ±3° sensitivity spans that shift plus reading uncertainty. It does not bound the bias from unsteady entry, air access or unknown wetting.

## Which edge could a shear calculation locate?

[Tassin Leger & Ceccio, JFM 376 (1998), §§2–6, Figs. 11–15 and Table 2](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/abs/examination-of-the-flow-near-the-leading-edge-of-attached-cavitation-part-1-detachment-of-twodimensional-and-axisymmetric-cavities/9C935F0DD3BE5DDC80729D19D8E20C7F) compare 25.4 mm brass and Teflon in ventilated flow, σ=.33–.52, with roughness below .1 and around 1 μm respectively. Static angles near 0 and 108° go with local interface angles about 30 and 150°. Shear separation shifts upstream by a few degrees on the hydrophobic object. The gap to gas decreases as Re rises. [Eq. 6.3 and Table 2](https://electronicsandbooks.com/edt/manual/Magazine/J/Journal%20of%20Fluid%20Mechanics/1998%20Volume%20376/S0022112098002766.pdf#page=20) give a usable axisymmetric Thwaites test with −.09 threshold. For the brass sphere they predict shear separation at 75±4° with cavity (78±4° observed), 80±4° without (82±4° observed). [Arakeri (1975)](https://authors.library.caltech.edu/records/ysnyq-r4213) also distinguishes these two edges and models their spacing semi-empirically. No such displacement is fixed here.

[Van Dommelen & Yapalparvi (2014)](https://web1.eng.famu.fsu.edu/~dommelen/papers/EJMBac.pdf#page=4) discuss why a zero in wall shear need not be unsteady breakaway. A slip trace gives the outer velocity. The unsteady viscous profile and particle trajectories require evolution and a history for newly wetted material. An instantaneous integral estimate omits that history. [Water entry review](https://www.sciencedirect.com/science/article/abs/pii/S0141118714000662) distinguishes free separation from release at a corner. [Duez et al.](https://www.nature.com/articles/nphys545) relate entrainment to wetting. The [impactor description](https://arxiv.org/pdf/2304.08672v3) lacks the dynamic wetting and gas path needed to time it. No tunnel angle supplies that clock.

[WaterEntrySHO at 2334a0e](https://github.com/harrislab-brown/WaterEntrySHO/tree/2334a0effd2a035de13272a1c9b0b82a3102b862) has five rigid R2223 records. Only 5 and 6 entered Z3’s inverse search. All other rigid files are R2964 truncated noses (see [Z4 geometry](z4-details.md)). Spring-mounted noses measure a different response.

I also checked [Brennen’s original ASME discussion, Fig. 1 and Plate 1](https://citeseerx.ist.psu.edu/document?doi=bfcc4b370153cac8ca12dee50f7f193a26f1ddea&repid=rep1&type=pdf). He explicitly combines Hsu and two of his own studies. Plate 1 compares a 3 inch sphere at 45 ft/s and σ=.15 with the potential wake. He distinguishes a short excursion below cavity pressure from longer exposure with time for nuclei to grow. Ventilation can change that exposure. This supports treating σ and Re separately and gives no transient onset.
