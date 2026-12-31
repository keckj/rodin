# Numerical resolution and reference comparisons

Fixed means prescribed speed. Free means rigid recoil. Speed is in m/s. Cylinder denotes a hemisphere continued by a straight cylinder. Attached means signed pressure in sealed full supports. Only wetted also imposes the signed normal constraint on partial wall supports. All times use initial U.

## Finest coefficients and estimated uncertainty

Each entry is the result at n=640, first normal pitch .0025 R, cap .000125 and nominal outer radius 6 R, plus or minus the empirical estimate including grading. Use the larger of the last absolute joint spatial change and the sum of absolute separate coordinate changes. Add the absolute cap and 6 to 8 R changes, then the absolute growth .10 to .05 change measured at n=320. [Full scores](z1-scores.csv) also show the protocol estimate before adding the grading control. These estimates have no statistical confidence level.

|Motion and geometry|Law|0–.2|.2–.4|.4–.6|.6–.8|.8–1|Mean|
|---|---:|---:|---:|---:|---:|---:|---:|
|Fixed 6 sphere|released|0.9402 ± 0.0130|0.7989 ± 0.0155|0.5355 ± 0.0184|0.4586 ± 0.0170|0.4315 ± 0.0188|0.6329 ± 0.0148|
|Fixed 6 sphere|attached|0.9402 ± 0.0130|0.7989 ± 0.0155|0.5355 ± 0.0184|0.4586 ± 0.0170|0.4315 ± 0.0188|0.6329 ± 0.0148|
|Fixed 6 sphere|wetted|0.9347 ± 0.0166|0.7959 ± 0.0168|0.5408 ± 0.0271|0.4596 ± 0.0186|0.4316 ± 0.0202|0.6325 ± 0.0154|
|Fixed 6 cylinder|released|0.9402 ± 0.0130|0.7989 ± 0.0155|0.5355 ± 0.0184|0.4586 ± 0.0170|0.4317 ± 0.0188|0.6330 ± 0.0148|
|Fixed 6 cylinder|attached|0.9402 ± 0.0130|0.7989 ± 0.0155|0.5355 ± 0.0184|0.4586 ± 0.0170|0.4317 ± 0.0188|0.6330 ± 0.0148|
|Fixed 6 cylinder|wetted|0.9347 ± 0.0166|0.7936 ± 0.0171|0.5332 ± 0.0158|0.4567 ± 0.0151|0.4301 ± 0.0172|0.6296 ± 0.0154|
|Free 6 sphere|released|0.9339 ± 0.0129|0.7854 ± 0.0149|0.5236 ± 0.0179|0.4466 ± 0.0163|0.4190 ± 0.0174|0.6217 ± 0.0141|
|Free 6 sphere|attached|0.9339 ± 0.0129|0.7854 ± 0.0149|0.5236 ± 0.0179|0.4466 ± 0.0163|0.4190 ± 0.0174|0.6217 ± 0.0141|
|Free 6 sphere|wetted|0.9285 ± 0.0164|0.7825 ± 0.0162|0.5289 ± 0.0261|0.4477 ± 0.0179|0.4192 ± 0.0192|0.6213 ± 0.0147|
|Free 6 cylinder|released|0.9339 ± 0.0129|0.7854 ± 0.0149|0.5236 ± 0.0179|0.4466 ± 0.0163|0.4192 ± 0.0175|0.6217 ± 0.0141|
|Free 6 cylinder|attached|0.9339 ± 0.0129|0.7854 ± 0.0149|0.5236 ± 0.0179|0.4466 ± 0.0163|0.4192 ± 0.0175|0.6217 ± 0.0141|
|Free 6 cylinder|wetted|0.9285 ± 0.0164|0.7802 ± 0.0165|0.5214 ± 0.0153|0.4449 ± 0.0144|0.4177 ± 0.0163|0.6185 ± 0.0148|
|Free 4 sphere|released|0.9362 ± 0.0130|0.7916 ± 0.0152|0.5331 ± 0.0176|0.4586 ± 0.0164|0.4335 ± 0.0177|0.6306 ± 0.0145|
|Free 4 sphere|attached|0.9362 ± 0.0130|0.7916 ± 0.0152|0.5331 ± 0.0176|0.4586 ± 0.0164|0.4335 ± 0.0177|0.6306 ± 0.0145|
|Free 4 sphere|wetted|0.9307 ± 0.0166|0.7886 ± 0.0163|0.5383 ± 0.0259|0.4597 ± 0.0180|0.4336 ± 0.0193|0.6302 ± 0.0152|
|Free 4 cylinder|released|0.9362 ± 0.0130|0.7916 ± 0.0152|0.5331 ± 0.0176|0.4586 ± 0.0164|0.4336 ± 0.0177|0.6306 ± 0.0145|
|Free 4 cylinder|attached|0.9362 ± 0.0130|0.7916 ± 0.0152|0.5331 ± 0.0176|0.4586 ± 0.0164|0.4336 ± 0.0177|0.6306 ± 0.0145|
|Free 4 cylinder|wetted|0.9307 ± 0.0166|0.7863 ± 0.0166|0.5308 ± 0.0151|0.4569 ± 0.0146|0.4321 ± 0.0168|0.6274 ± 0.0152|

## Decisions including grading

Inside and outside mean the entire estimated interval lies inside or outside the frozen band. Edge means it intersects a band edge. Point decisions before accounting for numerical uncertainty are available in [the score table](z1-scores.csv).

|Motion and geometry|Law|Reference|0–.2|.2–.4|.4–.6|.6–.8|.8–1|Mean|Peak|Late half|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|Fixed 6 sphere|released|rigid 6|inside|inside|inside|outside|outside|edge|—|—|
|Fixed 6 sphere|released|theory|inside|inside|inside|outside|outside|edge|—|—|
|Fixed 6 sphere|attached|rigid 6|inside|inside|inside|outside|outside|edge|—|—|
|Fixed 6 sphere|attached|theory|inside|inside|inside|outside|outside|edge|—|—|
|Fixed 6 sphere|wetted|rigid 6|inside|inside|inside|outside|outside|edge|—|—|
|Fixed 6 sphere|wetted|theory|inside|inside|inside|outside|outside|edge|—|—|
|Fixed 6 cylinder|released|rigid 6|inside|inside|inside|outside|outside|edge|—|—|
|Fixed 6 cylinder|released|theory|inside|inside|inside|outside|outside|edge|—|—|
|Fixed 6 cylinder|attached|rigid 6|inside|inside|inside|outside|outside|edge|—|—|
|Fixed 6 cylinder|attached|theory|inside|inside|inside|outside|outside|edge|—|—|
|Fixed 6 cylinder|wetted|rigid 6|inside|inside|inside|outside|outside|edge|—|—|
|Fixed 6 cylinder|wetted|theory|inside|inside|inside|outside|outside|edge|—|—|
|Free 6 sphere|released|rigid 6|inside|inside|inside|outside|outside|edge|—|—|
|Free 6 sphere|attached|rigid 6|inside|inside|inside|outside|outside|edge|—|—|
|Free 6 sphere|wetted|rigid 6|inside|inside|inside|outside|outside|edge|—|—|
|Free 6 cylinder|released|rigid 6|inside|inside|inside|outside|outside|edge|—|—|
|Free 6 cylinder|attached|rigid 6|inside|inside|inside|outside|outside|edge|—|—|
|Free 6 cylinder|wetted|rigid 6|inside|inside|inside|outside|outside|edge|—|—|
|Free 4 sphere|released|rigid 4|inside|inside|inside|outside|outside|outside|inside|outside|
|Free 4 sphere|attached|rigid 4|inside|inside|inside|outside|outside|outside|inside|outside|
|Free 4 sphere|wetted|rigid 4|inside|inside|inside|outside|outside|outside|inside|outside|
|Free 4 cylinder|released|rigid 4|inside|inside|inside|outside|outside|outside|inside|outside|
|Free 4 cylinder|attached|rigid 4|inside|inside|inside|outside|outside|outside|inside|outside|
|Free 4 cylinder|wetted|rigid 4|inside|inside|inside|outside|outside|outside|inside|outside|

## Refinement at a common cap

The cap is .00025 in R/U. Accepted steps can be shorter. Losses P and T are the gross pressure projection (including turning) and momentum transfer losses through τ=1 in ρR³U². The next table checks the last joint refinement with a reduced cap.

|Motion and geometry|Law|n|0–.2|.2–.4|.4–.6|.6–.8|.8–1|P|T|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|Fixed 6 sphere|released|80|0.9110|0.7884|0.5579|0.4707|0.4404|0.0470|0.1816|
|Fixed 6 sphere|released|160|0.9196|0.7957|0.5455|0.4636|0.4353|0.0317|0.1420|
|Fixed 6 sphere|released|320|0.9313|0.7992|0.5393|0.4607|0.4336|0.0215|0.1120|
|Fixed 6 sphere|released|640|0.9403|0.7990|0.5356|0.4586|0.4318|0.0147|0.0935|
|Fixed 6 sphere|attached|80|0.9110|0.7884|0.5579|0.4707|0.4404|0.0470|0.1816|
|Fixed 6 sphere|attached|160|0.9196|0.7957|0.5455|0.4636|0.4353|0.0317|0.1420|
|Fixed 6 sphere|attached|320|0.9313|0.7992|0.5393|0.4607|0.4336|0.0215|0.1120|
|Fixed 6 sphere|attached|640|0.9403|0.7990|0.5356|0.4586|0.4317|0.0147|0.0935|
|Fixed 6 sphere|wetted|80|0.9083|0.7669|0.5449|0.4889|0.4755|0.0504|0.1760|
|Fixed 6 sphere|wetted|160|0.9144|0.7785|0.5494|0.4868|0.4374|0.0378|0.1472|
|Fixed 6 sphere|wetted|320|0.9245|0.7904|0.5520|0.4624|0.4343|0.0263|0.1172|
|Fixed 6 sphere|wetted|640|0.9347|0.7961|0.5406|0.4593|0.4318|0.0181|0.0966|
|Fixed 6 cylinder|released|80|0.9110|0.7884|0.5579|0.4707|0.4405|0.0470|0.1786|
|Fixed 6 cylinder|released|160|0.9196|0.7957|0.5455|0.4636|0.4354|0.0317|0.1394|
|Fixed 6 cylinder|released|320|0.9313|0.7992|0.5393|0.4607|0.4338|0.0215|0.1097|
|Fixed 6 cylinder|released|640|0.9403|0.7990|0.5356|0.4586|0.4319|0.0148|0.0910|
|Fixed 6 cylinder|attached|80|0.9110|0.7884|0.5579|0.4707|0.4405|0.0470|0.1785|
|Fixed 6 cylinder|attached|160|0.9196|0.7957|0.5455|0.4636|0.4354|0.0317|0.1394|
|Fixed 6 cylinder|attached|320|0.9313|0.7992|0.5393|0.4607|0.4338|0.0215|0.1097|
|Fixed 6 cylinder|attached|640|0.9403|0.7990|0.5356|0.4586|0.4319|0.0148|0.0910|
|Fixed 6 cylinder|wetted|80|0.9083|0.7669|0.5391|0.4560|0.4282|0.0455|0.1697|
|Fixed 6 cylinder|wetted|160|0.9144|0.7782|0.5359|0.4562|0.4292|0.0315|0.1337|
|Fixed 6 cylinder|wetted|320|0.9245|0.7890|0.5346|0.4570|0.4306|0.0216|0.1066|
|Fixed 6 cylinder|wetted|640|0.9347|0.7936|0.5331|0.4567|0.4303|0.0149|0.0895|
|Free 6 sphere|released|80|0.9045|0.7751|0.5462|0.4584|0.4278|0.0467|0.1786|
|Free 6 sphere|released|160|0.9136|0.7824|0.5334|0.4515|0.4229|0.0315|0.1398|
|Free 6 sphere|released|320|0.9252|0.7857|0.5273|0.4488|0.4211|0.0214|0.1104|
|Free 6 sphere|released|640|0.9341|0.7854|0.5238|0.4467|0.4193|0.0147|0.0921|
|Free 6 sphere|attached|80|0.9045|0.7752|0.5461|0.4585|0.4278|0.0467|0.1786|
|Free 6 sphere|attached|160|0.9136|0.7824|0.5334|0.4515|0.4229|0.0315|0.1398|
|Free 6 sphere|attached|320|0.9252|0.7857|0.5273|0.4488|0.4211|0.0214|0.1104|
|Free 6 sphere|attached|640|0.9341|0.7854|0.5238|0.4467|0.4193|0.0147|0.0921|
|Free 6 sphere|wetted|80|0.9020|0.7540|0.5333|0.4758|0.4622|0.0500|0.1729|
|Free 6 sphere|wetted|160|0.9083|0.7657|0.5371|0.4743|0.4248|0.0375|0.1448|
|Free 6 sphere|wetted|320|0.9185|0.7771|0.5396|0.4505|0.4218|0.0261|0.1154|
|Free 6 sphere|wetted|640|0.9286|0.7826|0.5287|0.4474|0.4195|0.0180|0.0952|
|Free 6 cylinder|released|80|0.9045|0.7751|0.5462|0.4584|0.4279|0.0467|0.1757|
|Free 6 cylinder|released|160|0.9136|0.7824|0.5334|0.4515|0.4230|0.0315|0.1373|
|Free 6 cylinder|released|320|0.9252|0.7857|0.5273|0.4488|0.4212|0.0214|0.1081|
|Free 6 cylinder|released|640|0.9341|0.7854|0.5238|0.4467|0.4194|0.0147|0.0897|
|Free 6 cylinder|attached|80|0.9045|0.7752|0.5461|0.4585|0.4279|0.0468|0.1757|
|Free 6 cylinder|attached|160|0.9136|0.7824|0.5334|0.4515|0.4230|0.0315|0.1373|
|Free 6 cylinder|attached|320|0.9252|0.7857|0.5273|0.4488|0.4212|0.0214|0.1081|
|Free 6 cylinder|attached|640|0.9341|0.7854|0.5238|0.4467|0.4194|0.0147|0.0897|
|Free 6 cylinder|wetted|80|0.9020|0.7540|0.5279|0.4444|0.4163|0.0452|0.1669|
|Free 6 cylinder|wetted|160|0.9083|0.7655|0.5241|0.4444|0.4171|0.0314|0.1317|
|Free 6 cylinder|wetted|320|0.9185|0.7757|0.5228|0.4453|0.4183|0.0215|0.1051|
|Free 6 cylinder|wetted|640|0.9286|0.7801|0.5214|0.4449|0.4181|0.0148|0.0882|
|Free 4 sphere|released|80|0.9068|0.7811|0.5539|0.4694|0.4411|0.0470|0.1802|
|Free 4 sphere|released|160|0.9158|0.7883|0.5422|0.4630|0.4365|0.0317|0.1412|
|Free 4 sphere|released|320|0.9274|0.7919|0.5364|0.4606|0.4353|0.0215|0.1115|
|Free 4 sphere|released|640|0.9363|0.7916|0.5332|0.4587|0.4335|0.0148|0.0931|
|Free 4 sphere|attached|80|0.9068|0.7811|0.5539|0.4695|0.4411|0.0470|0.1802|
|Free 4 sphere|attached|160|0.9158|0.7883|0.5422|0.4630|0.4365|0.0317|0.1412|
|Free 4 sphere|attached|320|0.9274|0.7919|0.5364|0.4606|0.4353|0.0215|0.1115|
|Free 4 sphere|attached|640|0.9363|0.7916|0.5332|0.4587|0.4335|0.0148|0.0931|
|Free 4 sphere|wetted|80|0.9041|0.7601|0.5411|0.4870|0.4755|0.0503|0.1746|
|Free 4 sphere|wetted|160|0.9105|0.7715|0.5460|0.4858|0.4385|0.0377|0.1463|
|Free 4 sphere|wetted|320|0.9207|0.7832|0.5489|0.4623|0.4360|0.0263|0.1166|
|Free 4 sphere|wetted|640|0.9308|0.7888|0.5381|0.4594|0.4335|0.0181|0.0961|
|Free 4 cylinder|released|80|0.9068|0.7811|0.5539|0.4694|0.4412|0.0470|0.1773|
|Free 4 cylinder|released|160|0.9158|0.7883|0.5422|0.4630|0.4367|0.0317|0.1387|
|Free 4 cylinder|released|320|0.9274|0.7919|0.5364|0.4606|0.4355|0.0215|0.1092|
|Free 4 cylinder|released|640|0.9363|0.7916|0.5332|0.4587|0.4337|0.0148|0.0906|
|Free 4 cylinder|attached|80|0.9068|0.7811|0.5539|0.4695|0.4412|0.0470|0.1773|
|Free 4 cylinder|attached|160|0.9158|0.7883|0.5422|0.4630|0.4367|0.0317|0.1387|
|Free 4 cylinder|attached|320|0.9274|0.7919|0.5364|0.4606|0.4355|0.0215|0.1092|
|Free 4 cylinder|attached|640|0.9363|0.7916|0.5332|0.4587|0.4337|0.0148|0.0906|
|Free 4 cylinder|wetted|80|0.9041|0.7601|0.5355|0.4554|0.4295|0.0455|0.1685|
|Free 4 cylinder|wetted|160|0.9105|0.7713|0.5330|0.4559|0.4308|0.0315|0.1330|
|Free 4 cylinder|wetted|320|0.9207|0.7818|0.5320|0.4571|0.4325|0.0216|0.1062|
|Free 4 cylinder|wetted|640|0.9308|0.7864|0.5308|0.4569|0.4325|0.0149|0.0891|

## Accepted losses, recoil and steep-wall loading

Joint sequence n=160, 320, 640 at caps .0005, .00025, .000125. The remaining columns give finest final depth and speed in R and U, integrated upward water impulse and signed normal impulse on slopes past 45° in N s. Peak uses a moving window of .05 and late means [.5,1].

|Motion and geometry|Law|P sequence|T sequence|Depth|Speed|Up|Steep|Peak|Late|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|Fixed 6 sphere|released|0.0328 → 0.0215 → 0.0144|0.1393 → 0.1120 → 0.0946|1.00000|1.00000|0.06553|0.00684|1.04719|0.45615|
|Fixed 6 sphere|attached|0.0328 → 0.0215 → 0.0144|0.1393 → 0.1120 → 0.0946|1.00000|1.00000|0.06553|0.00684|1.04719|0.45615|
|Fixed 6 sphere|wetted|0.0390 → 0.0263 → 0.0174|0.1432 → 0.1172 → 0.0987|1.00000|1.00000|0.06549|0.00524|1.03932|0.45695|
|Fixed 6 cylinder|released|0.0328 → 0.0215 → 0.0144|0.1366 → 0.1097 → 0.0922|1.00000|1.00000|0.06553|0.00685|1.04719|0.45623|
|Fixed 6 cylinder|attached|0.0328 → 0.0215 → 0.0144|0.1366 → 0.1097 → 0.0922|1.00000|1.00000|0.06553|0.00685|1.04719|0.45623|
|Fixed 6 cylinder|wetted|0.0326 → 0.0216 → 0.0144|0.1308 → 0.1066 → 0.0909|1.00000|1.00000|0.06519|0.00604|1.03932|0.45440|
|Free 6 sphere|released|0.0326 → 0.0214 → 0.0143|0.1371 → 0.1104 → 0.0932|0.99210|0.98750|0.06437|0.00667|1.03949|0.44405|
|Free 6 sphere|attached|0.0326 → 0.0214 → 0.0143|0.1371 → 0.1104 → 0.0932|0.99210|0.98750|0.06437|0.00667|1.03949|0.44405|
|Free 6 sphere|wetted|0.0387 → 0.0261 → 0.0173|0.1409 → 0.1154 → 0.0973|0.99212|0.98751|0.06433|0.00508|1.03185|0.44485|
|Free 6 cylinder|released|0.0326 → 0.0214 → 0.0143|0.1345 → 0.1081 → 0.0908|0.99210|0.98750|0.06437|0.00667|1.03949|0.44412|
|Free 6 cylinder|attached|0.0326 → 0.0214 → 0.0143|0.1345 → 0.1081 → 0.0908|0.99210|0.98750|0.06437|0.00667|1.03949|0.44412|
|Free 6 cylinder|wetted|0.0325 → 0.0215 → 0.0143|0.1288 → 0.1051 → 0.0896|0.99216|0.98759|0.06404|0.00588|1.03185|0.44240|
|Free 4 sphere|released|0.0328 → 0.0215 → 0.0144|0.1385 → 0.1115 → 0.0942|0.99579|0.99480|0.04353|0.00457|1.04216|0.45666|
|Free 4 sphere|attached|0.0328 → 0.0215 → 0.0144|0.1385 → 0.1115 → 0.0942|0.99579|0.99480|0.04353|0.00457|1.04216|0.45666|
|Free 4 sphere|wetted|0.0389 → 0.0263 → 0.0174|0.1423 → 0.1166 → 0.0982|0.99581|0.99482|0.04350|0.00350|1.03442|0.45746|
|Free 4 cylinder|released|0.0328 → 0.0215 → 0.0144|0.1359 → 0.1092 → 0.0918|0.99579|0.99480|0.04353|0.00457|1.04216|0.45673|
|Free 4 cylinder|attached|0.0328 → 0.0215 → 0.0144|0.1359 → 0.1092 → 0.0918|0.99579|0.99480|0.04353|0.00457|1.04216|0.45673|
|Free 4 cylinder|wetted|0.0327 → 0.0216 → 0.0144|0.1301 → 0.1062 → 0.0905|0.99585|0.99490|0.04330|0.00404|1.03442|0.45501|

## Wall pressure on the free 6 m/s cylinder

Area and time averages in ρU² over the last fifth. The released profile is an exact n=320 replay. The n=640 sealed profile includes gas access. Compare wetted pressure and liquid fill in the same angular intervals. The wall control volume shrinks with pitch.

|Ring|Released 320|Sealed 640|Wetted 160|Wetted 320|Wetted 640|Released fill 320|Wetted fill 640|
|---|---:|---:|---:|---:|---:|---:|---:|
|0–5°|0.64134|0.63992|0.64090|0.64122|0.63988|1.0000|1.0000|
|15–20°|0.54940|0.54827|0.55149|0.54920|0.54819|1.0000|1.0000|
|30–35°|0.34981|0.34808|0.34848|0.34939|0.34788|1.0000|1.0000|
|40–45°|0.19024|0.18884|0.19045|0.18955|0.18848|1.0000|1.0000|
|45–50°|0.11534|0.11326|0.11683|0.11442|0.11279|1.0000|1.0000|
|50–55°|0.04887|0.04742|0.04878|0.04759|0.04676|1.0000|1.0000|
|55–60°|0.00590|0.00562|0.00216|0.00355|0.00440|0.9965|0.9972|
|60–65°|0.00000|0.00000|-0.00733|-0.00366|-0.00184|0.7105|0.9464|
|65–70°|0.00000|0.00000|-0.00718|-0.00359|-0.00180|0.1430|0.8835|
|70–75°|0.00000|0.00000|-0.00710|-0.00355|-0.00179|0.0048|0.8261|
|75–80°|0.00000|0.00000|-0.00707|-0.00354|-0.00178|0.0000|0.7740|
|80–85°|0.00000|0.00000|-0.00709|-0.00355|-0.00180|0.0000|0.7268|
|85–90°|0.00000|0.00000|-0.00713|-0.00357|-0.00182|0.0000|0.6815|
|90–95°|0.00000|0.00000|-0.00080|-0.00020|-0.00005|0.0000|0.6316|
|95–100°|0.00000|0.00000|0.00000|0.00000|0.00000|0.0000|0.5702|
|100–105°|0.00000|0.00000|0.00000|0.00000|0.00000|0.0000|0.5029|
