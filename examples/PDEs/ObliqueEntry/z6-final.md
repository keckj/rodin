|Steel case|Published speed|S3 speed|Change needed|S3 impulse tilt|S3 brake / lift sampled before stop|Estimated speed change from that interval alone|
|:--|--:|--:|--:|--:|--:|--:|
|W2|50.86|53.447|−2.587|45.23°|0.163% / 0.623%|−0.00032|
|W4|38.75|42.693|−3.943|61.43°|0.124% / 0.713%|−0.00246|

**(c) Undecided. No part of either actual path passed both balance tests.** Speeds are in m/s. S3 uses the first rising return of the sphere bottom to still water. Tilt is measured from vertical towards braking. The last column replaces only the sampled S2 impulse by the fitted result and holds the rest fixed. Even there the momentum errors correspond to 0.0079 and 0.0167 m/s. A whole-event speed correction cannot be estimated from these runs.

**What failed.** The independent 3D Rodin mesh fits the water surface and the wet underside with one height per horizontal point. It passes E1's early force bands but overpredicts both vertical reference loads by about 31%. Work goes missing as new points contact the sphere. At the S3 spacing the last samples before excessive steepness are 67.1 and 62.4 μs after first touch. Energy falls short by 70% and 72%. All the sampled impulse lies in the belly sector. The front later supplies 60% and 86% of S3 braking, respectively. The independent solution never tests that load.

**Fallback.** At the two peak-load depths, the accelerating tows give tilts within 1° of S2 at scaled time one. The sensitivity is 8° and 15°. On slower tows the first constant-speed interval fails momentum by 32% and 59% of its impulse. Neither comparison isolates an S2 error or excludes one.

The next test needs a mesh that follows both faces of the spray sheet and accounts for work at first contact. The two vertical checks should pass before using it to judge the steel exits.

[Force and shape](z6-force.svg) · [Paired histories](z6-table.csv) · [Evidence](z6-details.md) · [Methods](z6-methods.md) · [Early validation](z6-early.md) · [Plan](z6-plan.md) · [Log](z6-status.md)
