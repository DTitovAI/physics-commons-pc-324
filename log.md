# Research log for Physics Commons PC-324

3 December 2026. We oriented legal flips by their Hamming distance from each initial configuration. Counting the allowed orders of pairs and triples of flips gave the criterion and exact error formulas in the [proof](README.md).

The [integer calculation](pxp.py) enumerated every periodic root at lengths 5 through 18. It checked 15,109 periodic roots, 6,744 open-chain roots and 13,224 independent-set roots over all labelled simple graphs of order at most five. Separate path counts checked the third-step formulas at compatible lengths up to 30. [Integer results](pxp-results.json)

The [finite-ring calculation](revivals.py) propagated the full Hamiltonian at lengths 10, 12, 15 and 20 and checked norm conservation. Its maxima are sampled at 0.05 intervals in the window from 2 to 7. [Return probabilities](returns.json)

The catalogue assigns expert review to PC-324. The combined classification was compared with the primary sources linked in the proof. Earlier work studies the vacuum and Néel seeds. Scientific priority and the proposed partial result are open to expert review. [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-324)
