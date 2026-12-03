# Exact second and third forward-scattering steps for product states of the periodic PXP chain

Physics Commons PC-324, with an application to PC-352. Partial result, 3 December 2026.

**Theorem.** Consider the bare nearest-neighbour PXP Hamiltonian with unit flip amplitudes on a periodic chain of length $L\ge10$. Take any blockade-allowed computational basis state as the root. Up to shifts, the second backward step of the forward-scattering approximation (FSA) is exact precisely for the repetitions of $0$, $10$, $100$ and $10100$. A motif is available when its length divides $L$. In each of these four cases the third backward step has strictly positive error. Thus every product root in the computational basis has an error by step three.

### Normalization

Vertices of the configuration graph are independent sets of the site graph. An edge toggles one site. Fix a root $I$. Split the adjacency matrix into $H^+$ and $H^-=(H^+)^\mathsf{T}$ according to increasing and decreasing Hamming distance from $I$. Let $w_k=(H^+)^k|I\rangle$ and $v_k=w_k/\|w_k\|$. Count each shortest directed path with weight one. We measure the squared backward error by

$$ e_k^2=\|(1-v_{k-1}v_{k-1}^\mathsf{T})H^-v_k\|^2. $$

The first step is always exact. This definition concerns the actual spin-flip Hamiltonian acting on the forward vectors. It also specifies which normalization to use in comparing errors.

### A local count on any finite simple blockade graph

Write $U$ for the empty sites with no occupied neighbour. The first layer consists of deleting one site of $I$ or adding one site of $U$. Its size is $d=|I|+|U|$, and every first-layer amplitude equals one. For $i\in I$, let $p_i$ count neighbours for which $i$ is the only occupied neighbour. For $i\in U$, let $a_i$ count neighbours in $U$. The amplitude of $H^-w_2$ at the first-layer vertex obtained by flipping $i$ is

$$
 W_i=\begin{cases}
 2(d-1)+p_i & i\in I,\\
 2(d-1)-2a_i & i\in U .
 \end{cases}
$$

To see this, pair the first flip with a second, distinct flip. A compatible pair of initially legal flips gives two possible orders and contributes two to $W_i$. Removing an occupied site also enables its $p_i$ private neighbours, each in one order. Adding an empty site rules out the $a_i$ conflicting additions. The final two changed bits determine the unordered pair, so this exhausts the paths. The second step is exact precisely when the $W_i$ are all equal, provided $w_2\ne0$.

### Consequences for a ring

For the vacuum, $U$ is the regular cycle, so $W_i$ is constant. If both $I$ and $U$ are nonempty, equality would force every $p_i$ and $a_i$ to vanish. Every occupied site would then require an occupied site two steps away in both directions. On an even cycle this fills a whole parity class and leaves $U$ empty. On an odd cycle it contradicts the blockade. This rules out the mixed case.

The remaining roots are maximal independent sets. Consecutive occupied sites are two or three lattice spacings apart. Mark each gap of length three with a 1 and each gap of length two with a 0. At an occupied site $p_i$ is the sum of its two incident marks. Constant sums force the mark sequence to be constant or alternating, since successive equations give $b_{i-1}=b_{i+1}$. These possibilities give the motifs $10$, $100$ and $10100$. Reflection of the last motif is a shift.

For an open path of length at least five, the same local rule also gives an endpoint test. A mixed root with zero private-neighbour counts would have to occupy both endpoints and fill the intervening alternating sites, again leaving $U$ empty. The vacuum fails since the path has two vertex degrees. For a maximal root append a left and a right mark to the sequence of internal gap marks. Each endpoint mark equals one if an empty site lies between the outermost occupied site and the end, and zero otherwise. Exactness is equivalent to equality of marks two positions apart throughout this augmented sequence.

### Third-layer count

For the three maximal roots let $m=|I|$. The layer-two vertices are of type $A$ (remove an unordered pair of occupied sites, amplitude 2) or $B$ (remove one occupied site and add one of its private neighbours, amplitude 1). Let $p$ be the common private-neighbour count and $s$ the number of short gaps, of length two. The three motifs have $(p,s)=(0,m),(2,0),(1,m/2)$ respectively. Each short gap corresponds to a distinct pair of occupied sites for the lengths under consideration.

At layer three, there are $\binom m3$ triple deletions of amplitude 6. There are $mp(m-1)$ double deletions with one private addition of amplitude 3, since the owner of the added site must be removed first relative to that addition. There are $s$ double deletions with an addition in a short gap, each of amplitude 2. Finally there are $m\binom p2$ single deletions with two private additions, each of amplitude 2. The two private neighbours of a site on these cycles, when present, are compatible. Adding three sites cannot be the first three flips from a maximal root.

Consequently $\|w_2\|^2=4\binom m2+mp$ and $\|w_3\|^2=36\binom m3+9mp(m-1)+4s+4m\binom p2$. For $A$ the amplitude of $H^-w_3$ is $6(m-2)+6p+2{\bf 1}_{\{\text{short pair}\}}$. For $B$ it is $3(m-1)+2(p-1)$. These are obtained by summing the amplitudes of the layer-three descendants just enumerated. Substitution in the projection formula gives the following exact values.

| Motif | $m$ | $e_3^2$ |
| --- | --- | --- |
| $10$ | $L/2$ | $\dfrac{2(m-3)}{(m-1)[3(m-1)(m-2)+2]}$ |
| $100$ | $L/3$ | $\dfrac{m-1}{m(3m^2-1)}$ |
| $10100$ | $2L/5$ | $\dfrac{2(2m-3)}{(2m-1)(6m^2-9m+5)}$ |

For example, in the period-five case $H^-w_3$ equals $3(m-1)w_2$ plus twice the indicator of the $m/2$ short pairs. That indicator has a nonzero component perpendicular to $w_2$. This already proves strict leakage without evaluating its norm.

For the vacuum, an independent $k$-set has amplitude $k!$. At layer two, pairs at separation two admit $L-5$ third additions. All other allowed pairs admit $L-6$. There are $L$ special pairs among $L(L-3)/2$ allowed pairs. For triples, reserve three occupied sites and one following vacancy per occupied site. Distributing the remaining $L-6$ vacancies in the three gaps, choosing the first occupied site and dividing by three gives $L(L-4)(L-5)/6$ triples. Projecting away the constant pair vector gives $e_3^2=6/[(L-3)(L-4)]$. All four formulas are positive on their stated domains, which proves the theorem.

### Numerical tests and physical scope

Integer enumeration checked every allowed periodic root at each length 5 through 18, a total of 15,109 states. A separate graph walk checked the local formula for every independent set of every labelled simple graph on up to five vertices, covering 13,224 graph–root pairs. The open-path test covered 6,744 roots at lengths 5 through 16. Independent path multiplication also checks the third-layer formulas for compatible motifs at lengths 10, 12, 15, 16, 18, 20, 24 and 30. [Integer enumeration](pxp.py) · [Counts and exact fractions](pxp-results.json)

For the full periodic Hamiltonian at $L=20$, the largest return probabilities on the sample grid $t=2,2.05,\ldots,7$ were approximately $0.75452$ for $10$ and $0.0014893$ for $10100$. The period-five family therefore supplies an explicit case where the first two backward steps close exactly and the observed finite-size return remains small over this window. The theorem classifies the first FSA errors. The behaviour at late times and in the thermodynamic limit remains open. [Full-Hamiltonian propagation](revivals.py) · [Finite-ring data](returns.json)

Turner and collaborators studied the forward construction and revivals for distinguished initial states. Prior analyses also address vacuum and Néel errors. Pandey and Bar Lev solve the FSA hopping problem for an open chain rooted at the Néel state. The contribution proposed here is the necessity-and-sufficiency result over **every** computational-basis root of a cycle and the uniform third-step obstruction, including the period-five formula. We did not locate that combined statement in the works checked. [Turner et al.](https://arxiv.org/abs/1806.10933) · [Mukherjee et al.](https://arxiv.org/abs/2005.07715) · [Complexity and FSA errors](https://arxiv.org/abs/2305.13322) · [Pandey and Bar Lev](https://arxiv.org/abs/2611.36263) · [Early-time survival probabilities](https://arxiv.org/abs/2406.12968) · [Vertex orbits of the configuration graphs](https://arxiv.org/abs/1407.4962)

### Reproduction

Run the following commands from the directory containing the source and the reference JSON files. The integer check uses only the Python standard library. The finite-ring evolution was tested with Python 3.12.14, NumPy 2.3.5 and SciPy 1.18.1.

    python -B pxp.py
    python -B revivals.py
