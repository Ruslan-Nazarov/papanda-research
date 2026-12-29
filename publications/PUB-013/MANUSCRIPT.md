# Joint prime-power towers and separated convex bounds in odd covering systems
## An alternative computer-assisted argument

Ruslan Nazarov — Papanda Research

Technical note ED08, version 1.0 · 29 December 2026. **Cross-model mathematical audit reported PASS; no human peer review. An alternative argument for a consequence of a stronger public result, not a claim of a new divisibility theorem.**

### Abstract

Let a finite collection of residue classes with pairwise distinct odd moduli greater than one cover the integers, and let Q be their least common multiple. We develop a computer-assisted argument for the necessary condition 27|Q or 25|Q or 13|Q. By adjoining two unused pure prime-power moduli when necessary, the exclusion of all remaining profiles is reduced to one joint (7,11)-tower problem. A probability-distortion comparison bounds the mass covered by larger primes through a sum of independently maximised convex functionals. The finite part decomposes into 72 nonnegative integer hinges; the unbounded part is controlled by a rearrangement estimate with a uniform rank correction. A finite exhaustive certificate covers 1,312 orbits of small-prime support types. The recorded maximum of the resulting rational bound is 0.9999937922328651, strictly below one. The argument is an alternative route to a partial obstruction, not a resolution of the odd distinct covering problem. A stronger public result of Cassidy [10–12] implies the same obstruction. The focus here is the joint-tower survivor estimate and the separated convex certificate. Their methodological novelty, efficiency and transferability have not been established.

## 1. Statement and context

**Theorem (computer-assisted; alternative proof).** If a finite family C = {a_i mod m_i} with distinct odd integers m_i > 1 covers Z and Q = lcm_i m_i, then
\[
27\mid Q\quad\text{or}\quad25\mid Q\quad\text{or}\quad13\mid Q.
\]
Equivalently, no cover exists with v_3(Q) ≤ 2, v_5(Q) ≤ 1 and 13 ∤ Q. The theorem neither excludes the three alternatives nor establishes existence of such a cover. The Erdős problem #7 remains distinct from this statement.

The proof uses the distortion approach to covering systems [1–3], and builds on the author's earlier F005 work [4]. The essential issue in this approach is separation of maxima: the supremum of a sum of convex potentials is generally **not** the sum of their individual suprema. The earlier combined-potential certificate E58 cannot by itself imply the theorem. The present note uses the larger independently maximised functional.

## 2. Reduction and the initial support

Assume the forbidden profile. If v_7(Q)<3, adjoin any class modulo 343; if v_11(Q)<2, adjoin any class modulo 121. Each added modulus is absent from the original cover, distinct from the other, and does not change v_3, v_5 or divisibility by 13. The enlarged family is still a cover. Work on the residue ring modulo lcm(Q,45) for this enlarged Q; unused ambient factors cause no difficulty. Write L_7≥3, L_11≥2 for the tower depths. The small coordinates are 9, 5, 7^{L_7}, 11^{L_11}; every other prime dividing Q is ≥17.

Classes of moduli 3 and 9 remove at most one whole branch modulo 3 and one node modulo 9. Hence five surviving nodes can be selected, three in one branch and two in another. Label them 0,1,2 and 3,4 respectively. For each fixed 3-free modulus d the multiplicities over these nodes of d,3d,9d are bounded componentwise by
\[
v\in\mathcal V=\{\mathbf 1+\mathbf 1_A+e_i:A\in\{\{0,1,2\},\{3,4\}\},\ i\in\{0,1,2,3,4\}\}.
\]
This holds even for missing classes or addresses outside the selected nodes, by adding artificial allowed addresses. These ten vectors bound potential hits and holes, not actual simultaneous configurations.

Choose the four vectors for d=5,7,49,11; denote them v_5,v_7,v_49,v_11. On node j select a rectangular support of exactly
\[
 R=5-v_{5,j},\quad C=343-49v_{7,j}-7v_{49,j}-3,\quad K=121-11v_{11,j}-3.
\]
There are enough surviving 5,343,121 classes since pure small prime powers at the last depths remove at most three classes each. The selected rectangles may be shrunk, without any monotonicity assumption about the certifier in C or K. Remove deeper pure 7- and 11-classes and all mixed small-prime classes. Section 3 establishes that each rectangle has survivors. Initial probability is drawn uniformly among these survivors on each node, with a node distribution p chosen solely from the support orbit, before large-prime addresses. A cover must cover every point of this support.

Four independent choices give 10^4 tuples. Permutations within the two branches preserve the problem and permute the weights. An exhaustive exact enumeration under S_3×S_2 gives 1,312 orbits; the canonical representatives and stabilisers are independently matched to the certificate input in check_ed08.py. No previous E51/E54 case distinctions or additional cascade are needed.

## 3. Survivor lemma and core multiplier

Fix a node (R,C,K); put D_7=7^{L_7-3}, D_11=11^{L_11-2}, c=C-1/2, k=K-3/10, s=343/6, t=121/10. After pure deep classes are removed, the sizes X,Y of the remaining coordinates obey X≥cD_7+1/2 and Y≥kD_11+3/10 by summing the geometric deletion counts (at most three classes per power).

With multiplicities at most three, mixed holes remove at most
\[
 Y(343D_7-1)/2 + 3X(121D_11-1)/10
 +3(R+1)(343D_7-1)(121D_11-1)/60.
\]
The three terms count families 5·7^b, 5·11^c and 7^b11^c or 5·7^b11^c respectively, with positive exponents as appropriate. The survivor lower bound is RXY minus these terms. Its partial derivatives in X,Y are positive throughout the indicated ranges (R≥2, C≥172, K≥85). Substitute the lower bounds for X,Y. The result is
\[
 m_L\ge \alpha D_7D_11+\alpha_{10}D_7+\alpha_{01}D_11+\alpha_{00},
\]
where
\[
\begin{aligned}
\alpha&=Rck-3(ks+ct+(R+1)st),\\
\alpha_{10}&=3((R+1)c+(R-2)s)/10,\\
\alpha_{01}&=((R+1)k+(R-2)t)/2,\\
\alpha_{00}&=(2R+5)/20 .
\end{aligned}
\]
All coefficients are positive (alpha≥41503/20); in particular every support survives. Let N=RCK, H=3(57K+12C+684(R+1)), m_*=N-H. Direct substitution gives alpha+alpha_10+alpha_01+alpha_00=m_*.

### 3.1 Actual hole multiplicities and the deficit ratio

There are 17 mixed core hole families: three 5·7^b, two 5·11^c, and twelve 7^b11^c or 5·7^b11^c, with 1≤b≤3, 1≤c≤2 as appropriate. Let w_i∈{1,2,3} be their completed local multiplicities from V. In the union bound substitute w_i for 3 in these families only, keeping deep families at 3. The expression remains increasing in X,Y (partial derivatives can only increase). Each unit of missing multiplicity restores H_i cells at the core depth and leading coefficient A_i:
- 5·7^b: H_i=7^{3-b}K, A_i=7^{3-b}k;
- 5·11^c: H_i=11^{2-c}C, A_i=11^{2-c}c;
- 5^a7^b11^c: H_i=A_i=R^{1-a}7^{3-b}11^{2-c}.

Set m(w)=m_*+Σ_i(3-w_i)H_i and κ(w)=alpha+Σ_i(3-w_i)A_i. The constant and single-depth coefficients remain positive because the missing-hole terms evaluated at the lower X,Y have nonnegative coefficients. Thus m_L≥κ(w)D_7D_11 even if actual holes are fewer. Moreover (H_i-A_i)/H_i is either 0, 3/(10K) or 1/(2C). The exact finite check on all 729 header triples verifies (m_*-alpha)/m_* ≥ max(3/(10K),1/(2C)). Therefore A_i/H_i ≥ alpha/m_* and
\[
 \kappa(w)\ge (\alpha/m_*)m(w).
\]
This direct ratio proof avoids relying on the direction of monotonicity of an inferred deficit in an earlier proof note.

A core cell has at most D_7D_11 surviving lifts. Its conditional mass is at most 1/κ(w). For a nonnegative nondecreasing convex g of the core load, the bathtub principle bounds its mean by Top_κ(g)/κ (fractional top sums use linear interpolation). Since κ≤m(w), this is bounded by
\[
 M\,\operatorname{Top}_{m(w)}(g)/m(w),\qquad M=m_*/\alpha.
\]
The equality of M with the rational header has been checked for all 729 triples. The bound permits arbitrary placements of the holes and does not assume the surviving cells form a rectangle.

### 3.2 Alignment

An individual core hit is the product of a whole or single 5-row, a subset of the 343 classes of maximum length C,49,7,1, and a subset of the 121 classes of maximum length K,11,1. Enlarge each allowed subset to its maximum permitted length then align as initial segments along each axis. In one coordinate, conditional on the other two, for every k the sum of the k largest loads is at most the sum over terms of min(k,length) times the nonnegative term weights. Aligned initial segments attain this bound. Concatenation of blocks preserves weak majorisation: partition the top k among blocks and apply the corresponding inequalities. Repeat on the three axes. Thus each increasing convex top-sum functional on the original loads is bounded by the aligned model. Combining this with Section 3.1 proves the core functional reduced to the finite geometry used below.

## 4. Large-prime distortion and separated maxima

Order the large primes increasingly. At stage q, let a(x) be the fraction of the new coordinate covered by classes whose largest prime is q, conditional on previous coordinates. Choose θ_q in (0,1), c_q=1/(1-θ_q). Change the new uniform-coordinate law by density c_q(a-θ_q)_+/a on the hit union, and min(c_q,1/(1-a)) on its complement, omitting empty pieces. This has total mass 1, preserves earlier marginals, assigns mass c_q(a-θ_q)_+ to the union, and bounds every residue class at depth h by c_q q^{-h}. Therefore coverage requires the sum of these stage losses to be at least 1.

**Conditional comparison.** For earlier prime coordinates i, an indicator event of depth h has conditional probability at most u_{i,h}, nonincreasing in h and uniform in the prior history. Replace all indicators on one coordinate by nested indicators at these probabilities. For fixed nonnegative weights b_j, sorted in decreasing order of probability bounds, set s_j=Σ_{l≤j}b_l. Convexity bounds the contribution of each actual indicator to the convex potential by I_j[g(s_j)-g(s_{j-1})]. Taking expectations gives exactly the nested-indicator upper bound. For a product of indicators repeat backwards over coordinates, conditioning on earlier real and later independent model coordinates, with nonnegative weights fixed by these values. Thus the earlier coordinates can be replaced by independent T_i with Pr(T_i≥h)=c_i i^{-h} for h≥1, inserting missing primes and extending depths to infinity by monotone domination. At the chosen thresholds these tails are ≤1.

For fixed earlier depths the number of available 3,5,7,11-free factors t is M_q=∏_{17≤i<q}(1+T_i), with product over primes. For any such t and a≥1, write X_{t,a}(z) for the number of small-modulus hit classes over divisors of 9·5·7^{L_7}·11^{L_11}; all factors correspond to distinct moduli. With zero padding, the coefficients λ_{t,a}=(q-1)q^{-a}/M_q sum to 1. Jensen's inequality gives
\[
 c_q(\sum_{t,a}q^{-a}X_{t,a}-\theta_q)_+
 \le c_q\theta_q\sum_{t,a}\lambda_{t,a}h_r(X_{t,a}),
 \quad h_r(u)=(ru-1)_+,\quad r=M_q/((q-1)\theta_q).
\]
Here z includes the small coordinates and their fixed probability law. Let T(g)=sup E_z g(X(z)), over all admissible small-class placements and allowable small supports/holes of the specified orbit and node measure p. Enlarging this set independently at different stages/model states is legitimate, since all coefficients are nonnegative. Therefore the stage loss is bounded by E[c_q θ_q T(h_r)]. Crucially, the collection of coefficients may be summed only **after** taking separate majorants. Nothing in this step asserts a common maximiser.

### 4.1 Certified dynamic-programming coefficients

For fixed X, h_r(X) is convex in r, hence so is T(h_r). For r≥1 use h_r(u)≤h_1(u)+(r-1)u. For 0≤r≤1/600 use h_r(u)≤r(u-600)_+. Otherwise use the chord of the consecutive grid positions j/600,(j+1)/600. These inequalities hold on unbounded loads, not merely for u≤600. The same inequality for a supremum follows by subadditivity and homogeneity.

The frozen DP uses prime cutoff 2,500,000, M≤28,000, and exact threshold schedule θ=0.27 for q≤29, 0.30 for q≤97, 0.32 for q≤9973, and 0.28 thereafter (q starts at 17). The distribution of T has probabilities 1-c_q/q at 0, c_q(q-1)/q^{a+1} at a≥1, with moments E(1+T)=1+c_q/(q-1) and E(1+T)^2=1+c_q(3q-1)/(q-1)^2. Track the states with depths 0..11; larger depths contribute their first moment c_q q^{-12}(13+1/(q-1)) times the current state. Products beyond the state cap go into a first-moment reserve. The reserve propagates by E(1+T); its current loss is bounded by c_q/(q-1) times the reserve times T(u), since h_r(u)≤ru. The second moment is tracked separately and exactly bounded above by the DP. Positive transitions allow upward interval arithmetic.

For q>2,500,000, (x-θ)_+≤x²/(4θ), so the coefficient of T(u²) is bounded by the sum of (625/504)E M_q²/(q-1)². Sum through P=5,999,993. With B=log P, K_0=3(25/18)/(1-3/P) and β=K_0/B<1, Rosser–Schoenfeld [5, Theorem 5] bounds the log growth of the second moment after P by β log(q/P)+1.5K_0/B². Summing over integers instead of primes and integrating the decreasing power function yields the remaining multiplier
\[
 H=(625/504)\exp(1.5K_0/B^2)(P/(P-2))^2/[P(1-\beta)].
\]
The original rigorous constant enclosure is H≤289281295216031/10^21; ED08 independently confirmed this bound with exact rational arithmetic. Logarithm can be enclosed by the atanh series after extracting powers of two, and exp by a Taylor series with positive remainder. The frozen dp_up.cpp implements the recurrence with outward rounding, and the archived reproduction matches up600.txt and EPS. A separate Gemini long-double interval verifier compiled with directed rounding was replayed on up600.txt: zero violations in 603 checks, including all 600 nonzero G entries. This is an independent implementation of the interval check, not formal verification.

Consequently the necessary inequality takes the form
\[
 1\le V_{sep}=L T(u)+Q_2 T(u^2)+\sum_j G_j T(h_{j/600})+E T((u-600)_+).
\]
All coefficients are nonnegative; the exact rational potential is φ(u)=Lu+Q_2u²+Σ_jG_j h_{j/600}(u)+E(u-600)_+. L,Q_2,G_j are dyadic numbers read exactly from up600.txt; E=2260545087137927/2^49. The notation Q_2 is unrelated to the lcm Q.

## 5. Correct independent-hinge core certificate

Let X=c_0+e denote total load, with c_0 from families (a,b,c), a∈{0,1}, 0≤b≤3, 0≤c≤2; there are 24 families, each with at most 3 hits, so 0≤c_0≤72 pointwise. For any increasing convex basis g with g(0)=0, the exact discrete expansion on this interval is
\[
 g(c_0)=\sum_{t=0}^{71}d_t(g)(c_0-t)_+,
\quad d_0(g)=g(1),\quad d_t(g)=g(t+1)-2g(t)+g(t-1)\ (t\ge1).
\]
All coefficients nonnegative. Let C_hat_t(s,p) bound the maximal mean of the core hinge over the support orbit s. Then for each g, T(core g)≤Σ_t d_t(g) C_hat_t. Summation with the DP coefficients gives d_t(φ), verified exactly against d_exact.tsv.

### 5.1 Finite algorithm C1–C6

The proof of soundness of the core certifier is the following finite optimisation argument (the full original analytical notes and exact source are supplied with this manuscript).

1. Evaluate hinge tables at integer loads, scaled by 2^56. All 72 tables are exact and monotonically convex.
2. Split the aligned core into layers b_0,b_1,b_2 for exponents 0,1,2 of 11. For each hinge write its value as g(b_0) + g(b_0+b_1)-g(b_0) + g(b_0+b_1+b_2)-g(b_0+b_1). Top_m is subadditive, allowing separate maxima of the three nonnegative arrays. The second and third arrays have support only on the 11- and 121-class layers respectively.
3. For fixed weights of the two base families, increase the remaining six L0 weights to 3 to give a pointwise upper base B_1; for the L2 increment also increase all eight L1 weights to 3 to make B_2. Convex increments are increasing in the base. Aligned loads can be computed by histograms. Comonotone pairing gives an upper bound for the top sums of increments: for x≥x', y≥y', the largest of the four increments g(x+y)-g(x) is the (x,y) increment and the aligned pair has at least the crossed pair's total by increasing differences. Thus each pair's descending two-vector weakly majorises the crossed pair, and a sequence of swaps gives the top-sum bound. This is different from assuming a positional upper bound on the base.
4. For the 17 hole families the completed weights determine the union-bound hole count h=N-m. On every h-segment, for fixed base weights, upper-bound each layer functional by an affine expression α+βh+Σ_f γ_f w_f. The remaining six or eight local weights are enumerated on {1,2,3}. On an interval of m not crossing a top-sum breakpoint, y(m)=M(A+mv)/m with A≥0 (times the exact table scale); it is convex. The full-increment sum has y=M A/m. Hence y minus an affine function of h is convex between breakpoints and checking the ends and every breakpoint suffices. The stored integer affine envelopes are rounded upwards and checked over those grids. Exact implementation in ed07_p.cpp and s58_ed07.cpp, with an independent Python implementation on selected tables.
5. For any five-node segment choice, eliminate the choice only if a necessary mask bound fails: for every nonempty subset of nodes sum the minimum/maximum possible family contributions from the ten vectors; a feasible h-vector cannot lie outside those ranges. The resulting list contains every feasible segment combination.
6. For each retained combination and both base vectors in V, sum the affine bounds with p_j and bound the maximisation by maximising each remaining contribution separately over V. This is a relaxation *upward*, and therefore safe. Maximise over all retained cases. Exact result C_hat_t is scaled by 2^72. A common histogram does not imply a common maximiser; each table has its own envelope and maximisation.

The code and checks are integral to this computer-assisted argument. Gemini reviewed these implementation steps and reported PASS. In particular, an integer-valued affine bound K satisfies g ≤ K if and only if ceil(g) ≤ K, justifying the breakpoint argument after rounding. The subsequent acceptance found that the overflow check had used a fallback for the included PHI128 array; the actual largest entry is 31261300912974902528. A conservative bound N·PHI·2^16·M_num takes 119 bits, below both the 120-bit guard and the 127-bit signed limit. Other bounds in that acceptance concern visible core operations and are not an exhaustive formal verification.

## 6. Infinite joint tail and correction for separated maxima

For every continuation family k=(a,b,c) outside the core, a∈{0,1}, define W_7(0)=C, W_7(b)=343/7^b for b≥1, W_11(0)=K, W_11(c)=121/11^c for c≥1, and
\[
 \mu_k=R^{1-a}W_7(b)W_11(c)/\alpha.
\]
By Section 3 a single class of that family has conditional mass at most μ_k. If its depth exceeds the actual period its contribution is zero. Each family has v_{j,k}≤3 hits on node j, componentwise bounded by a vector in V. Order families by decreasing μ_k, breaking ties lexicographically; r_k counts predecessors.

For any basis g define ψ(e)=g(72+e)-g(72). Convexity gives g(c_0+e)-g(c_0)≤ψ(e). The decreasing rearrangement of e is weakly majorised by E*(z)=Σ_k v_k 1_{z<μ_k}, since the integral over a set of measure u is at most Σ_k v_k min(u,μ_k). The convex nondecreasing ψ has its expectation bounded by this nested comparison. Abel summation (or finite truncation and monotone convergence) gives the bound Σ_k μ_k [ψ(V_k)-ψ(V_{k-1})], where V_k=Σ_{l≤k}v_l. As V_{k-1}≤3r_k and v_k≤3, convexity bounds the increment by v_k σ_g(r_k), where
\[
 \sigma_g(r)=(g(75+3r)-g(72+3r))/3.
\]
Thus the node mean tail is at most Σ_k v_k μ_k σ_g(r_k). No co-location across levels nor common vector across depths is assumed. The rank and geometric measure bounds below imply convergence even for the quadratic basis.

For nonnegative five-vectors z let J⁺(z)=Σ_jz_j+max(z_0+z_1+z_2,z_3+z_4)+max_j z_j, the exact maximum of v·z over V. Define I_{jk}=1 when b+c≤40 and μ_{jk} is strictly larger than the maximum at b+c=41, otherwise 0. A retained family has all its predecessors in the finite set. Its exact rank in the infinite list thus agrees with the finite rank. Important: the indicator is **node-specific** and must appear inside J⁺.

For each family in the finite set, compute r_min and r_max from the eight corner triples (R,C,K)∈{2,4}×{172,286}×{85,109}. The numerator ratio μ_{k'}/μ_k is a product of powers of R,C,K with exponents in {-1,0,1}; the common α cancels. Thus r_min counts families strictly above in every corner, r_max counts distinct families at least as high in some corner, and r_min≤r_{jk}≤r_max for every retained node. This reasoning makes no assumption about equality breaking. Define z_{jk}=p_j μ_{jk} I_{jk}. For each g,
\[
 J^+(z_{\cdot k}\sigma_g(r_{\cdot k}))\le\sigma_g(r_{max})J^+(z_{\cdot k}).
\]
On summing with the nonnegative coefficients of φ, the right side becomes σ_φ(r_max)J⁺(z). The *combined-potential* main-tail term is at least σ_φ(r_min)J⁺(z). Hence the separation penalty for this family is at most 3U_k[σ_φ(r_max)-σ_φ(r_min)], where U_k=max_corner numerator μ/alpha_min. Sum this rational expression over all 1,698 families in the finite set; ED07's exact integer comparisons give
\[
 \delta_T=\frac{8054984214170201038215924332126371928134515171371351798777582326663469301397976362960124971}{1510101246035287950284166273649887664632848786938459346247514110161048535809251344751085486080}<0.005334068981.
\]
Nonretained node-family terms are handled separately **before** maximising: use v≤3, and then sum the contributions of all bases. This yields the same remainder bound using φ, rather than applying a rank bracket to a node at which the family was not retained.

### 6.1 Unbounded remainder

For n=b+c the measure is at most B_0/(7^b11^c), B_0=4·343·121/alpha_min. A predecessor satisfies 7^{b'}11^{c'}≤(4/0.35)7^b11^c, since C≥343/2 and K≥0.7·121. Since 11^4<7^5 and 12<7², b'+c'≤1.25n+2. Counting nonnegative pairs and both a choices gives rank ≤3(n+30)^2. The secant is bounded by L+2Q_2(75+9(n+30)^2)+Σ(j/600)G_j+E. For n<15, the numerator is at least (7/20)343·121/11^14 while the maximum outside the box is at most 4·343·121/7^41. The former is strictly larger by the integer comparison 7·7^41>80·11^14, checked independently. Hence every nonretained term has n≥15. Sum the bound, with multiplicity 6 for both a choices and at most 3 hits, for 15≤n≤400. For n>400 replace 11 by 7 in the denominator; the successive polynomial-weighted geometric terms have ratio <4/7, and the factor 10^12·7^{-400}·B_0 dominates their sum, as independently checked in check_ed08.py. All computations are nonnegative rational and rounded upward at scale 2^120. The implementation adds 3 times the already conservative per-unit remainder; this extra factor is safe.

## 7. Certificate closure

Combining sections 4–6, for every orbit s and **any one fixed** probability p on the selected five nodes,
\[
 1\le V_{sep}(s,p)\le U(s,p)=\sum_{t=0}^{71}d_t(\phi)\widehat C_t(s,p)+\mathrm{Tail}(s,p)+\delta_T.
\]
The ED07 numerical witness supplies a rational p(s) (denominator 10,000) for every orbit. The original p works for 1,258 orbits; 54 cases used a new p and have all 72 hinge values at that same p. The full computation accepted 95,776 original-measure table rows, including the 1,312 PHI regression rows; 918 selected independent-implementation table comparisons gave no discrepancies. All final 1,312 exact U values are below one. The maximum occurs at orbit 51 and equals the rational number
\[
\frac{21907068643946425716925823590559884381341824079692572939961940610810079416709302725744869071868226065374062990102264252641}{21907204638771399249258648724318730998274686524237520828837613449466938649151177630305946705655918620764177305656360960000}.
\]
Approximately 0.9999937922328651, with gap ≈6.2077671×10^{-6}. This is a strict rational comparison, not a decimal threshold. This strict inequality gives the contradiction in the stated argument. The cross-model audit reported mathematical PASS; the conclusion remains a restricted divisibility obstruction, not a solution of the original open problem.

## 8. Reproducibility, limitations and novelty

The original private computation archive ED07-MC-FINAL-RETURN.zip (not distributed; numerical evidence and executable source are included in the public supplement) has SHA-256 43779b5285cc66ea8302dd1d47f2d3402545e6a218c3b56a11daa2ae404369e3. The public supplement provides the original mathematical data and source, with a new manifest and reproducibility instructions covering exact core integers, exact rational assembly and separate tail arithmetic. The MC-1 repeat was byte-identical; independent Python verification covered 918 selected cache cells, not the main original-measure matrix. Three deliberate data substitutions were rejected. The subsequent Gemini audit reported a further seven matching hinges at orbit 51 in the main matrix (t0, t1, t2, t8, t13, t32, t71) and recomputed the 1,312 final rational totals. Thus the full 94,464-cell main matrix still relies on one C++ implementation and a common input header. The Gemini audit passed gates 1–6 of the mathematical argument; the later acceptance corrected the overflow estimate above and independently replayed the interval check. These are cross-model and code checks, not human peer review or a formal proof assistant certificate.

### 8.1 Relationship to earlier work

Dai–Li–Li–Yi [1] establish the condition 45|Q. More directly, Eliott Cassidy [10] publicly states that, without any restrictions on the number or exponents of later primes, v₃(Q) ≤ 2 and v₅(Q) ≤ 1 imply 7·11·13 | Q. The repository history records the result in commits dated 10 December 2026. This implication contains the theorem of Section 1: if neither 27 nor 25 divides Q, Cassidy's conclusion implies 13|Q. A local replay of his published integer program returned total upper bounds 0.562124371896939658421167, 0.894373783252920646275292 and 0.987923028114239369852922 for the missing primes 7, 11 and 13, respectively. His seed-envelope enumeration [12] also reproduced 169 masks and all seven interval witnesses. Replaying these programs is not an independent formal proof of every supporting lemma.

The approaches share the probability-distortion framework and convex comparison. Cassidy uses a normalized 9×5 seed, a tier-cap hinge envelope, an integer distribution over the scalar product of random exponents, and first/third moment control of omitted mass and infinite tails. The present argument instead integrates explicit powers of 7 and 11 into the initial survivor geometry, estimates the mass of lifts, chooses orbit-dependent measures, and separates 72 hinge maxima before exact assembly with a rank-controlled tail. These differences are concrete, but neither a new theorem nor a demonstrated general advantage follows from them. Cassidy's stronger statement and far smaller exclusion-13 bound make it inappropriate to present our method as a stronger or more efficient solution. The value of the separate geometric construction as a transferable method remains an open editorial question.

Other related reported conditions include Eriksson [6], Gokalp [7] and Shin/Stroud [8–9]. These individual alternatives do not by themselves imply the theorem; the literature survey is not exhaustive. No global priority claim is made.

**Author and AI disclosure.** Ruslan Nazarov designed the research programme, coordinated AI-assisted derivation and local computations, and retains responsibility for the manuscript. ChatGPT, Claude and Gemini contributed to derivations, code, error identification and audits, as recorded in the project archive. Gemini provided the cross-model audit of ED08; no human mathematical referee has reviewed this version. No automated use of the four research graphs or proven methodological effectiveness is claimed.

### References

1. X. Dai, H. Li, J. Li, S. Yi, *On the moduli of distinct covering systems*, arXiv:2611.15110 (2026), https://arxiv.org/abs/2611.15110.
2. P. Balister, B. Bollobás, R. Morris, J. Sahasrabudhe, M. Tiba, *On the Erdős covering problem: the density of the uncovered set*, Invent. Math. 228 (2022), 377–414, https://doi.org/10.1007/s00222-021-01087-5.
3. B. Hough, P. P. Nielsen, *Covering systems with restricted divisibility*, Duke Math. J. 168 (2019), 3261–3295, https://doi.org/10.1215/00127094-2019-0058.
4. R. Nazarov, *Restrictions on the least common multiple of an odd distinct covering system*, F-005 (2026), https://doi.org/10.5281/zenodo.25472587. The earlier paper is cited for context, not taken as an unproved premise of this note.
5. J. B. Rosser, L. Schoenfeld, *Approximate formulas for some functions of prime numbers*, Illinois J. Math. 6 (1962), 64–94, https://doi.org/10.1215/ijm/1255631807.
6. L. Eriksson, *Universal q-Adic Tower Elimination and Sharp Divisibility Obstructions for Odd Distinct Covering Systems*, AIRR (2026), https://airr.science/papers/ARR-2026-392V98PPV884X8SR/versions/v1/.
7. A. Gokalp, *Odd covering systems: a kernel-checked lower bound 10^8 for the lcm of the moduli, and constraints in the distortion framework*, v3, https://doi.org/10.5281/zenodo.24899843.
8. L. Shin, *Every distinct odd covering system has a modulus divisible by 7*, working preprint, https://github.com/La5u/odd-covering-systems.
9. M. Stroud, *Divisibility by 315 in distinct odd covering systems*, unrefereed preprint, https://github.com/Stroudmj00/odd-coverings-315.

10. E. Cassidy, *Erdős #7: force 7, 11 and 13 in the shallow-tower case*, repository note, commit history dated 10 December 2026, https://github.com/eliottcassidy2000/math/blob/f2245ac814905f3305a332b341d46fa96684b2ac/05-knowledge/results/erdos7_force_7_11_13_shallow_towers_erdos_20261210.md.
11. E. Cassidy, *Erdős #7: 33-prime exclusion when the 3- and 5-towers are shallow*, repository note, https://github.com/eliottcassidy2000/math/blob/f2245ac814905f3305a332b341d46fa96684b2ac/05-knowledge/results/erdos7_33_prime_exclusion_shallow_towers_erdos_20261210.md.
12. E. Cassidy, *Erdős #7: exact real hinge envelope on the 9×5 seed*, repository note, https://github.com/eliottcassidy2000/math/blob/f2245ac814905f3305a332b341d46fa96684b2ac/05-knowledge/results/erdos7_nine_by_five_exact_hinge_erdos_20261210.md.
