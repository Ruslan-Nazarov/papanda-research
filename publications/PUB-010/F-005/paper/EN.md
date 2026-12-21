# Restrictions on the least common multiple of an odd distinct covering system

**Ruslan Nazarov** · Papanda Research

*Dedicated to my niece, Yasmin Nazarova.*

**Abstract.** Erdős problem 7 asks whether residue classes with pairwise distinct odd moduli greater than one can cover the integers. We prove that the exponents of 3, 5 and 7 in the least common multiple of the moduli cannot be 2, 1 and 1, respectively. When the exponent of 3 is two, we obtain lower bounds of 39, 17 and 14 on the number of distinct prime divisors according to the exponent of 5. The proofs combine conditional reweighting with finite computational certificates. The structural theorem uses 7,308 shapes and a uniform infinite-tail estimate. The quantitative results use finitely many primes and 44,622 configurations. In both arguments independent choices of residues enter separate maxima after reweighting, so the resulting finite certificates give valid upper bounds.

*Keywords.* Covering systems, Chinese remainder theorem, convex comparison, computer-assisted proof. MSC 2020 — 11B25, 11A07, 60E15, 11Y16.

## 1. Results and scope

Suppose a finite family of residue classes $a_i\bmod d_i$ covers every integer, with pairwise distinct odd moduli $d_i>1$. Write $Q=\operatorname{lcm}_i d_i$, $v_p=v_p(Q)$ for the exponent of $p$ and $\omega=\omega(Q)$ for the number of distinct prime divisors. The proofs use two finite computational certificates. The research supplement records the development of the constructions.

**Structural theorem C211.** The profile $(v_3,v_5,v_7)=(2,1,1)$ is impossible. No further restrictions on primes at least 11 or their exponents are imposed.

**Corollary.** If $315\mid Q$, then $27\mid Q$ or $25\mid Q$ or $49\mid Q$. Indeed, $315=3^2\cdot5\cdot7$ provides three lower bounds. Negating all three alternatives forces equality throughout, contradicting C211. No universal divisibility by 315 is assumed in C211.

**Quantitative theorems B22.** Assume $v_3=2$. Then the following implications hold.

| Theorem | Additional hypothesis | Conclusion |
|---|---|---|
| B39 | $v_5=1$ | $\omega\ge39$ |
| B17 | $v_5=2$ | $\omega\ge17$ |
| B14 | $5\mid Q$ | $\omega\ge14$ |

By Theorem 1.1 of Dai, Li, Li and Yi [DLLY], $45\mid Q$. Thus $v_3=2$ alone suffices in B14 if one invokes that external result. These statements leave the existence question open. For instance, C211 rules out every $315m$ with $m$ odd and coprime to 315, even for arbitrarily many prime factors. B39 also treats other exponents of 7.

**Related work.** Hough and Nielsen [7] and Balister et al. [8] provide background on controlling uncovered mass in stages. Balister et al. also showed that no odd squarefree distinct covering exists [15] and that $9\mid Q$ or $15\mid Q$ [8]; DLLY strengthened this to $45\mid Q$. Schroeder [9] gives a nine-prime bound without exponent restrictions. A prime-count constraint alone cannot distinguish periods with equal numbers of prime factors but different exponents. In particular, a number of the form $315m$ above can have any prescribed number of distinct primes from nine onwards. Divisibility by 45 also permits this profile. Our contributions are the profile exclusion and the separate conditional bounds; they are proved without any of the following preprints, which we have not verified. Eriksson [12, Thm 1.4; 11, Thm A] states that either $315\mid Q$ or $3^3\cdot5^2\cdot11\cdot13\cdot17\cdot19\mid Q$, Gokalp [10] that $315$, $2025$ or $16875$ divides $Q$, Shin [13] that $7\mid Q$, and Stroud [14] that $315\mid Q$. Shin’s claim implies $315\mid Q$ in conjunction with DLLY’s theorem on 45. If any of the resulting divisibility alternatives holds, then $v_3=2$ forces $315\mid Q$, the rows with $7\nmid Q$ in §4.4 are empty, and C211 gives $27\mid Q$ or $25\mid Q$ or $49\mid Q$ for every odd distinct covering. Eriksson [11, Thm B] further states $v_3\ge3$ whenever the least modulus is at least 7; with the bound 9 on the least modulus [DLLY], our results would then concern only coverings with least modulus 3 or 5. In the formulations available to us we found no direct duplicate of C211 or of the stated B22 bounds. Full texts of several recent preprints and their certificates were not accessible, so indirect overlap cannot be ruled out. This compares necessary conditions without presupposing that any such cover exists. We make no claim of priority.

## 2. Probabilistic reduction

By the Chinese remainder theorem it suffices to cover the product of the prime-power coordinates of the period. The initial probability can be supported on any nonempty subset missed by the initial classes. If the subsequent losses have upper bounds summing to less than one, a cover is impossible. Write $[P]$ for the indicator of $P$ and $u_+=\max(u,0)$.

**One coordinate.** Over a previous state $x$ start with a uniform new coordinate. Write $\alpha=\alpha(x)\in[0,1]$ for the fraction in the union of the classes assigned to this stage. Choose $\delta=\delta(x)\in[0,1)$ and put $c=(1-\delta)^{-1}$. Use density $c(\alpha-\delta)_+/\alpha$ on the union and $\min(c,1/(1-\alpha))$ elsewhere, omitting empty parts even when $\alpha=1$. For $\alpha\le\delta$ all mass is outside the union. Otherwise total mass is $c(\alpha-\delta)+c(1-\alpha)=1$. Both factors are at most $c$. The previous marginal is unchanged. A residue class modulo $p^a$ in the new full coordinate has conditional probability at most $c p^{-a}$ for each available depth $a$.

The loss is $\mathbb E[c(x)(\alpha(x)-\delta(x))_+]$. Subsequent stages preserve it. The union bound gives the sum of losses as an upper bound on covered mass. This is the fibrewise argument of [DLLY, equation (2) and Lemma 2.1]. Their Lemma 2.4 concerns the reference law on a new coordinate. The freedom to choose the initial law follows directly from coverage of every point.

**Technical lemma L\*.** Fix an external value $x$ and a finite product of coordinates $Y_i$ with arbitrary joint law. For each $i$ and depth $a=0,\ldots,E_i$ take a family of events in $Y_i$, using the whole space at zero. For every positive-probability history $Y_{<i}$ assume a common history-independent upper bound $u_{i,a}(x)$ on the conditional probabilities of these events, with $1=u_{i,0}\ge\cdots\ge u_{i,E_i}\ge0$. Conditionally on $x$ take independent $T_i$ supported on $0,\ldots,E_i$ with $\Pr(T_i\ge a)=u_{i,a}$. For any finite array of such events $C_{g,i}$ of depths $a_{g,i}$, nonnegative weights $w_g$ fixed given $x$, and nondecreasing convex $\Phi$, we have

$$
\mathbb E\Phi\left(\sum_g w_g\prod_i\mathbf{1}_{C_{g,i}}(Y_i)\right)
\le
\mathbb E\Phi\left(\sum_g w_g\prod_i\mathbf{1}_{T_i\ge a_{g,i}}\right).
$$

**Proof.** For a single coordinate order the indicators $I_j$ by decreasing upper bounds $u_j$. Put $s_j=\sum_{k\le j}b_k$, $b_k\ge0$, $s_0=0$. By convexity the increment when adding $b_j I_j$ is at most $I_j[\Phi(s_j)-\Phi(s_{j-1})]$. Telescoping and monotonicity give the upper bound $\Phi(0)+\sum_j u_j[\Phi(s_j)-\Phi(s_{j-1})]$. This is precisely the expectation for nested indicators $\mathbf{1}_{U<u_j}$ sharing one uniform $U$. Since the tails are nonincreasing, a single $T_i$ represents them.

Work backwards from the last coordinate. Condition on earlier real values and the already introduced independent later model values. All remaining factors give fixed nonnegative weights. The one-coordinate step applies because the bounds hold uniformly over earlier histories. Finite summation completes the induction. Average over the original law of $x$. Larger tails are permissible for increasing functions of the depths by coupling with common uniforms.

The first step uses [DLLY, Lemma 2.5] and classical comonotone comparison [Lorentz, Tchen, Meilijson–Nádas, Dhaene et al.]. The second follows the proof of [DLLY, Theorem 2.6]. The adaptation allows arbitrary nonincreasing tails and event families under uniform conditional bounds. The multivariate Lemma 3.1 of DLLY has a different scope. No separate priority is claimed for L\*.

## 3. Proof of C211

### 3.1. Five nodes and local rectangles

Assume the forbidden profile. Write $Q=315Q'$ with $(315,Q')=1$. Treat classes with modulus dividing 315 on coordinates $9,5,7$. With $c_3,c_9$ the indicators that these moduli occur, the number of deleted nodes modulo 9 is

$$n_3=3c_3+c_9-c_3c_9[\ a_9\equiv a_3\bmod3\ ].$$

The last term is zero if either class is missing. Possible values are $0,1,3,4$. One branch modulo 3 survives intact and another retains at least two points. Keep five nodes labelled $B_x=(0,0,0,1,1)_x$, $0\le x<5$. This embeds the support in every lower layer.

For $\ell=5,7$ delete a common line in each node corresponding to modulus $\ell$, choosing arbitrarily if absent. For $3\ell$ delete its line in the specified branch. If it hits no live line, choose any available common line in one branch. Treat $9\ell$ similarly at one node. Within a branch the available lines agree until the $9\ell$ operation. The dimensions are

$$R_x=4-[B_x=b_{15}]-[x=x_{45}],\qquad C_x=6-[B_x=b_{21}]-[x=x_{63}].$$

Delete all surviving hits of 35, 105 and 315. Assign arbitrary branch and node addresses for inactive hits. At most $K_x=1+[B_x=b_{105}]+[x=x_{315}]$ distinct cells are hit. Complete the deletions locally to $K_x$, possible since $R_xC_x\ge8$ and $K_x\le3$. The resulting nonempty set $A$ is contained in the actual remainder. The extra deletions need no simultaneous global realisation.

### 3.2. Exhaustion

Three branch–node pairs give $10^3$ addresses. Under $S_3\times S_2$ the fixed-node counts $5,3,3,1,2,0$ have multiplicities $1,1,3,3,2,2$. Burnside's lemma gives $8(125+27+81+3+16)/12=168$ orbits. Canonical labels follow first appearance within each branch. For each local rectangle enumerate hole subsets in row-major order. Minimise the sorted list of column bit masks over row permutations. This signature is complete since matching lists give a bijection of columns, including empty ones. For all 27 dimension–hole triples tabulate the counts, multiply the five local counts for each representative and sum over orbits. This gives 7,308 keys. Local relabelling is justified below.

### 3.3. The finite functional

Fix the shape and a probability $w$ on $A$ before choosing any large-modulus residues. At each prime $p\ge11$ apply §2 with $\theta_p=\delta$, $c_p=(1-\theta_p)^{-1}$. For $d=etp^a$, $e\mid315$, $a\ge1$, and $t$ composed of previous large primes, the contribution to $\alpha$ is bounded by $p^{-a}$ times the hit indicators modulo $e,t$. Apply L\* given a cell $z$ to previous large coordinates $q<p$ with tails $c_q q^{-h}$ for $h\ge1$. This model law is common to all $z$. Insert missing primes and exponents with zero summands.

For fixed model values there are $M=\prod_{11\le q<p}(1+T_q)$ available values of $t$, with the product over primes. Let $X_{t,a}(z)$ count hits over $e\mid315$, including 1. Distinctness gives $X\le12$. With $r=M/((p-1)\theta_p)$ and $h_r(m)=(rm-1)_+$ apply Jensen's inequality using $\lambda_{t,a}=(p-1)p^{-a}/M$. The weights sum to one after zero padding. Hence

$$c_p\left(\sum_{t,a} p^{-a}X_{t,a}-\theta_p\right)_+
\le c_p\theta_p\sum_{t,a}\lambda_{t,a}h_r(X_{t,a}).$$

Each pair admits its own placement. Within one pair group the divisors into triples $i,3i,9i$ for $i=1,5,7,35$. Each has multiplicity bounded by $1+[B_x=b_i]+[x=x_i]$ after completing missing addresses. The branch and node are independent choices. Denote the four multiplicities at a node by $a,b,c,d$. Allow rows, columns and points to be chosen locally and independently between nodes. This enlarges the feasible set. Each type can be concentrated at one location. Indeed choose a row uniformly from its list with repetitions and give it multiplicity $b$. Choose a column and a point similarly. The expected count in each cell is preserved for the completed list. Convexity bounds the weighted sum of $h$ by the largest such concentrated value.

For fixed lines the four regions have values $u_i=a,a+b,a+c,a+b+c$. Let $S_i$ be their masses and $W_i$ the largest cell weight in each, zero for an empty region. Optimising the free point gives

$$\sum_i S_i h(u_i)+\max_i W_i\big[h(u_i+d)-h(u_i)\big].$$

Maximise over local lines, sum over nodes and maximise over $10^4$ address tuples. Call this $T_w(h)$. Row and column permutations preserve the choices. Restoring zero-weight cells or lines does not increase the maximum since any inactive choice can be moved to an existing address without decreasing the value. In particular, a witness may put zero weight on some cells of its shape. Stage loss is at most $\mathbb E[c_p\theta_p T_w(h_r)]$. The maxima are taken separately for each stage and model state.

### 3.4. Dynamic programming and the infinite tail

As a maximum of nonnegative weighted sums, $T_w(h_r)$ is convex and nondecreasing in $r$. Up to $P_0=2\,500\,000$ track the distribution on $M\le28000$ starting at one. Before each transition interpolate from above on the grid $j/600$ for $r<1$. For $48r\le1$ the contribution vanishes. For $r\ge1$ use $h_r(m)\le h_1(m)+(r-1)m$. With $s=p-1$, depth probabilities are $1-c_p/p$ at zero and $c_ps/p^{a+1}$ at $a\ge1$. Summing the tails gives

$$\mathbb E(1+T)=1+c_p/s,\qquad\mathbb E(1+T)^2=1+c_p(3p-1)/s^2.$$

Here we use $\mathbb E T=\sum_{a\ge1}\Pr(T\ge a)$ and $\mathbb E T^2=\sum_{a\ge1}(2a-1)\Pr(T\ge a)$.

For $0\le a\le11$ send $M$ to $M(1+a)$. Move the first moment of any overflow into a reserve $O$. For $T\ge12$ add state mass times $M c_p p^{-12}(13+1/s)$ by the geometric excess law. First multiply the old reserve by $1+c_p/s$. For current loss the old reserve contributes coefficient $c_p O/s$ to $T_w(m)$. Track the full second moment separately.

Beyond $P_0$ take $\theta=7/25$, $c=25/18$. By $(u-\theta)_+\le u^2/(4\theta)$ the coefficient of $T_w(m^2)$ is bounded by the sum of $C\mathbb E M_p^2/(p-1)^2$ with $C=625/504$, where $M_p$ is the product before $p$. Sum directly through $P=5\,999\,993$, updating the moment after each term. Put $L=\log P$, $K=3c/(1-3/P)$, $\beta=K/L<1$. For $q>P$ the log moment increases by at most $K/q$, by the moment formula and $\log(1+x)\le x$. By [Rosser–Schoenfeld, Theorem 5, (3.17)–(3.18)]

$$\sum_{P<q<p}q^{-1}\le\log(\log p/L)+1/L^2\le\log(p/P)/L+1.5/L^2.$$

Thus the moment before $p$ divided by that after $P$ is at most $\exp(1.5K/L^2)(p/P)^\beta$. Replace primes by all integers, bound $p/(p-1)$ by $P/(P-2)$ and integrate the decreasing function $x^{\beta-2}$ from $P$ to infinity. The remaining multiplier of the moment after $P$ is at most

$$H=\frac{C\exp(1.5K/L^2)}{P(1-\beta)}\left(\frac{P}{P-2}\right)^2.$$

Writing $B_p$ for the stage union and collecting linear, quadratic and hinge coefficients gives the necessary inequality
$$1\le\sum_p\mu(B_p)\le V^+=lT_w(m)+qT_w(m^2)+\sum_{j=12}^{600}g_jT_w(h_{j/600}).$$

### 3.5. Rigorous arithmetic

Schedule 24 uses 0.24 at 11, 0.25 at 13, then 0.27 through 29, 0.30 through 97, 0.32 through 9973 and 0.28 thereafter. Schedule 25 uses 0.30 at 11, then $0.26+0.06\log(p/11)/\log(97/11)$ through 97, 0.345 through 45,000 and 0.28 thereafter. Use the first for 7,302 keys and the second for the six remaining keys. Both measure and schedule may depend on shape before large residues are assigned.

For $y\in[1,2]$ after extracting powers of two set $z=(y-1)/(y+1)$. The logarithm series $2\sum_{i=1,3,\ldots,61} z^i/i$ has remainder between zero and $2z^{63}/(63(1-z^2))$. For $0<u<1$ the exponential remainder after degree 14 is at most $u^{15}/(15!(1-u))$. Rational bounds in `constants.py` give $H\le289281295216031/10^{21}$. In `dp.cpp` IEEE 754 arithmetic rounds upwards. For $D=10^9$, $a\le D\theta\le b$, upper bounds for $c,c\theta$, the zero probability and $r$ are respectively $D/(D-b)$, $b/(D-b)$, $1-D/((D-a)p)$ and $DM/(a(p-1))$. Round the negative term upwards. Compute grid index and remainder as integers and the two chord weights separately. Monotonicity applies to the interpolated functional, not to individual bins. The code checks that every converted integer is exactly representable (§5).

The upward-rounded table computed above is a certified majorant. For compatibility with two tables computed earlier in the project we use the coefficientwise maximum of all three, rounded up at scale $10^{15}$; this only increases each coefficient. Replace weights by $\lfloor10^{12}w_z\rfloor$ and normalise by their sum $N$, defining a new admissible probability. With step $s=20,5,1$ and $j=i+k$, $s\mid i$, $0\le k<s$, use the chord between $i$ and $i+s$ with weights $(s-k)/s,k/s$. The second value is unnecessary at $k=0$. At the first two resolutions accept ratios below 0.9999, refining otherwise. The denominator is $600Ns10^{15}$.

**Integer range.** At scale 600 the bounds for $m^2,m,h$ are 86,400, 7,200 and 6,600. Both tables satisfy $q'<10^{12}$, $l'<15\cdot10^{12}$, $\sum g'_j<58\cdot10^{15}$ for the scaled coefficients. For $N\le10^{12}+1$ the numerator including the comparison factor satisfies

$$10^4\cdot20N(86400\cdot10^{12}+7200\cdot15\cdot10^{12}+6600\cdot58\cdot10^{15})<7.66\cdot10^{37}<2^{127}.$$

Local sums are at most $86400N<2^{63}$. See `C211/bounds.py`. All 7,308 integer comparisons are strict. The largest ratio, at record 861, is

$$\frac{599999042794173341278162813591}{599999999973600000000000000000}<0.999998404701.$$

This contradicts the necessary inequality for a cover and proves C211.

## 4. Proof of the quantitative theorems

### 4.1. Small primes

Assume $v_3=2$ and $v_5\ge1$. From §3.1 take only the support $S$ of type $[3,2]$ modulo 9 with law $p_x$. The full remainder has type $[3,2],[3,3],[3,3,2]$ or $[3,3,3]$. For $\ell=5$ and, if present, $\ell=7$ put

$$d_\ell(x)=\ell-[\ell\ \text{occurs}]-[B_x=b_{3\ell}]-[x=y_{9\ell}],\qquad r_\ell(x)=1/d_\ell(x).$$

Occurrence means that the modulus itself is present. Missing or external addresses contribute zero. Remove the union of hits from $\ell,3\ell,9\ell$ and distribute mass uniformly over surviving digits. There are **at least** $d_\ell(x)$ because hits may coincide. Each surviving digit has probability at most $r_\ell(x)$. This is the fibrewise step with threshold equal to the actual deleted fraction.

At depth $a\ge2$ the modulus $\ell^a$ removes at most one digit per prefix. Renormalise the surviving digits first. Then charge $3\ell^a,9\ell^a$, and at 7 also $3^e5^b7^a$ for $e=0,1,2$, $b\ge1$, including mixed terms at $a=1$. This second pass with $\delta=0$ on an existing digit keeps the current law and uses a union bound under that law. Each depth-$a$ residue has probability at most $r_\ell(x)(\ell-1)^{1-a}$ uniformly in the earlier prime coordinates, including the 5-coordinate at 7. When 7 is absent take $T_7=0$, $r_7=0$ and $(1+T_7)^2=1$.

For a vector $z$ put $J(z)=\max_A\sum_{B_x=A}z_x+\max_x z_x$ and $J^+(z)=J(z)+\sum_x z_x$. Define $H_\ell=\sum_{a=1}^{v_\ell}(\ell-1)^{1-a}$ and $H'_\ell=\sum_{a=2}^{v_\ell}(\ell-1)^{1-a}$, with empty sums zero. Using componentwise products, the total loss is bounded by

$$L_5+L_7+L_{57}=J(pr_5)H'_5+J(pr_7)H'_7+J^+(pr_5r_7)H_5H_7.$$

Indeed, factors 3 and 9 select a branch and a node, respectively. With neither factor the mixed term sums over all nodes. Iterated conditioning gives the product bound for mixed classes. Use the actual depths $v_5=1,2$ in B39 and B17. Extend sums and model depths for 5 to infinity in B14. When $7\mid Q$ extend depths for 7 in all three cases. These extensions are increasing limits of nonnegative sums.

### 4.2. Large primes and separate maxima

Suppose the bound $k$ fails. There are at most $m=k-3-[7\mid Q]$ primes at least 11. Assign the witness threshold $\theta_s$ to position $s$ with loss function $\Phi_s(z)=(z-\theta_s)_+/(1-\theta_s)$. Apply L\* given $x$, with the tails from §4.1 for 5 and 7 and $1/((1-\theta_j)q_j^a)$ at positive depth for preceding large primes $q_j$. Write $M_s=\prod_{j<s}(1+T_j)$ over these primes. Use the first $m$ primes starting at 11 to dominate any actual sequence. At each position the actual prime is at least as large, so under common uniforms replacement only increases the model depths and $1/(q_s-1)$. Missing stages add nonnegative loss. Make this comparison before truncating.

Put $T_5=b,T_7=c$, $N=(1+b)(1+c)$. Each available vector of exponents of preceding primes and each power $a\ge1$ of the current prime allow at most three moduli according to their 3-parts. Their multiplicity is bounded by

$$m_{A,y}(x)=1+[B_x=A]+[x=y].$$

Keep the full multiplicity even when moduli 3 and 9 are absent, since for instance 33 and 99 may occur. There are $NM_s$ exponent vectors after zero padding. Give each vector Jensen weight $(q_s-1)q_s^{-a}/(NM_s)$ at power $a$. If truncation leaves total weight below one, put the remaining weight at zero since $\Phi_s(0)=0$. Allow a separate $(A,y)$ for every vector and power. After averaging over $x$ with weights $z_x=p_x\Pr(T_5=b\mid x)\Pr(T_7=c\mid x)$ each weighted average is bounded by

$$\max_{A,y}\sum_x z_x\,\Phi_s\left(\frac{NM_s}{q_s-1}m_{A,y}(x)\right).$$

Take this maximum separately for every $(s,b,c,M_s)$. Equal values of the product $N$ do not justify coupling different pairs of depths. Splitting nonnegative contributions and summing their maxima gives an upper bound.

### 4.3. Certificate formula

For integers $1\le X\le144$ and $g(X)=\Phi_s(XM_s/(q_s-1))$ we have

$$g(X)=Xg(1)+\sum_{t=1}^{143}(X-t)_+\big(g(t+1)-2g(t)+g(t-1)\big).$$

Both sides agree at 0 and 1 and have identical second differences. All coefficients are nonnegative. Average over retained states $M_s$ and sum over stages to obtain $G_0,\ldots,G_{143}$, with $G_0$ the linear coefficient. Start at 1 as in §3.4. Move states $M>16000$ and transitions with $T_j\ge10$ to a first-moment reserve. In the latter case the conditional mean of $1+T_j$ is $11+1/(q_j-1)$ and the implementation safely uses $12+1/(q_j-1)$. At each stage add the previous reserve divided by $(1-\theta_s)(q_s-1)$ to $G_0$, since $\Phi_s(z)\le z/(1-\theta_s)$ for $z\ge0$. Use the transition law and both moments of §3.4 with the current threshold.

For $b\le7$, $c\le5$ we have $X=Nm_{A,y}(x)\le144$, and the contribution of these depths is at most

$$\sum_{b\le7,\;c\le5}\ \sum_{t=0}^{143}G_t\max_{A,y}\sum_x z_x\big(Nm_{A,y}(x)-t\big)_+.$$

Indeed the maximum of the sum of hinges is bounded by the sum of their maxima. For a given hinge the expression being maximised no longer depends on $s,M_s$, allowing coefficients to be added.

For the remainder put $Z=\sum_s\mathbb E M_s^2/[4\theta_s(1-\theta_s)(q_s-1)^2]$. By the quadratic bound in §3.4 add

$$Z\sum_D\max_{A,y}\sum_x p_x\,\mathbb E[N^2\mathbf{1}_D\mid x]\,m_{A,y}(x)^2.$$

Use four groups $D$ given by $b\ge8$ with either $c=0$ or $c\ge1$, and $c\ge6$ with either $b=0$ or $b\ge1$. Double counting the intersection is safe. Within a group the vectors $z$ are proportional to a fixed vector across $x$ because all positive depths share a factor $r_\ell(x)$, whereas zero has probability $1-r_\ell(x)$. Thus a common maximiser within each group is valid. For an extended depth conditional on $T\ge k$, where $k=8$ for the prime 5 and $k=6$ for the prime 7, write $1+T=k+1+G$, where $\Pr(G\ge j)=u^j$, $u=1/(\ell-1)$. Summing the geometric series gives $\mathbb E(A+G)^2=A^2+2Au/(1-u)+u(1+u)/(1-u)^2$. Finite depths below the cutoff contribute zero. Together with §4.1 this defines the majorant $B$.

### 4.4. Exhaustive check

For each shape with $n$ nodes in $r$ branches there are $2(r+1)(n+1)$ choices for presence of the pure modulus, the branch and the node, including empty addresses. Square the count when 7 is present. The sums over four shapes are 230 and 14,644. Only when looking up the witness law is an empty or external address replaced by 0. Its indicator remains zero in $d_\ell$. Nodes outside $S$ have zero weights, so inputs agreeing on the indicators on $S$ can reuse an evaluation. In maximising $m_{A,y}$ any outside address is dominated by an internal choice. The 44,622 cases across six specifications reduce to 3,996 distinct inputs.

The JSON key consists of the series and the addresses b15, x45, b21, x63. Divide `p_num` by 10,000 for the law and `th_vec` by 1,000 for the thresholds. The code 99 denotes extension to infinite depth. Thresholds are constant across keys of each series. The coefficients and comparisons in `independent.py` use rational arithmetic.

| Bound | Positions if $7\mid Q$ | Upper bound | Positions if $7\nmid Q$ | Upper bound |
|---|---:|---:|---:|---:|
| 39 | 35 | 0.996358859377659 | 36 | 0.374831817783799 |
| 17 | 13 | 0.997925875547454 | 14 | 0.415847000381806 |
| 14 | 10 | 0.992218358169539 | 11 | 0.434933679851374 |

Each displayed value is rounded upwards and strictly below 1. This contradicts coverage and proves all three quantitative theorems.

## 5. Reproducibility and provenance

The code and witnesses form part of the proofs. For C211 use the extracts in `originals/200_core.zip`, the files in `C211/fresh` and the checks in `bounds.py` and `flat.cpp`. The measures were built from 576,054 weights. On identical integer inputs direct address enumeration confirmed every numerator and denominator of the subset algorithm. Geometry preparation and dynamic programming were shared. The proofs have not been formalised in a proof assistant.

For B22 the file `B22/author/logs/stage23_witnesses_17g.json` has 530 entries. Of these, 330 concern the stated bounds and 200 are historical controls. Five code files and four outputs in B28 were copied byte for byte from the first Claude audit. The Stage 28 coordination run reused identical inputs on the support. The original verifier preselects maxima using floating point. The additional implementation `B22/independent.py` computes all required maxima using integers and builds the dynamic program by common denominators and affine grid increments. All 870 rational coefficients and 44,622 fractional values agreed. These implementations share hypotheses and input data.

See the repository README and `reproduce.sh`. The supplement documents the history of the proofs. F-005 preserves the Stage 28 certificates unchanged. A final external review by Claude reproduced the entire pipeline in a clean directory, including the C211 tables and B22 certificates, byte for byte. The author organised the research and verification. AI contributions to derivation, criticism, code and drafting are detailed in the supplement. The author retains responsibility for the text and any decision to release it.



**AI use and responsibility.** Ruslan Nazarov designed the research programme and its Papanda Mathematical Discovery protocol, assigned tasks, organised local computation and independent review, and determined when to conclude the present study. AI systems assisted with mathematical derivation, counterexamples, code, verification, literature comparison and writing. The Stage 0 instructions assign branches A–C to Gemini; continuing sessions generally lack reliable model-version metadata. Astra refers to GPT-6.3 Astra in ChatGPT, used for strategy, the external C211 audit and manuscript preparation, as identified by the author. Claude Opus 5.5 conducted the final review; earlier GPT and Claude audits identified the failures of the old proofs. The English research supplement gives evidence and limits of attribution across A–F. Shared inputs and reuse of code limit audit independence. No execution trace establishes automatic selection of proof transitions by a mathematical parser; the skill and graph instructions were applied in text. No comparative efficacy experiment was conducted. The human author retains responsibility for the manuscript.

**Data and code availability; ongoing research.** This article records the completed Stage 28 mathematical results. The accompanying F-005 package contains the exact version of the proofs, code, witnesses and manifest. Further research is planned in the existing [Papanda Research repository](https://github.com/Ruslan-Nazarov/papanda-research). It will distinguish established results, candidates and conjectures, audits, counterexamples, withdrawn proofs and methodological developments. Those updates do not modify this article’s archived evidence. The version-specific release, commit or DOI should identify the frozen publication package when deposited; none has been assigned to this version at preparation time.

## References

1. Dai X., Li H., Li J., Yi S. *On the moduli of distinct covering systems*. Preprint, [arXiv 2611.15110](https://arxiv.org/abs/2611.15110), 2026.
2. Rosser J. B., Schoenfeld L. *Approximate formulas for some functions of prime numbers*. Illinois J. Math. 6 (1962), 64–94. [DOI](https://doi.org/10.1215/ijm/1255631807).
3. Lorentz G. G. *An inequality for rearrangements*. Amer. Math. Monthly 60 (1953), 176–179. [DOI](https://doi.org/10.2307/2307574).
4. Tchen A. H. *Inequalities for distributions with given marginals*. Ann. Probab. 8 (1980), 814–827. [DOI](https://doi.org/10.1214/aop/1176994668).
5. Meilijson I., Nádas A. *Convex majorization with an application to the length of critical paths*. J. Appl. Probab. 16 (1979), 671–677. [DOI](https://doi.org/10.1017/S002190020010782X).
6. Dhaene J., Denuit M., Goovaerts M. J., Kaas R., Vyncke D. *The concept of comonotonicity in actuarial science and finance — theory*. Insurance Math. Econom. 31 (2002), 3–33. [DOI](https://doi.org/10.1016/S0167-6687(02)00134-8).

7. Hough B., Nielsen P. P. *Covering systems with restricted divisibility*. Duke Math. J. 168 (2019), 3261–3295. [DOI](https://doi.org/10.1215/00127094-2019-0058).
8. Balister P., Bollobás B., Morris R., Sahasrabudhe J., Tiba M. *On the Erdős covering problem: the density of the uncovered set*. Invent. Math. 228 (2022), 377–414. [DOI](https://doi.org/10.1007/s00222-021-01087-5).
9. Schroeder M. *Nine Prime Divisors in Odd Distinct Covering Systems*. [Zenodo](https://doi.org/10.5281/zenodo.22759614), 2026.
10. Gokalp A. *Odd covering systems: a kernel-checked lower bound $10^8$ for the lcm of the moduli, and constraints in the distortion framework*. Version 3, [Zenodo](https://doi.org/10.5281/zenodo.24899843), 2026.
11. Eriksson L. *Prime and Prime-Power Divisibility Dichotomies and Minimum-Modulus Stratification for Erdős Problem #7 via p-Adic Branch Averaging and Exact-Z Certificates*. [AIRR](https://airr.science/papers/ARR-2026-10G9T07DNK8VT94F/versions/v1/), 2026.
12. Eriksson L. *Universal q-Adic Tower Elimination and Sharp Divisibility Obstructions for Odd Distinct Covering Systems*. [AIRR](https://airr.science/papers/ARR-2026-392V98PPV884X8SR/versions/v1/), 2026.
13. Shin L. *Every distinct odd covering system has a modulus divisible by 7*. Working preprint, [GitHub](https://github.com/La5u/odd-covering-systems), 2026.
14. Stroud M. *Divisibility by 315 in distinct odd covering systems*. Unrefereed preprint, [GitHub](https://github.com/Stroudmj00/odd-coverings-315), 2026.
15. Balister P., Bollobás B., Morris R., Sahasrabudhe J., Tiba M. *The Erdős–Selfridge problem with square-free moduli*. Algebra Number Theory 15 (3), 609–626 (2021). [DOI](https://doi.org/10.2140/ant.2021.15.609).
