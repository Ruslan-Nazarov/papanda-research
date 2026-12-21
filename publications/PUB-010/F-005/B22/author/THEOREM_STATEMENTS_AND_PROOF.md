# `B22-FJ (39, 17, 14)` — Exact Statements, Reduction Chain, and Proof

## 1. Exact Theorem Statements (Candidate Status)
Let $\mathcal{S} = \{a_i \pmod{d_i}\}_{i=1}^k$ be a finite distinct odd covering system of $\mathbb{Z}$ ($d_i > 1$ odd, $Q = \operatorname{lcm}(d_i)$, $\omega(Q)$ distinct prime divisors). Suppose **$v_3(Q) = 2$** and **$n_3 := 3c_3 + c_9 \le 4$**, where $c_3$ is the number of mod-3 congruences and $c_9$ is the number of mod-9 congruences in $\mathcal{S}$. Then under the `B22-FJ` distortion model:
1. **`B22-FJ-21-39`**: If $v_5(Q) = 1$, then $\omega(Q) \ge 39$.
2. **`B22-FJ-22-17`**: If $v_5(Q) = 2$, then $\omega(Q) \ge 17$.
3. **`B22-FJ-2INF-14`**: If $5 \mid Q$ (all $v_5(Q) \ge 1$), then $\omega(Q) \ge 14$.

**Why `∃ p ∈ Δ_{M-1}` is sound (probabilistic method / first-moment refutation)**:
If $\mathcal{S}$ covers $\mathbb{Z}$, then every uncovered residue class $x \in U$ ($|U| = M$) at the base mod-9 layer must be covered with conditional density $\ge 1$ by moduli having at least one prime divisor $\ge 5$. Hence for **every** probability distribution $p \in \Delta_{M-1}$ on $U$, $\mathbb{E}_{x\sim p}[\text{cov}(x)] \ge 1$. Exhibiting **one** valid $p \in \Delta_{M-1}$ (here `p_num/10000` for $n_3 = 4$ and `p = uniform` for $n_3 \le 3$) for which our upper bound is $< 1$ refutes the existence of such a covering system with fewer primes.

## 2. Exact `n_3` Scope & Mod-9 Geometry
- There are 3 mod-3 branches, each containing 3 classes mod 9. Every valid partition for $3c_3 + c_9 \le 4$ has $3 - c_3$ branches, each of size in $\{0, 1, 2, 3\}$ (no `4+3` split exists in $\mathbb{Z}/9\mathbb{Z}$; verified in `code/stage26_vacuity_and_sanity.py`, all 12 partitions).
- For $n_3 \le 3$, all 8 partitions (`(0,0)[3,3,3]`, `(0,1)[3,3,2]`, `(0,2)[3,3,1]`, `(0,2)[3,2,2]`, `(0,3)[3,3,0]`, `(0,3)[3,2,1]`, `(0,3)[2,2,2]`, `(1,0)[3,3]`) are verified in `Decimal(40)` across all branch-distinct `(b15, x45, b21, x63)` placements (`1,554/1,554 PASS`, `max_Dec40 <= 0.76876087`).
- For $n_3 = 4$: `(1,1)` ($M=5$, branches `[3,2]`, $\max m_3 = 3$) is verified across all `100` raw configs (`7|Q`) and `10` raw configs (`7∤Q`) in `logs/stage23_witnesses_17g.json` (`530/530`, `0` soundness fails). `(0,4)` has $M=5$ and $\max m_3 = 2$, strictly dominated by `(1,1)`.
- **Explicit exclusion**: **`n_3 >= 5` ($M \le 4$)** is **not** covered by this proof.

## 3. Higher Powers of 5 and 7 (Exact Identities)
For each class $x$ in branch $\text{br}[x]$, let $d_5(x) = 4 - \mathbf{1}[\text{br}[x]=b_{15}] - \mathbf{1}[x=x_{45}]$, $r_5(x) = 1/d_5(x)$.
- $v_5 = 1$: $p_5(x,0)=1-r_5$, $p_5(x,1)=r_5$, $\mathbb{E}[M_5^2] = 1 + 3r_5$, $s_{5,\text{all}}=1$, $s_{5,b\ge 2}=0$.
- $v_5 = 2$: $p_5(x,0)=1-r_5$, $p_5(x,1)=\frac{3}{4}r_5$, $p_5(x,2)=\frac{1}{4}r_5$, $\mathbb{E}[M_5^2] = 1 + \frac{17}{4}r_5$, $s_{5,\text{all}}=\frac{5}{4}$, $s_{5,b\ge 2}=\frac{1}{4}$.
- $v_5 \ge 1$ (unbounded, truncated at $K_5 = 7$): $u_b = 1/(d_5 \cdot 4^{b-1})$, $\mathbb{E}[M_5^2] = 1 + \frac{44}{9}r_5$, $s_{5,\text{all}}=\frac{4}{3}$, $s_{5,b\ge 2}=\frac{1}{3}$.
- $7\nmid Q$ ($v_7 = 0$): $r_7 = 0$, $p_7(x,0) = 1$, $\mathbb{E}[M_7^2] = 1$, $\omega_{\text{lb}} = m + 3$.
- $7\mid Q$ ($v_7 \ge 1$, truncated at $K_7 = 5$): $d_7(x) = 6 - \mathbf{1}[\text{br}[x]=b_{21}] - \mathbf{1}[x=x_{63}]$, $r_7(x)=1/d_7(x)$, $u_c = 1/(d_7 \cdot 6^{c-1})$, $\mathbb{E}[M_7^2] = 1 + \frac{102}{25}r_7$, $s_{7,\text{all}}=\frac{6}{5}$, $s_{7,c\ge 2}=\frac{1}{5}$, $\omega_{\text{lb}} = m + 4$.
All identities are independently checked in exact `Fraction` (`logs/stage26_vacuity_and_sanity.log`).

## 4. Full Reduction Chain: Family Separation, Jensen, FOSD, DP Operator, Tail Bounds
1. **G1/G3-free family separation (`cond_mix`)**: Higher-order $(b\ge 2)$, $(c\ge 2)$, and $(b\ge 1, c\ge 1)$ cross terms are bounded by independent branch/class maxima without sharing `(15,45)` or `(21,63)` placements.
2. **DP operator $\mathcal{T}_s$ (`CAP=16000, MAX_A=10, MAX_X0=144`)**: For primes $p_0 < \dots < p_{m-1}$ starting at $11$ and $0 < \theta_s \le 0.50$, $\omega_s = 1 - \theta_s$, the upper survival sequence $u_a = \min(u_{a-1}, 1/(\omega_s p_s^a))$ yields **stepwise FOSD dominance** over the true BBMST factor $M_{p_s}$ (under DLLY Lemma 2.1).
3. **Convex kink decomposition & Jensen**: Applying $\phi_s(z) = (z - \theta_s)_+/\omega_s$ yields exact `L1` at $t=0$, second-difference kink weights `D2[t]` for $1 \le t \le 143$, and linear overflow tail `lin = (tex/(p-1))/om_s`.
4. **Tail bounds**:
   - Quadratic remainder: $(z - \theta)_+/\bar\theta \le z^2/(4\theta\bar\theta)$ (equivalent to $(z - 2\theta)^2 \ge 0$).
   - Geometric tail square (`geo_sq`): $\mathbb{E}[(A+G)^2] = A^2 + \frac{2Ar}{\bar r} + \frac{r(1+r)}{\bar r^2}$ for $G \sim \mathrm{Geom}_0(r)$, verified against 80-term exact `Fraction` sums (`err <= 5.461e-45`).

## 5. Vacuity & Logical Consequences
- **Non-vacuity**: All hypotheses (`v3=2`, `n3<=4`, `v5=1`/`2`/`>=1`, `7|Q`/`7∤Q`, `0 < theta_s <= 0.50`) admit concrete finite odd configurations; the lower bounds `39`, `17`, `14` are finite and non-trivial (strictly above `{3,5,7}` = 3 primes).
- **Logical consequences**: Within `{v3=2, n3<=4}`, an odd covering system with $5\mid Q$ cannot have $\le 13$ distinct prime factors; with $25\parallel Q$ cannot have $\le 16$; with $5\parallel Q$ cannot have $\le 38$. These do **not** use `RS1962` and do **not** resolve $n_3 \ge 5$ or $v_3(Q) \ne 2$.
