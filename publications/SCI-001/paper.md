# The differential equation on the curve

Fix $A,C\in\mathbb C$ such that $p(v)=v^4+Cv^2+v+A$ is square-free. Let $X$ be the smooth projective curve with affine equation $W^2=p(v)$, and let $P_\pm$ be the points at infinity distinguished by $W/v^2\to\pm1$. It has genus one. Set $$\eta=\frac{v\,\mathrm dv}{W},\qquad \eta(V)=1.$$ Here $V$ is the rational vector field on $X$ dual to $\eta$; in particular $V(v)=W/v$ in the function field. The two simple poles of $\eta$ at $P_\pm$ have residues $\mp1$, respectively, as is seen in the coordinate $1/v$. Its zeros have total multiplicity two. Thus $V$ has simple zeros at $P_\pm$, and poles of total order two. These statements include $A=0$ if $p$ remains square-free.

Let $K=\mathbb C(x)$, with derivation $\partial_x$, and extend it to $K(X)$ as $$\delta=\partial_x+V.$$ A rational Riccati reduction is a function $R\in K(X)\setminus K$ satisfying $$\delta R=r_2(x)R^2+r_1(x)R+r_0(x),\qquad r_i(x)\in K .$$ Its degree is $[K(X):K(R)]$, equivalently the degree of the morphism $R:X_K\to\mathbb P^1_K$. The definition allows $R$ to depend rationally on $x$. The independent variable has no physical interpretation here.

# The exact criterion

<div id="thm:criterion" class="theorem">

**Theorem 1**. *For an integer $m\ge1$, the following conditions are equivalent:*

1.  *There is a rational Riccati reduction of degree $m$.*

2.  *There is $H\in\mathbb C(X)^*$ such that $$\frac{\mathrm dH}{H}=m\eta,\qquad \operatorname{div}(H)=m(P_--P_+).$$*

3.  *The integral of $m\eta$ over every closed cycle in $X\setminus\{P_+,P_-\}$ belongs to $2\pi i\mathbb Z$.*

*If $\gamma_1,\gamma_2$ lift an integral homology basis of $X$ to the punctured curve, put $$J_j=\frac{1}{2\pi i}\int_{\gamma_j}\eta .$$ A reduction exists precisely when both $J_j$ lie in $\mathbb Q$. In that case, its minimum degree is the least common multiple of their reduced denominators (with denominator one for an integer).*

</div>

<div class="proof">

*Proof.* We prove the nontrivial direction from a possibly $x$-dependent reduction $R$ to the logarithmic differential. Extend scalars for local computations to an algebraic closure of $K$, with its unique extension of $\partial_x$. The derivation on the target projective line is regular in a local target coordinate, including a coordinate at infinity: under $s=1/R$, the quadratic Riccati polynomial becomes $\delta s=-r_2-r_1s-r_0s^2$. At a moving finite point $a$ the coordinate $R-a$ likewise has a regular right-hand side.

*Step 1: Ramification at poles of $V$.* At a pole $Q$ of $V$ of order $s\ge1$, choose a constant local uniformizer $u$ at $Q$. Then $\operatorname{ord}_u(\delta u)=-s$. For a local target coordinate $t$ centered at $R(Q)$, write $$t=c_e(x)u^e+O(u^{e+1}),\qquad c_e\ne0,$$ where $e$ is the ramification index. Differentiating yields order $e-1-s$ in $u$: the leading coefficient from differentiating $u^e$ is nonzero, while derivatives of the coefficients have order at least $e$. The regular target equation $\delta t=G(t)$ implies this order is a nonnegative multiple of $e$. Since $e-1-s<e$, it must be zero. Hence $e=s+1$. The contribution $\sum(e-1)$ from the poles is exactly two.

*Step 2: Other ramification points are horizontal.* Let $Q$ be a ramification point at which $V$ is regular; $Q$ may be defined over an algebraic extension of $K$. In the completed local ring we can choose a uniformizer $u$ with $t=u^e$, $e>1$. The derivation is regular there, so $\delta u$ has nonnegative order. If its order were zero, $\delta t=e u^{e-1}\delta u$ would have order $e-1$, impossible for $G(u^e)$. Thus $\delta u$ vanishes at $Q$. This means that the ideal of the moving point is invariant under the derivation: the point is horizontal (an algebraic solution of the autonomous equation).

A nonconstant horizontal algebraic point would give a nonconstant morphism $f:B\to X$ from the smooth projective curve of a finite algebraic extension of $\mathbb C(x)$. By horizontality, $f^*\eta=\mathrm dx$ as rational differentials on $B$. Since $f$ is nonconstant, it is surjective. At a point above $P_+$, the residue of $f^*\eta$ is minus the local ramification index, whereas the residue of the exact meromorphic differential $\mathrm dx$ is zero. This contradiction excludes nonconstant horizontal points. The constant horizontal points are precisely the zeros of $V$, namely $P_\pm$.

*Step 3: Riemann–Hurwitz and descent to $\mathbb C(X)$.* For the degree-$m$ map from a genus-one curve to a genus-zero curve, the total ramification contribution is $2m$. By Steps 1 and 2, $$2m=2+(e_+-1)+(e_--1).$$ Since each $e_\pm\le m$, both are $m$. Their target values must be distinct, because a fibre has total degree $m$. Moreover, the values belong to $K$, since $P_\pm$ are defined over $\mathbb C$. Apply a Möbius transformation over $K$ sending $R(P_-)$ to zero and $R(P_+)$ to infinity. Such a transformation preserves the Riccati class, even when its coefficients depend on $x$, by the quotient rule. The transformed function $F$ has divisor $m(P_--P_+)$.

The space of functions with divisor at least $mP_--mP_+$ is $L(mP_+-mP_-)$, a Riemann–Roch space defined over $\mathbb C$. Base change to $K$ commutes with global sections. This space over $K$ is nonzero (it contains $F$) and one-dimensional (the divisor has degree zero). Therefore $F=a(x)H$, with $a\in K^*$ and $H\in\mathbb C(X)^*$ having the prescribed divisor. Rescaling preserves the Riccati equation. Consequently $$V(H)=b_2(x)H^2+b_1(x)H+b_0(x).$$ The functions $1,H,H^2$ are linearly independent over $\mathbb C$ and remain so over $K$. Since $V(H)$ is constant with respect to the coefficient variable $x$, differentiating this identity by $\partial_x$ shows that the $b_i$ belong to $\mathbb C$. At $P_+$, $H$ has a pole of order $m$ and $V$ has a simple zero, so $V(H)$ has pole order $m$; this excludes $b_2$. At $P_-$, $H$ and $V(H)$ vanish, so $b_0=0$. Hence $V(H)=b_1 H$, or $\mathrm dH/H=b_1\eta$. Taking residues at $P_+$ gives $b_1=m$. This proves (1)$\Rightarrow$(2), and (2)$\Rightarrow$(1) follows from $\delta H=mH$ and the divisor of $H$.

*Step 4: Periods.* For a nonzero rational function $H$, integration of $\mathrm dH/H$ along a closed curve avoiding its divisor yields an integral multiple of $2\pi i$. Conversely, under (3) the expression $$H(P)=\exp\left(m\int_{P_0}^P\eta\right)$$ is single-valued on the punctured curve for any fixed base point $P_0$ there. Near $P_\pm$ it is a nonvanishing holomorphic factor times a local parameter to the power $\mp m$. Thus it extends meromorphically to $X$, is rational on the projective algebraic curve, and has divisor $m(P_--P_+)$. This proves (2)$\Leftrightarrow$(3).

Two lifts of compact homology generators and a small loop about one pole generate the integral homology of the punctured curve. The normalized integral on the small loop is already an integer. Hence (3) reduces to $mJ_1,mJ_2\in\mathbb Z$. Changing the lifts only adds integers to the $J_j$, leaving the minimum denominator unchanged. The minimum-degree assertion follows. ◻

</div>

# Comparison with the Pell–Abel equation

The classical equation for our quartic is $$U^2-pB^2=1,\qquad U,B\in\mathbb C[v],\quad B\ne0 .$$ Bogatyrëv and Gendron characterize its solvability in terms of periods of the distinguished differential of the third kind, which has residues $\mp1$ at $P_\pm$ and purely imaginary periods. For genus one that differential is $(v+\lambda)\,\mathrm dv/W$ for a uniquely determined $\lambda\in\mathbb C$. In our equation the coefficient $\lambda$ is fixed to zero from the outset; it is not a normalization that can be chosen after the curve is specified.

<div id="cor:pell" class="corollary">

**Corollary 2**. *For a square-free quartic of the stated form, a Riccati reduction of degree $m$ exists if and only if there are polynomials $U,B$ with $\deg U=m$, $\deg B=m-2$ satisfying $$U^2-pB^2=1,\qquad U'=mvB .$$ Equivalently, a classical Pell–Abel solution of degree $m$ exists and the prescribed $\eta$ equals the distinguished differential. In that case the minimum Riccati degree equals the primitive Pell–Abel degree, or the torsion order of $[P_--P_+]$ in $\operatorname{Pic}^0(X)$.*

</div>

<div class="proof">

*Proof.* Write $\iota(v,W)=(v,-W)$. A function $H$ from Theorem <a href="#thm:criterion" data-reference-type="ref" data-reference="thm:criterion">1</a> is a unit on the smooth affine curve. The product $H\cdot(H\circ\iota)$ is a nonzero constant because the divisor is zero. Rescale $H$ to make that constant one. Its expression in the affine coordinate ring is $H=U+BW$ with $U,B\in\mathbb C[v]$. The pole orders at infinity give the stated degrees (in particular $m\ge2$), and multiplication by $U-BW$ gives the Pell–Abel identity. Since $U=(H+H^{-1})/2$, $$\mathrm dU=\frac{H-H^{-1}}{2}\frac{\mathrm dH}{H}=mvB\,\mathrm dv.$$ Conversely the Pell–Abel identity makes $H=U+BW$ a unit; differentiating $U=(H+H^{-1})/2$ gives $\mathrm dH/H=\mathrm dU/(BW)=m\eta$. Theorem <a href="#thm:criterion" data-reference-type="ref" data-reference="thm:criterion">1</a> applies. Any normalized logarithmic differential of a Pell–Abel solution has purely imaginary periods, so it must be the distinguished differential. If $\eta$ equals that differential, the classical criterion applies for exactly the same integers $m$ as our theorem. The primitive degree is also the least positive $m$ for which $m(P_--P_+)$ is principal, by the same unit construction. ◻

</div>

Thus the period criterion for logarithmicity and the Pell–Abel mechanism are not claimed as new. The point to assess is the ramification argument in Theorem <a href="#thm:criterion" data-reference-type="ref" data-reference="thm:criterion">1</a>: allowing $x$-dependent rational Riccati maps does not enlarge the set of possible degrees beyond that of the prescribed logarithmic differential. The logarithmic condition also identifies the equation as one of exponential type in the terminology of Noordman, van der Put and Top . Whether the Riccati reduction statement is already a consequence of known classification results remains to be clarified.

# An elementary example and further context

For $A=C=0$, the smooth curve $W^2=v^4+v$ admits $$U=2v^3+1,\qquad B=2v .$$ Indeed $U^2-(v^4+v)B^2=1$ and $U'=3vB$. Hence $H=2v^3+1+2vW$ satisfies $\mathrm dH/H=3\eta$. At the branch point $(v,W)=(0,0)$, the local order of $\eta$ is two, so Step 1 requires ramification index three of any reduction. Its minimum degree is exactly three.

The parent preprint also presents constrained period-map constructions for minimum degrees $1123$ and $6000$, and a sequence of parameter points with minimum degrees $1123+3j$ converging in the $(A,C)$ plane to the smooth degree-three example. These use analytic and rational interval certificates rather than exactness of rounded coefficient values. They are mentioned only as motivation for examining the criterion; their existence proofs are not reproduced in this note.

# Questions for discussion

1.  Is the ramification and descent argument for $x$-dependent Riccati maps sound, or is an additional hypothesis required?

2.  Is the equivalence already established in work on autonomous equations, Pell–Abel equations or their moduli in this precise form?

3.  Is the constraint $\lambda=0$ (equivalently $U'=mvB$) a useful way to view this family inside the Pell–Abel locus?

*Scope and disclosure.* This discussion draft derives from a research programme whose methodology was developed by Ruslan Nazarov, who directed the mathematical investigation. AI models contributed directly to the derivation, formalization and verification of mathematical results, as well as to drafting the text; their role was not limited to editorial assistance. The work has not undergone independent human refereeing. The proof is presented for scrutiny, and the scientific priority of the reduction statement remains unresolved.

<div class="thebibliography">

9 A. Bogatyrëv and Q. Gendron, The space of solvable Pell–Abel equations, *Compositio Mathematica* **161** (2025), 1483–1511. [doi:10.1112/S0010437X25007158](https://doi.org/10.1112/S0010437X25007158). M. P. Noordman, M. van der Put and J. Top, Autonomous first order differential equations, *Transactions of the American Mathematical Society* **375** (2022), 1653–1670. [doi:10.1090/tran/8515](https://doi.org/10.1090/tran/8515). R. Nazarov, *Algebraic Integrability and Stability of FLRW Background Dynamics*, preprint, 2026. [doi:10.5281/zenodo.25312107](https://doi.org/10.5281/zenodo.25312107) (as communicated in the original correspondence).

</div>
