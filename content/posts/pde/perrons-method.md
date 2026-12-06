---
title: "Perron's method (English)"
date: 2026-12-06
description: "Solve the Dirichlet problem by taking the supremum of every subharmonic function below the boundary data — and see what can go wrong at the boundary."
tags: ["PDE", "harmonic function", "Perron's method"]
lang: en
aliases: ["/posts/perrons-method/"]
toc: true
draft: false
---

[한국어로 읽기](/posts/pde/perrons-method-ko/)

**Perron's method** solves the Dirichlet problem for the Laplacian on a bounded domain, for every continuous boundary datum $g$, by taking the supremum of **all** subharmonic functions lying below $g$ on $\partial\Omega$. It uses only comparison (the maximum principle) and solvability on balls (the Poisson integral), never integration by parts. That is why it carries over to nondivergence and fully nonlinear equations, through viscosity solutions.

## 0. Goal and strategy

**The problem.** Given a bounded domain $\Omega\subset\mathbb R^n$ and $g\in C(\partial\Omega)$, find $u\in C^2(\Omega)\cap C(\overline\Omega)$ with
$$
\tag{$\ast$}
\begin{cases}
\Delta u=0 & \text{in }\Omega,\\
u=g & \text{on }\partial\Omega.
\end{cases}
$$

> [!thm] Main theorem (solvability of the Dirichlet problem)
> Let $\Omega$ be bounded. If every point of $\partial\Omega$ is regular — in particular, if $\Omega$ satisfies the exterior sphere condition, e.g. $\partial\Omega\in C^2$ — then for every $g\in C(\partial\Omega)$ problem $(\ast)$ has a unique solution, namely the Perron function. Conversely, if $(\ast)$ is solvable for every continuous $g$, then every boundary point is regular.

**The candidate.** Let
$$\mathcal A:=\big\{v\in C(\overline\Omega):\ v\ \text{is }C^0\text{-subharmonic in }\Omega,\ v\le g\text{ on }\partial\Omega\big\},\qquad u(x):=\sup_{v\in\mathcal A}v(x),$$
the **Perron class** and the **Perron function**. By comparison every $v\in\mathcal A$ lies below any harmonic $w$ with $w\ge g$ on $\partial\Omega$, so $u$ is the largest function that can be the solution. The proof splits into three independent questions:

| | question | answer | section |
|---|---|---|---|
| (A) | Is $u$ harmonic in $\Omega$? | always | §4, Theorem A |
| (B) | Does $u(x)\to g(x_0)$ as $x\to x_0\in\partial\Omega$? | at every regular point | §5, Theorem B |
| (C) | Which boundary points are regular? | e.g. every point with an exterior ball | §6 |

§7 assembles (A)–(C) into the main theorem. §§2–3 collect what (A) and (B) need: $C^0$-subharmonic functions, and two kinds of tools — solvability on balls (§3A) and the Harnack $\Rightarrow$ compactness chain (§3B). §1 explains why one wants a method of this kind at all, and §8 treats two related topics that are not needed for the main theorem.

---

## 1. Motivation: equations without a weak formulation

Why study an existence method that looks so roundabout? Because the equations one eventually wants to solve often have no weak formulation at all.

- $\operatorname{div}\big(A(\nabla u,u,x)\big)=f(\nabla u,u,x)$ — a second-order nonlinear equation of **divergence type** (physics).
- $F(D^2u,Du,u,x)=f(Du,u,x)$ — a second-order nonlinear equation of **nondivergence type** (stochastic control).

For a family of linear operators
$$L_\alpha[u]=a^\alpha_{ij}(x)D_{ij}u+b^\alpha_iD_iu+c^\alpha u,\qquad a^\alpha_{ij}=(\sigma^{t}\sigma)_{ij},$$
where the coefficients $a^\alpha_{ij}$ carry the randomness, put
$$\mathcal M^+[u]=\sup_\alpha L_\alpha[u]=f,\qquad\mathcal M^-[u]=\inf_\alpha L_\alpha[u]=f .$$
This is the **Hamilton–Jacobi–Bellman equation**.

**Example (game theory).** With two indices, $L_{\alpha,\beta}[u]=a^{\alpha,\beta}_{ij}D_{ij}u+b^{\alpha,\beta}_iD_iu+c^{\alpha,\beta}u$ and
$$F[D^2u,Du,u,x]=\inf_\alpha\sup_\beta L_{\alpha\beta}[u] ,$$
the **Isaacs equation**.

**Example (geometric quantities: curvatures).** For the graph $y=u(x)$, with principal curvatures $\lambda_i$, the **Gauss curvature** is
$$K=\lambda_1\cdots\lambda_n=\frac{\det(D^2u)}{\big(1+|\nabla u|^2\big)^{\frac{n+2}{2}}} .$$

**How this connects.** These are the examples of Caffarelli–Cabré, §2.3 (pp.17–18): Pucci's, Bellman's and Isaacs' equations, the Monge–Ampère equation, and the equation of prescribed Gauss curvature $\det D^2u=K(x)(1+|Du|^2)^{(n+2)/2}$. When the family $\{L_\alpha\}$ consists of **all** operators $\operatorname{tr}(AD^2u)$ with the eigenvalues of $A$ in $[\lambda,\Lambda]$, the operators $\mathcal M^\pm$ are **Pucci's extremal operators** (their (2.4)–(2.5), p.15). Bellman operators are concave or convex in $D^2u$; Isaacs operators are neither. The Gauss curvature equation is elliptic only for strictly convex $u$.

A nondivergence equation cannot be integrated by parts, so the weak formulation behind the monotone iteration method (sub- and supersolutions in $H^1_0$, Evans §9.3) is not available for it. What survives is the **order structure**: sub- and supersolutions, and comparison. That is the starting point of Perron's method (§§2–4) and of viscosity solutions (§8.1).

### Perron versus monotone iteration

Monotone iteration follows one increasing sequence, starting from one subsolution, and needs a weak formulation to pass to the limit. Perron's method keeps the order structure and drops the rest: it takes the supremum of **all** subsolutions, and identifies it as a solution by comparison alone. For the nondivergence equations above there is no weak formulation, so this is the natural route.

Both are "squeeze between sub- and supersolutions" methods, but they get existence from different sources:

| | monotone iteration (Evans §9.3) | Perron |
|---|---|---|
| equation | $-\Delta u=f(u)$, $f$ Lipschitz | $\Delta u=0$ |
| construction | one increasing sequence $u_{k+1}=A[u_k]$ | supremum over **all** subsolutions |
| convergence from | order + monotone convergence in $L^2$ | Harnack $\Rightarrow$ compactness of harmonic functions |
| framework | weak solutions in $H^1_0$ | classical solutions, $g$ only continuous |
| boundary values | built into $H^1_0$ | separate question (barriers) |

---

## 2. $C^0$-subharmonic functions

The picture to keep in mind: a subsolution $\underline u$ lying below the solution of $\Delta u=0$, pushed up toward it.

**Recall.** For $u\in C^2(\Omega)$,
$$\Delta u=0\quad\Longleftrightarrow\quad u(x_0)=\frac{1}{|B_\rho(x_0)|}\int_{B_\rho(x_0)}u(y)\,dy\quad\text{for every ball }\overline{B_\rho(x_0)}\subset\Omega ,$$
the **mean value property** (MVP). This is Evans's Theorem 2 (p.25) and its converse, Theorem 3 (p.26); Evans states the converse with sphere averages, which is equivalent.

> [!def] $C^0$-harmonic, $C^0$-subharmonic, $C^0$-superharmonic
> Let $u\in C(\Omega)$. Then $u$ is
> - **$C^0$-harmonic** in $\Omega$ if $u(x)=\frac{1}{|B_R(x)|}\int_{B_R(x)}u(y)\,dy$ for every $x\in\Omega$ and every ball with $\overline{B_R(x)}\subset\Omega$;
> - **$C^0$-subharmonic** if $u(x)\le\frac{1}{|B_R(x)|}\int_{B_R(x)}u(y)\,dy$ for all such $x,R$;
> - **$C^0$-superharmonic** if $u(x)\ge\frac{1}{|B_R(x)|}\int_{B_R(x)}u(y)\,dy$ for all such $x,R$.
>
> **Remark.** $u$ is $C^0$-harmonic $\iff$ it is both $C^0$-subharmonic and $C^0$-superharmonic.

> [!lem] Lemma (supremum of subharmonic functions)
> Let $u_\alpha$, $\alpha\in\mathcal I$, be $C^0$-subharmonic in $\Omega$, and suppose $u(x):=\sup_{\alpha}u_\alpha(x)$ is locally bounded above. Then $u$ satisfies the **sub-mean value inequality**
> $$u(x)\le\frac{1}{|B_R(x)|}\int_{B_R(x)}u(y)\,dy\qquad\text{for every }\overline{B_R(x)}\subset\Omega .$$

> [!proof]- Proof
> For every $\alpha$, $u_\alpha(x)\le\frac{1}{|B_R(x)|}\int_{B_R(x)}u_\alpha(y)\,dy\le\frac{1}{|B_R(x)|}\int_{B_R(x)}\sup_\beta u_\beta(y)\,dy=\frac{1}{|B_R(x)|}\int_{B_R(x)}u(y)\,dy$. Take the supremum over $\alpha$ on the left. ($u$ is lower semicontinuous as a supremum of continuous functions, hence measurable, so the average makes sense.) $\blacksquare$

> [!rmk] The supremum need not be continuous
> The sub-mean value inequality survives the supremum, but **continuity can fail**, so $u$ need not be $C^0$-subharmonic. In the unit disk of $\mathbb R^2$, each $v_\varepsilon(x):=\max\big(-1,\ \varepsilon\log|x|\big)$, $\varepsilon>0$, is continuous and subharmonic, with $-1\le v_\varepsilon\le0$. Yet $\sup_\varepsilon v_\varepsilon$ equals $0$ for $x\ne0$ and $-1$ at $x=0$. A supremum of continuous functions is only lower semicontinuous. What does hold, and all that the Perron argument below uses, is the finite version that follows.

> [!lem] Lemma (finite maximum)
> If $v_1,\dots,v_N$ are $C^0$-subharmonic, so is $\max_{1\le i\le N}v_i$.

This is Gilbarg–Trudinger's property (iii) (§2.8, p.24). For finitely many functions the maximum is continuous; for infinitely many it need not be.

**Remark.** If the $u_\alpha$ are $C^0$-superharmonic and $\inf_\alpha u_\alpha$ is locally bounded below, then $\inf_\alpha u_\alpha$ satisfies the super-mean value inequality — again possibly without continuity.

> [!rmk] Semicontinuous sub- and superharmonic functions
> Beyond continuous functions, a **subharmonic** function is an **upper** semicontinuous $u$ with the sub-mean value inequality, and a **superharmonic** function a **lower** semicontinuous one with the super-mean value inequality. Upper semicontinuity is what drives the maximum principle: such a function attains its maximum on a compact set. With lower semicontinuity the maximum principle fails. For example, $u\equiv1$ in $\Omega$ and $u=0$ on $\partial\Omega$ is lower semicontinuous on $\overline\Omega$ and satisfies the sub-mean value inequality on every ball in $\Omega$, yet $\max_{\overline\Omega}u=1>0=\max_{\partial\Omega}u$. A supremum of subharmonic functions is therefore replaced by its upper semicontinuous regularization (§8.1).

> [!ex] Subharmonic $\iff$ below harmonic functions with the same boundary values
> A function $u\in C(\Omega)$ is $C^0$-subharmonic **iff**, for every ball with $\overline{B}\subset\Omega$ and every $h\in C(\overline B)$ harmonic in $B$ with $u\le h$ on $\partial B$, we have $u\le h$ in $B$.
>
> - ($\Leftarrow$) Take $h$ to be the Poisson integral of $u|_{\partial B_\varepsilon(x)}$. Then $u(x)\le h(x)$, and $h(x)$ is the average of $u$ over the sphere $\partial B_\varepsilon(x)$. Averaging over $\varepsilon$ gives the ball average.
> - ($\Rightarrow$) $u-h$ satisfies the mean value inequality in $B$ and is $\le0$ on $\partial B$, so it is $\le0$ in $B$ by the maximum principle.
>
> This is exactly how Gilbarg–Trudinger define $C^0$ subharmonic functions (§2.8, p.23).

**Remark.**
- (a) The comparison principle holds for classical solutions.
- (b) One expects a "weak" solution to satisfy it as well. Indeed, one often **defines** a weak sub- or supersolution as a function that satisfies the comparison principle against classical solutions.

---

## 3. Tools

Two kinds of tools are used, and they do not depend on each other.

### 3A. Solvability on balls

The harmonic lifting of §4 and the lemma below both rest on one fact: on a ball, the Dirichlet problem is solvable for continuous data, by an explicit formula.

**① Explicit domains.** For $\Omega=B_R$ or $\mathbb R^n_+$ the Green's function is known, and
$$u(x)=\int_{\partial\Omega}P(x,y)\,g(y)\,dS(y),\qquad P=-\partial_{\nu_y}G$$
(Evans's sign convention, $-\Delta\Phi=\delta_0$). For the ball, $P(x,y)=\dfrac{R^2-|x|^2}{n\alpha(n)R\,|x-y|^n}$, which is **not** a function of $x-y$ alone (Evans §2.2.4, pp.33–41). Details: [Green's functions and Poisson's formula](/posts/pde/greens-function/).

> [!lem] Lemma ($C^0$-harmonic $\Rightarrow$ harmonic)
> If $u\in C(\Omega)$ has the mean value property on every ball, then $u$ is harmonic — indeed $C^\infty$ — in $\Omega$.

> [!proof]- Proof
> Take $x\in\Omega$ with $\overline{B_{2R}(x)}\subset\Omega$, and let $h$ be the Poisson integral of $u$ on $B_R(x)$:
> $$\Delta h=0\ \text{ in }B_R(x),\qquad h=u\ \text{ on }\partial B_R(x),\qquad h(y)=\int_{\partial B_R(x)}P(y,z)\,u(z)\,dS(z) .$$
> **Comparison principle:** if $u,v\in C(\overline B)$ both have the mean value property in a ball $B$ and $u\le v$ on $\partial B$, then $u\le v$ in $B$ (apply the maximum principle to $u-v$, which has the mean value property). In particular the problem with given boundary values has at most one such solution. Since $u$ and $h$ both have the mean value property and agree on $\partial B_R(x)$, $u\equiv h$ in $B_R(x)$; so $u\in C^2$ and $\Delta u=0$ near $x$. $\blacksquare$
>
> This is Gilbarg–Trudinger's proof of their Theorem 2.7 (p.21). Evans proves the smoothness differently (Theorem 6, p.28): $u=\eta_\varepsilon\ast u$ by the mean value property, so $u$ is $C^\infty$.

### 3B. Harnack $\Rightarrow$ Hölder $\Rightarrow$ compactness

This chain is what lets Theorem A extract a convergent subsequence of liftings.

**② Harnack's inequality.** If $u$ is harmonic and $u\ge0$ in $B_{2R}\subset\Omega$, then
$$\sup_{B_R}u\ \le\ C\,\inf_{B_R}u ,\qquad C=C(n).$$
(Gilbarg–Trudinger, Theorem 2.5, p.16; Evans, Theorem 11, p.32 — both for any connected $V\subset\subset U$. For concentric balls $C$ depends only on $n$, by scaling.)

**③ Oscillation lemma.** Write $\operatorname{osc}_{B_R}u:=\sup_{B_R}u-\inf_{B_R}u$. If $u$ is harmonic in $B_{3R}\subset\Omega$, there is $\gamma\in(0,1)$, depending only on $n$, with
$$\operatorname{osc}_{B_R}u\ \le\ \gamma\,\operatorname{osc}_{B_{2R}}u .$$

> [!proof]- Proof
> Let $M(\rho)=\sup_{B_\rho}u$ and $m(\rho)=\inf_{B_\rho}u$. On $B_{2R}$ the harmonic functions $M(2R)-u$ and $u-m(2R)$ are nonnegative, so Harnack gives
> $$\sup_{B_R}\big(M(2R)-u\big)\le C\inf_{B_R}\big(M(2R)-u\big),\qquad \sup_{B_R}\big(u-m(2R)\big)\le C\inf_{B_R}\big(u-m(2R)\big),$$
> that is,
> $$M(2R)-m(R)\le C\big(M(2R)-M(R)\big),\qquad M(R)-m(2R)\le C\big(m(R)-m(2R)\big).$$
> Adding,
> $$\big(M(2R)-m(2R)\big)+\big(M(R)-m(R)\big)\ \le\ C\Big(\big(M(2R)-m(2R)\big)-\big(M(R)-m(R)\big)\Big),$$
> so $(C+1)\operatorname{osc}_{B_R}u\le(C-1)\operatorname{osc}_{B_{2R}}u$, i.e. $\gamma=\dfrac{C-1}{C+1}<1$. $\blacksquare$

**③′ From dyadic decay to power decay.** ③ controls the oscillation only when the radius is halved. Hölder continuity needs decay for **every** smaller radius; this step bridges the two.

> [!lem] Lemma (power decay)
> There are $C_1>0$ and $\alpha\in(0,1)$, depending only on $n$, such that for every $u$ harmonic in $\Omega$, every ball $B_R(x_0)\subset\Omega$ and every $0<r\le R$,
> $$\operatorname{osc}_{B_r(x_0)}u\ \le\ C_1\Big(\frac rR\Big)^\alpha\operatorname{osc}_{B_R(x_0)}u .$$

> [!proof]- Proof
> Increasing $\gamma$ keeps ③ true, so assume $\gamma\in[3/4,1)$ and put $\alpha:=\log_2(1/\gamma)\in(0,1)$; thus $\gamma=2^{-\alpha}$.
>
> Let $\rho_k:=2^{-k}R/3$ for $k\ge0$. Then $B_{3\rho_k}(x_0)\subset B_R(x_0)\subset\Omega$ and $2\rho_k=\rho_{k-1}$, so ③ gives $\operatorname{osc}_{B_{\rho_k}}u\le\gamma\operatorname{osc}_{B_{\rho_{k-1}}}u$ for $k\ge1$, and by induction
> $$\operatorname{osc}_{B_{\rho_k}}u\le\gamma^k\operatorname{osc}_{B_{\rho_0}}u=\Big(\frac{\rho_k}{\rho_0}\Big)^\alpha\operatorname{osc}_{B_{\rho_0}}u .$$
> - If $r>\rho_0=R/3$: $\operatorname{osc}_{B_r}u\le\operatorname{osc}_{B_R}u\le3^\alpha(r/R)^\alpha\operatorname{osc}_{B_R}u$.
> - If $r\le\rho_0$: choose $k\ge0$ with $\rho_{k+1}<r\le\rho_k$. Since $\rho_k=2\rho_{k+1}<2r$,
> $$\operatorname{osc}_{B_r}u\le\operatorname{osc}_{B_{\rho_k}}u\le\Big(\frac{\rho_k}{\rho_0}\Big)^\alpha\operatorname{osc}_{B_{\rho_0}}u\le\Big(\frac{6r}{R}\Big)^\alpha\operatorname{osc}_{B_R}u .$$
>
> So $C_1=6^\alpha$ works. The identity $\gamma^k=(2^{-k})^\alpha$ is the whole point: halving the radius $k$ times costs $\gamma^k$, which is a power of the radius ratio. $\blacksquare$

**Why the constants must not depend on $u$.** Harnack's constant $C=C(n)$ is chosen before $u$, $x_0$ and $R$. Evans's Theorem 11 (p.32) gives, for the fixed pair $V=B_1(0)\subset\subset U=B_2(0)$, a constant depending only on these sets, hence only on $n$; the change of variables $v(z)=u(x_0+\rho z)$ maps the nonnegative harmonic functions on $B_{2\rho}(x_0)$ bijectively onto those on $B_2(0)$ and preserves $\sup$ and $\inf$, so the same constant works for every pair $B_\rho(x_0)\subset B_{2\rho}(x_0)$. Hence $\gamma$, $\alpha$ and $C_1$ depend only on $n$ — which is what makes ⑤ work for a whole sequence.

**④ Hölder continuity.** By ③′ and the lemma below, there is $\alpha\in(0,1)$ with
$$[u]_{C^\alpha(B_R)}:=\sup_{\substack{x,y\in B_R\\ x\ne y}}\frac{|u(x)-u(y)|}{|x-y|^\alpha}\ \le\ C\,\lVert u\rVert_{L^\infty(B_{3R})} .$$

> [!lem] Lemma (power decay implies Hölder continuity)
> Let $u$ be locally bounded on an open $U$, and suppose there are $C_1>0$ and $\alpha\in(0,1)$ with $\operatorname{osc}_{B_r(x)}u\le C_1(r/R)^\alpha\operatorname{osc}_{B_R(x)}u$ for every ball $B_R(x)\subset U$ and $0<r\le R$. Then $u\in C^{0,\alpha}_{\mathrm{loc}}(U)$.

> [!proof]- Proof
> Fix a compact $K\subset U$, let $d:=\operatorname{dist}(K,\partial U)$ (or $1$ if $U=\mathbb R^n$), $R:=d/2$, $K':=\{z:\operatorname{dist}(z,K)\le d/2\}$ and $M:=\sup_{K'}|u|<\infty$. For $x\in K$, $B_R(x)\subset K'$, so $\operatorname{osc}_{B_R(x)}u\le2M$. Let $x,y\in K$, $\rho:=|x-y|>0$.
> - If $\rho<R/2$: with $r:=2\rho\le R$ we have $x,y\in B_r(x)$, so $|u(x)-u(y)|\le\operatorname{osc}_{B_r(x)}u\le C_1(2\rho/R)^\alpha\,2M$.
> - If $\rho\ge R/2$: $|u(x)-u(y)|\le2M\le2M(2\rho/R)^\alpha$.
>
> Hence $[u]_{C^{0,\alpha}(K)}\le2^{1+\alpha}\max(C_1,1)\,M\,R^{-\alpha}$. The two ideas are to centre the ball at $x$ (so that it contains both points) and to fix $R$ uniformly over $K$ (so that the hypothesis applies at every centre). $\blacksquare$

**⑤ Compactness.** Let $\{u_n\}$ be harmonic in $\Omega$ with $\lVert u_n\rVert_{L^\infty(\Omega)}\le C$ for all $n$. Then a subsequence converges **locally uniformly** in $\Omega$ to a $C^0$-harmonic — hence harmonic — function. This is Gilbarg–Trudinger's Theorem 2.11 (p.23). They derive it from the interior derivative estimates of their Theorem 2.10; here it follows from the Hölder bound ④.

> [!proof]- Proof
> Fix $\Omega'\subset\subset\Omega$. By ④, applied on small balls covering $\Omega'$ (for $|x-y|$ larger than the radius use $|u_n(x)-u_n(y)|\le2C$),
> $$\lVert u_n\rVert_{C^\alpha(\overline{\Omega'})}=\lVert u_n\rVert_{L^\infty(\Omega')}+[u_n]_{C^\alpha(\Omega')}\le\tilde C< \infty .$$
> So $\{u_n\}$ is uniformly bounded and equicontinuous on $\overline{\Omega'}$, and by Arzelà–Ascoli a subsequence converges uniformly there; a diagonal argument over an exhaustion of $\Omega$ gives local uniform convergence $u_{n_j}\to u$. Uniform convergence passes to the averages:
> $$u_{n_j}(x)=\frac{1}{|B_R(x)|}\int_{B_R(x)}u_{n_j}\,dy\ \longrightarrow\ u(x)=\frac{1}{|B_R(x)|}\int_{B_R(x)}u\,dy ,$$
> so $u$ is $C^0$-harmonic, hence harmonic by the lemma of §3A. $\blacksquare$

#### Harnack ⇒ Hölder ⇒ compactness

The chain ②–⑤ is the prototype of the De Giorgi–Nash–Moser theory. Oscillation decays by a fixed factor $\gamma$ from $B_{2R}$ to $B_R$, so after $k$ halvings it has decayed by $\gamma^k$, which is Hölder continuity with $\alpha=\log_2(1/\gamma)$. Equicontinuity plus Arzelà–Ascoli then gives compactness. Only Harnack's inequality, a statement about values, is used, and never derivative bounds. That is why the same chain works for operators with merely bounded measurable coefficients, where derivative estimates are not available. In that setting it is Caffarelli–Cabré, Propositions 4.10–4.11 (p.38): the proof of 4.10(1) is the computation of ③, with the Krylov–Safonov Harnack inequality in place of ②. Han–Lin state the resulting Hölder estimate as Corollary 5.11 (p.105).

---

---

## 4. Theorem A: the Perron function is harmonic

Recall the Perron class $\mathcal A$ and the Perron function $u=\sup_{v\in\mathcal A}v$ from §0.

- **$\mathcal A\neq\emptyset$.** With $\lVert g\rVert_\infty\le C$ and $\Omega\subset B_{R_0}$, the function $\underline u=|x|^2-M$ with $M\ge R_0^2+C$ has $\Delta\underline u=2n\ge0$ and $\underline u\le-C\le g$ on $\partial\Omega$. (The constant $\min g$ also belongs to $\mathcal A$.)
- **$u$ is finite** (Gilbarg–Trudinger, p.24). By the maximum principle for subharmonic functions, every $v\in\mathcal A$ satisfies $v\le\max_{\partial\Omega}g$ in $\Omega$. Hence $\min g\le u\le\max g$.

By the supremum lemma of §2, $u$ satisfies the sub-mean value inequality; the proof below does not need this.

> [!thm] Theorem A (the Perron function is harmonic)
> $u$ is harmonic in $\Omega$.

**Proof.** Harmonicity is local, so it suffices to show that every $x_0\in\Omega$ has a ball around it on which $u$ coincides with a harmonic function. The proof uses the harmonic lifting (§3A) to move up within $\mathcal A$, and compactness ⑤ (§3B) to pass to a limit.

> [!def] Harmonic lifting
> For $v\in\mathcal A$ and a ball $B$ with $\overline B\subset\Omega$, let $V$ be the Poisson integral of $v|_{\partial B}$ in $B$, and $V:=v$ in $\Omega\setminus B$. Then $V$ is harmonic in $B$, $V\ge v$ (comparison in $B$), and $V\in\mathcal A$ — the lifting of a subharmonic function is again subharmonic (Gilbarg–Trudinger, §2.8, property (ii), p.24; Han–Lin, Lemma 6.3, p.126).

![Harmonic lifting in one dimension](/images/perron/lifting.svg)

*In one dimension, harmonic means affine and $C^0$-subharmonic means convex, so the lifting replaces $v$ on $B$ by its chord: $V\ge v$, and $V$ is still convex. In higher dimensions the chord becomes the Poisson integral.*

**Idea.** Fix $x_0\in\Omega$ and $R>0$ with $\overline{B_{2R}(x_0)}\subset\Omega$, and choose $v_k\in\mathcal A$ with $v_k(x_0)\to u(x_0)$. Replacing $v_k$ by $\max(v_k,\min g)$, which is still in $\mathcal A$, we may assume $v_k\ge\min g$. Let $V_k$ be the harmonic lifting of $v_k$ in $B_{2R}(x_0)$:
$$\Delta V_k=0\ \text{ in }B_{2R}(x_0),\qquad V_k=v_k\ \text{ on }\partial B_{2R}(x_0),\qquad V_k\ge v_k .$$
Then $\min g\le V_k\le\max g$: the upper bound because $V_k\in\mathcal A$, the lower bound because $V_k\ge v_k\ge\min g$. This two-sided uniform bound is what compactness ⑤ needs. Gilbarg–Trudinger make the same replacement, $\max(v_n,\inf\varphi)$, in the proof of their Theorem 2.12 (p.24), and Han–Lin take $\max\{m,v_i\}$ with $m=\min_{\partial\Omega}\varphi$ (proof of Lemma 6.4, p.127).

**Limit of the liftings.** By compactness ⑤, a subsequence $V_{k_j}\to h$ locally uniformly in $B_{2R}(x_0)$, with $h$ harmonic. Since $V_k\in\mathcal A$, $V_k\le u$, so $h\le u$ in $B_R(x_0)$. Moreover $v_k(x_0)\le V_k(x_0)\le u(x_0)$ with $v_k(x_0)\to u(x_0)$, so $h(x_0)=u(x_0)$.

**Subclaim: $u\equiv h$ in $B_R(x_0)$.** Suppose not: $u(y_0)>h(y_0)$ for some $y_0\in B_R(x_0)$. The **issue**: one wants a strong maximum principle comparing $u$ and $h$, but $u$ is only known to be (sub-)harmonic in the weak sense. The way out is to find **another harmonic function between $h$ and $u$** that touches $u$ at both $x_0$ and $y_0$.

1. Choose $w_k\in\mathcal A$ with $w_k(y_0)\nearrow u(y_0)$, and set $\tilde w_k:=\max(V_k,w_k)\in\mathcal A$ — a maximum of two $C^0$-subharmonic functions.
2. Let $W_k$ be the harmonic lifting of $\tilde w_k$ in $B_{2R}(x_0)$. Then
$$V_k\le W_k\le u\quad\text{in }B_{2R}(x_0),\qquad V_k(x_0)\le W_k(x_0)\le u(x_0),\qquad w_k(y_0)\le W_k(y_0)\le u(y_0).$$
3. A further subsequence $W_{k_j}\to\tilde h$, harmonic in $B_R(x_0)$, with
$$h\le\tilde h\le u,\qquad h(x_0)=\tilde h(x_0)=u(x_0),\qquad h(y_0)< u(y_0)=\tilde h(y_0).$$

**Contradiction.** $\eta:=h-\tilde h\le0$ is harmonic in the connected ball $B_R(x_0)$ and attains its maximum $0$ at the interior point $x_0$. By the strong maximum principle (Evans, Theorem 4(ii), p.27), $\eta\equiv0$ in $B_R(x_0)$ — but $\eta(y_0)<0$. Therefore $u\equiv h$ in $B_R(x_0)$, so $u$ is harmonic near $x_0$. Since $x_0$ was arbitrary, **the Perron function $u$ is harmonic in $\Omega$.** $\blacksquare$

This is Gilbarg–Trudinger's Theorem 2.12 (pp.24–25) and Han–Lin's Lemma 6.4 (pp.127–128), with the same proof. Han–Lin argue directly instead of by contradiction: for an arbitrary point $\bar x$ of the ball they show $w(\bar x)=\bar w(\bar x)=u(\bar x)$, where $w,\bar w$ are our $h,\tilde h$. They remark that the Harnack convergence theorem (their Theorem 2.9: a monotone increasing sequence of harmonic functions converges locally uniformly if it is bounded at one point) could replace the compactness theorem.

### Why a supremum is the right object

Each subsolution lies below any harmonic $w$ with $w\ge g$ on $\partial\Omega$, by comparison. So the supremum is the largest candidate that can still lie below every such $w$. The proof shows it is harmonic by a **local improvement** argument: if it were not, a harmonic lifting would produce a larger subsolution. In outline, this is the same mechanism as in viscosity solutions and in the obstacle problem.

> [!note] Not yet shown: the boundary values
> Theorem A proves only that $u$ is harmonic in $\Omega$. Whether $u(x)\to g(x_0)$ as $x\to x_0\in\partial\Omega$ depends on the boundary point: §§5–7.

---

## 5. Theorem B: boundary values at regular points

**The boundary question.** Is $u(x)\to g(x_0)$ as $x\in\Omega$ tends to $x_0\in\partial\Omega$?

**Idea.** Trap $u$ near $x_0$ between a supersolution $W^+$ and a subsolution $W^-$ that both pass through the boundary value at $x_0$. Normalizing $g(x_0)=0$:
$$
\tag{$\ast\ast$}
\begin{gathered}\text{if }W^\pm\text{ are super-/subharmonic in }\Omega,\quad W^-\le u\le W^+,\quad W^\pm(x_0)=0,\\ \text{then }u(x)\to0\text{ as }x\to x_0 .\end{gathered}
$$
Continuity of $W^\pm$ at $x_0$ does the squeezing. The definition below does not refer to $u$ or $g$; Theorem B after it produces such $W^\pm$.

![u squeezed between two barriers](/images/perron/squeeze.svg)

*A one-dimensional slice into $\Omega$ starting at $x_0$: $u$ is trapped between $W^-$ and $W^+$, which both vanish at $x_0$, so $u(x)\to0$.*

> [!def] Barrier, regular point
> A **barrier** at $x_0\in\partial\Omega$ is a function $w\in C(\overline\Omega)$, superharmonic in $\Omega$, with
> $$w(x_0)=0,\qquad w>0\ \text{ on }\overline\Omega\setminus\{x_0\}.$$
> A **local barrier** satisfies the same properties on $\overline{B_\rho(x_0)\cap\Omega}$ for some $\rho>0$. A boundary point is **regular** if a barrier exists there, and **irregular** otherwise. (Gilbarg–Trudinger, p.25. They note that **weak** barriers also suffice: $w$ continuous, positive and superharmonic in $\Omega$, with $w(x)\to0$ as $x\to x_0$. Han–Lin, Lemma 6.5 (p.129), use the opposite sign: a **subharmonic** $w_{x_0}\in C(\overline\Omega)$ with $w_{x_0}(x_0)=0$ and $w_{x_0}<0$ on $\partial\Omega\setminus\{x_0\}$.)

> [!def] Regular point, two-function form
> $x_0\in\partial\Omega$ is regular iff there are $W^\pm\in C(\overline\Omega)$, $W^+$ superharmonic and $W^-$ subharmonic in $\Omega$, with
> $$W^+>0>W^-\ \text{ on }\overline\Omega\setminus\{x_0\},\qquad W^\pm(x_0)=0 .$$
> Given a barrier $w$, take $W^+=w$ and $W^-=-w$. Gilbarg–Trudinger use the superharmonic $w$ (p.25), Han–Lin the subharmonic $w_{x_0}$ (Lemma 6.5, p.129).
>
> The signs are required on the closure $\overline\Omega\setminus\{x_0\}$, not only in $\Omega$, and $W^\pm$ must be continuous on all of $\overline\Omega$: the proofs take the minimum of $\pm W^\pm$ over compact sets avoiding $x_0$ and need it to be positive.

> [!thm] Theorem B (a barrier gives the boundary value) — Gilbarg–Trudinger, Lemma 2.13 (pp.25–26); the idea $(\ast\ast)$ made precise
> If there is a barrier $w$ at $x_0$, then the Perron function satisfies $u(x)\to g(x_0)$ as $x\to x_0$. Equivalently: if $x_0$ is a regular point, then $\displaystyle\lim_{\Omega\ni x\to x_0}u(x)=g(x_0)$.

> [!proof]- Proof
> Let $\varepsilon>0$, and choose $\delta>0$ with $|g(x)-g(x_0)|< \varepsilon$ for $x\in\partial\Omega$, $|x-x_0|< \delta$. Then choose $K$ with $Kw\ge2\max|g|$ on $\overline\Omega\setminus B_\delta(x_0)$; this is possible since $w$ has a positive minimum on that compact set. The functions
> $$W^{\pm}:=g(x_0)\pm\big(\varepsilon+Kw\big)$$
> satisfy $W^-\le g\le W^+$ on $\partial\Omega$. Here $W^-$ is subharmonic, hence $W^-\in\mathcal A$, so $W^-\le u$. And $W^+$ is superharmonic, so every $v\in\mathcal A$ satisfies $v\le W^+$ by comparison, whence $u\le W^+$. Therefore
> $$|u(x)-g(x_0)|\le\varepsilon+Kw(x)\ \longrightarrow\ \varepsilon\qquad(x\to x_0),$$
> and $\varepsilon$ is arbitrary. This is $(\ast\ast)$, with the normalization $g(x_0)=0$ replaced by the $\varepsilon$-room. (This is Gilbarg–Trudinger's proof, with their $k$ for our $K$. Han–Lin's proof of Lemma 6.5 is the same, with $\varphi(x_0)\mp\varepsilon\pm Kw_{x_0}$.) $\blacksquare$

### Theorem B by an ε–δ argument

Here is the same proof in two steps: a two-sided bound (Q) near $x_0$, then the squeeze. Let $W^\pm$ be as in the two-function form, let $\varepsilon>0$, and choose $\delta>0$ with
$$|g(x)-g(x_0)|< \varepsilon\qquad\text{for }x\in\partial\Omega,\ |x-x_0|\le\delta .$$

**Claim.** There are constants $C_1,C_2>0$ with
$$
\tag{Q}
g(x_0)-\varepsilon+C_2W^-\ \le\ u\ \le\ g(x_0)+\varepsilon+C_1W^+\qquad\text{in }\Omega\cap B_\delta(x_0).
$$

**(Q) implies Theorem B.** Since $W^\pm$ are continuous at $x_0$ with $W^\pm(x_0)=0$, there is $0< \tilde\delta< \delta$ with
$$|W^\pm(x)|=|W^\pm(x)-W^\pm(x_0)|< \frac{\varepsilon}{\max(C_1,C_2)}\qquad\text{for }x\in B_{\tilde\delta}(x_0)\cap\overline\Omega .$$
Then (Q) gives $|u(x)-g(x_0)|\le2\varepsilon$ for $x\in B_{\tilde\delta}(x_0)\cap\Omega$, and $\varepsilon$ was arbitrary. The constants $C_1,C_2$ may depend on $\varepsilon$; that is harmless, because $\tilde\delta$ is chosen after them.

**Proof of (Q).** Let $M:=\max_{\partial\Omega}|g|$. Then $v\le M$ in $\Omega$ for every $v\in\mathcal A$, by the maximum principle, and $|u|\le M$. Since the boundary values of $u$ are what is being proved, the comparisons are made with the members of $\mathcal A$, which are continuous on $\overline\Omega$ and lie below $g$ on $\partial\Omega$. The two halves of (Q) need **different** arguments.

**Upper bound — comparison, for each $v\in\mathcal A$.** Let $m:=\min_{\overline\Omega\cap\partial B_\delta(x_0)}W^+>0$ and $C_1:=2M/m$. (If this set is empty, the second condition below is vacuous.)
- On $\partial\Omega\cap\overline{B_\delta(x_0)}$: $v\le g\le g(x_0)+\varepsilon\le g(x_0)+\varepsilon+C_1W^+$.
- On $\overline\Omega\cap\partial B_\delta(x_0)$: $v-g(x_0)\le2M\le C_1W^+$.

So $v\le g(x_0)+\varepsilon+C_1W^+$ on $\partial(\Omega\cap B_\delta(x_0))$. The left side is $C^0$-subharmonic, the right side is superharmonic, and both are continuous on the closure. Their difference satisfies the sub-mean value inequality, so by the maximum principle the inequality holds in $\Omega\cap B_\delta(x_0)$ (Han–Lin, Lemma 6.2). Taking the supremum over $v\in\mathcal A$,
$$u\le g(x_0)+\varepsilon+C_1W^+\qquad\text{in }\Omega\cap B_\delta(x_0).$$
This half is local: it uses $W^+$ only on $\overline{\Omega\cap B_\delta(x_0)}$.

**Lower bound — membership in $\mathcal A$.** A lower bound for a supremum comes from exhibiting one member. Let $m':=\min_{\partial\Omega\setminus B_\delta(x_0)}(-W^-)>0$, $C_2:=2M/m'$ and
$$\underline w:=g(x_0)-\varepsilon+C_2W^- .$$
Then $\underline w\in C(\overline\Omega)$ is $C^0$-subharmonic in $\Omega$. On $\partial\Omega\cap B_\delta(x_0)$, $\underline w\le g(x_0)-\varepsilon\le g$. On $\partial\Omega\setminus B_\delta(x_0)$, $\underline w\le g(x_0)-2M\le-M\le g$. Hence $\underline w\in\mathcal A$, and therefore
$$g(x_0)-\varepsilon+C_2W^-\le u\qquad\text{in all of }\Omega .$$
This half is global: it needs $W^-$ on the whole of $\overline\Omega$. A local barrier must first be extended, as in the next lemma. $\blacksquare$

This is again the proof of Gilbarg–Trudinger's Lemma 2.13 and Han–Lin's Lemma 6.5, written with $\varepsilon$ and $\delta$.

### Local barriers, and an irregular point

> [!lem] Lemma — local barriers suffice
> $x_0\in\partial\Omega$ is regular **iff** there is a local barrier at $x_0$.

> [!proof]- Proof
> ($\Rightarrow$) Trivial.
>
> ($\Leftarrow$) Let $W^+$ be a local barrier on $B_\rho(x_0)\cap\Omega$, and $m:=\inf_{\partial B_\rho(x_0)\cap\Omega}W^+$. Then $m>0$, because $W^+>0$ on the compact set $\partial B_\rho(x_0)\cap\overline\Omega$, which does not contain $x_0$. Fix $M>0$ and set
> $$\tilde W^+:=\begin{cases}\min\big(M,\ \tfrac Mm W^+\big)&\text{in }B_\rho(x_0)\cap\overline\Omega,\\[2pt] M&\text{elsewhere in }\overline\Omega .\end{cases}$$
> Inside the ball, $\tilde W^+$ is a minimum of two superharmonic functions. On $\partial B_\rho(x_0)$ it equals $M$, since $\tfrac Mm W^+\ge M$ there. Outside it is the constant $M$. Hence $\tilde W^+$ is continuous. It is superharmonic across the sphere because it attains its maximum value $M$ there, so the mean value inequality holds at those points trivially. Also $\tilde W^+(x_0)=0$ and $\tilde W^+>0$ elsewhere: a global barrier. Symmetrically, $\tilde W^-=\max\big(-M,\tfrac Mm W^-\big)$ extends a local subharmonic $W^-$. $\blacksquare$
>
> Gilbarg–Trudinger (p.25) make the same construction with $M=m$ and with $m:=\inf_{N\setminus B}w$ taken over a whole annulus $N\setminus B$ rather than a sphere: $\bar w=\min(m,w)$ in $\overline\Omega\cap B$ and $\bar w=m$ in $\overline\Omega\setminus B$. With the annulus, superharmonicity across $\partial B$ follows directly from the finite-minimum property. Either choice works.

**An irregular point.** In $\mathbb R^3$, at the tip $x_0$ of a sufficiently sharp inward **cusp**, different level sets of the potential meet each other at $x_0$: level sets at every height, down to $u=10^{-10}$, reach the tip, so $u$ has no limit there.

> [!rmk] Which cusps are irregular
> Irregularity depends on dimension and on how thin the complement is near $x_0$.
> - **Zaremba**: in $\mathbb R^n$, $n\ge2$, the centre of a punctured ball is irregular. With $g=0$ on $|x|=1$ and $g(0)=1$, the Perron function is $u\equiv0$.
> - **Lebesgue's example**: in $\mathbb R^3$, the tip of a sufficiently sharp inward cusp is irregular (Gilbarg–Trudinger, p.27).
> - In $\mathbb R^2$ no cusp is irregular. With polar coordinates $(r,\theta)$ centred at $z_0$, suppose a single-valued branch of $\theta$ exists in $\Omega\cap N$ for a neighbourhood $N$. Then
> $$w=-\operatorname{Re}\frac{1}{\log z}=-\frac{\log r}{\log^2r+\theta^2}$$
> is a weak local barrier at $z_0$ (Gilbarg–Trudinger, p.26). This applies, for example, when $z_0$ is the endpoint of an arc lying outside $\Omega$. Hence the planar Dirichlet problem is solvable whenever every component of the complement of $\Omega$ is more than a single point.
>
> In general, **Wiener's criterion** characterizes regular points by the divergence of a series of capacities of $\Omega^c$ near $x_0$.

---

## 6. Which points are regular: exterior sphere and exterior cone

> [!def] Exterior sphere condition
> 1. $\Omega$ satisfies the **exterior sphere condition** if for every $x_0\in\partial\Omega$ there are $\rho>0$ and $y_0\in\Omega^c$ with
> $$B_\rho(y_0)\subset\Omega^c,\qquad\overline{B_\rho(y_0)}\cap\overline\Omega=\{x_0\}.$$
> 2. It satisfies the **uniform** exterior sphere condition if $\rho$ can be chosen independent of $x_0$.

**Example.** If $\Omega$ is a bounded open domain with $\partial\Omega\in C^2$, then $\Omega$ satisfies the uniform exterior sphere condition. ($C^{1,1}$ suffices.)

> [!lem] Lemma — exterior sphere $\Rightarrow$ regular
> If $\Omega$ satisfies the exterior sphere condition at $x_0\in\partial\Omega$, then $x_0$ is regular.

> [!proof]- Proof
> Take $R>0$ and $y_0$ with $B_R(y_0)\subset\Omega^c$ and $\overline{B_R(y_0)}\cap\overline\Omega=\{x_0\}$, so that $|x-y_0|>R$ on $\overline\Omega\setminus\{x_0\}$. Set
> $$w(x):=\begin{cases}R^{2-n}-|x-y_0|^{2-n}, & n\ge3,\\[2pt] \log\dfrac{|x-y_0|}{R}, & n=2.\end{cases}$$
> Then $w$ is harmonic in $\Omega$, since $y_0\notin\overline\Omega$, and $w(x_0)=0$ and $w>0$ on $\overline\Omega\setminus\{x_0\}$. So $w$ is a barrier, and $W^-=-w$ is the subharmonic counterpart. This is formula (2.34) of Gilbarg–Trudinger (p.27). $\blacksquare$
>
> The barrier is the fundamental solution, "cut and flipped": the profile $|x-y_0|^{2-n}$ is cut at the level $R^{2-n}$ and flipped by a minus sign. For $n=2$ the power formula degenerates and $\log$ is used.

![Barrier from an exterior ball](/images/perron/exterior-sphere.svg)

*The barrier $w$ depends only on $|x-y_0|$: its level sets in $\Omega$ are arcs of spheres centred at $y_0$, $w=0$ exactly at the touching point $x_0$, and $w>0$ on the rest of $\overline\Omega$.*

> [!def] Exterior cone condition
> For a unit vector $e$ and $\theta\in(0,\pi/2)$, let
> $$C_{x_0,\theta,e}=\big\{x\ne x_0:\ \langle x-x_0,e\rangle>|x-x_0|\cos\theta\big\}$$
> be the open cone with vertex $x_0$, axis $e$ and half-angle $\theta$. $\partial\Omega$ satisfies the **exterior cone condition** at $x_0$ if for some such cone and some $\rho>0$
> $$\overline{C_{x_0,\theta,e}}\cap\overline{B_\rho(x_0)}\cap\overline\Omega=\{x_0\};$$
> in particular $C_{x_0,\theta,e}\cap B_\rho(x_0)\subset\Omega^c$. Gilbarg–Trudinger (Problem 2.12, p.29) say the same with a **finite** right circular cone $K$ with vertex $x_0$ and $\overline K\cap\overline\Omega=\{x_0\}$.
>
> An exterior ball contains such a cone, so this condition is weaker than the exterior sphere condition. It holds, for instance, at the re-entrant corner of an L-shaped domain, where no exterior ball exists, and on any Lipschitz boundary.

> [!exercise] Exterior cone $\Rightarrow$ regular
> If $\partial\Omega$ satisfies the exterior cone condition at $x_0\in\partial\Omega$, then $x_0$ is a regular boundary point.
>
> **Hint:** try $r^\alpha Y(\theta)$ with $r=|x-x_0|$ and $\theta=\dfrac{x-x_0}{|x-x_0|}$ — an eigenvalue problem on the sphere.

This is Gilbarg–Trudinger's Problem 2.12 (p.29), with the same hint: a local barrier of the form $w=r^\lambda f(\theta)$. It is not worked out here.

> [!rmk] A sign to watch in Han–Lin (pp.129–130)
> Han–Lin take $w_{x_0}(x)=\Gamma(x-y_0)-\Gamma(x_0-y_0)$ as the barrier of Lemma 6.5, which must be subharmonic and **negative** on $\partial\Omega\setminus\{x_0\}$. But their fundamental solution (§1.3, p.8) is $\Gamma(a,x)=\frac{1}{\omega_n(2-n)}|a-x|^{2-n}$ for $n\ge3$ and $\frac{1}{2\pi}\log|a-x|$ for $n=2$, which **increases** with $|a-x|$. So the printed $w_{x_0}$ is positive on $\overline\Omega\setminus\{x_0\}$. With their $\Gamma$, the barrier of Lemma 6.5 is $\Gamma(x_0-y_0)-\Gamma(x-y_0)$, which is $-w$ for the $w$ of the exterior-sphere proof in §8, up to a positive factor. The printed formula is right if $\Gamma$ means the positive, decreasing fundamental solution of $-\Delta$, as in Evans.

### Barriers and Hopf's lemma

The exterior ball gives a harmonic function that vanishes at $x_0$ and is positive on the rest of $\overline\Omega$. Hopf's lemma (Evans §6.4.2) uses an **interior** ball to give a comparison function that controls the normal derivative at $x_0$. Both turn a ball touching $\partial\Omega$ at one point into a quantitative boundary statement, via an explicit radial (sub)harmonic function.

---

## 7. The main theorem, assembled

> [!thm] Main theorem (solvability of the Dirichlet problem)
> Let $\Omega$ be bounded. If every point of $\partial\Omega$ is regular — in particular, if $\Omega$ satisfies the exterior sphere condition, e.g. $\partial\Omega\in C^2$ — then for every $g\in C(\partial\Omega)$ the Perron function is the unique $u\in C^2(\Omega)\cap C(\overline\Omega)$ solving $(\ast)$.
>
> Conversely, if $(\ast)$ is solvable for every continuous $g$, then every boundary point is regular.

> [!proof]- Proof
> **Existence.** By Theorem A (§4), $u$ is harmonic in $\Omega$. By Theorem B (§5), $u(x)\to g(x_0)$ as $x\to x_0$ for every regular $x_0\in\partial\Omega$; if all boundary points are regular, setting $u:=g$ on $\partial\Omega$ gives $u\in C(\overline\Omega)$ solving $(\ast)$. Under the exterior sphere condition every boundary point is regular by the lemma of §6.
>
> **Uniqueness.** The difference of two solutions is harmonic in $\Omega$, continuous on $\overline\Omega$ and zero on $\partial\Omega$, hence zero by the maximum principle.
>
> **Converse.** Fix $x_0\in\partial\Omega$ and let $w$ solve $(\ast)$ with $g(x)=|x-x_0|$. Then $w$ is harmonic, $w(x_0)=0$, and $w>0$ on $\overline\Omega\setminus\{x_0\}$: on $\partial\Omega\setminus\{x_0\}$ because $g>0$ there, and in $\Omega$ by the strong maximum principle, since $w\ge0$ and $w\not\equiv0$. So $w$ is a barrier at $x_0$ (Gilbarg–Trudinger, Theorem 2.14, p.26). $\blacksquare$

---

## 8. Related topics

Neither is needed for the main theorem. §8.1 shows why Perron's method survives in the fully nonlinear setting; §8.2 is the same "extremal sub/supersolution" idea for the obstacle problem.

### 8.1 Perron's method and viscosity solutions

Think of a convex curve touched from above, at one point, by a parabola: $u''\ge0$ "in a weak sense". Instead of differentiating $u$, test it against smooth functions that touch it.

> [!def] Viscosity sub- and supersolutions of $\Delta u=0$
> 1. $u\in\mathrm{USC}(\Omega)$ is a **viscosity subsolution** if for every $x_0\in\Omega$ and every $\varphi\in C^2$ with
> $$u(x)-\varphi(x)\ \le\ u(x_0)-\varphi(x_0)=0\quad\text{near }x_0$$
> (that is, $\varphi$ touches $u$ from above at $x_0$), we have $\Delta\varphi(x_0)\ge0$.
> 2. $u\in\mathrm{LSC}(\Omega)$ is a **viscosity supersolution** if for every $x_0$ and every $\varphi\in C^2$ touching $u$ from below at $x_0$, we have $\Delta\varphi(x_0)\le0$. Equivalently, $-u$ is a viscosity subsolution.
> 3. $u\in C(\Omega)$ is a **viscosity solution** if it is a viscosity subsolution **and** a viscosity supersolution.

**Why this is the right notion.** If $u\in C^2$ and $\varphi$ touches $u$ from above at $x_0$, then $\varphi-u$ has a local minimum at $x_0$, so $\Delta\varphi(x_0)\ge\Delta u(x_0)$. Hence every classical subharmonic function is a viscosity subsolution. The definition moves the derivatives onto $\varphi$, as the $H^1$ weak formulation moves them onto test functions — but through a pointwise inequality instead of integration by parts. For continuous $u$ and the Laplacian, viscosity subsolutions are exactly the $C^0$-subharmonic functions of §2. Gilbarg–Trudinger's Epilogue (p.507) defines viscosity sub- and supersolutions this way, touching globally rather than near $x_0$, and notes that for linear equations the notion coincides with their comparison definition (§2.8, §6.3). Consequently a continuous viscosity solution of $\Delta u=0$ is $C^0$-harmonic, hence classically harmonic (§3A; Gilbarg–Trudinger, Theorem 2.7). Han–Lin (Definition 5.1, p.100) and Caffarelli–Cabré (Definition 2.3, p.12) give the same touching definition, but for **continuous** $u$ only. Caffarelli–Cabré add (p.11) that a continuous function satisfying both conditions for $\Delta$ is harmonic, and leave the proof to the reader. The semicontinuous version above is the setting of Crandall–Ishii–Lions' *User's guide*.

> [!lem] Lemma (suprema of viscosity subsolutions)
> Let $u_\alpha$, $\alpha\in I$, be viscosity subsolutions, and suppose $u:=\sup_\alpha u_\alpha$ is locally bounded above. Then its **upper semicontinuous envelope**
> $$u^{\ast}(x)=\limsup_{y\to x}u(y)$$
> is a viscosity subsolution (see Crandall–Ishii–Lions, *User's guide*, §4). For finitely many $u_\alpha$ no envelope is needed: $u$ itself is a viscosity subsolution; for two continuous subsolutions this is Caffarelli–Cabré, Proposition 2.7 (p.14).

The envelope cannot be dropped, since $u$ itself need not be upper semicontinuous: the family $\max(-1,\varepsilon\log|x|)$ of §2 consists of viscosity subsolutions, its supremum is not upper semicontinuous at $0$, and $u^{\ast}\equiv0$.

This stability under suprema is why Perron's method carries over to viscosity solutions of fully nonlinear equations: Ishii showed this, using comparison principles (Gilbarg–Trudinger, Epilogue, p.507; Caffarelli–Cabré, Notes to Chapter 5, p.49).

#### Three notions of weak solution

| notion | test object | passes to limits under |
|---|---|---|
| $H^1$-weak | $v\in H^1_0$, after integrating by parts | weak convergence, energy bounds |
| comparison / Perron | harmonic functions on balls | suprema, local uniform limits |
| viscosity | $C^2$ functions touching at a point | suprema and infima (via envelopes), uniform limits |

For the Laplacian all three give classical harmonic functions in the interior. They differ in what survives limits. Integration by parts needs divergence structure; touching needs none. That is why viscosity solutions are the natural notion for fully nonlinear equations, and why Perron's method transfers there.

### 8.2 Perron's method for the obstacle problem

One can describe the solution $u$ of the obstacle problem (energy $\frac12\int_\Omega|\nabla v|^2$ over $K=\{v\in H^1_0(\Omega):v\ge\varphi\}$) as the smallest super-solution lying above $\varphi$:
$$
u(x)=\inf\big\{v(x): -\Delta v\ge0\text{ in }\Omega,\ v\ge\varphi\text{ in }\Omega,\ v=0\text{ on }\partial\Omega\big\}.
$$
This is the Perron/viscosity viewpoint. The pointwise infimum may need a lower-semicontinuous or superharmonic-envelope interpretation; this is only the idea, not the technical construction.

---

## Exercises for the reader

> [!q] Subharmonic functions
> 1. **Semicontinuity.** Prove the maximum principle for upper semicontinuous functions with the sub-mean value inequality. Exactly where does the proof break for lower semicontinuous ones?
> 2. **Comparison $\iff$ mean value inequality.** Prove both directions of the example in §2 for continuous $u$.
> 3. **Viscosity $\iff$ mean value inequality.** For continuous $u$, show that the sub-mean value inequality implies the viscosity subsolution property. The converse is harder.

> [!q] The Perron function
> 1. **The lower bound in the proof of Theorem A.** Where would the proof fail without replacing $v_k$ by $\max(v_k,\min g)$?
> 2. **Harmonic lifting.** Prove that the lifting $V$ of a $C^0$-subharmonic $v$ is $C^0$-subharmonic in $\Omega$, including at points of $\partial B$.

> [!q] Boundary values
> 1. **Boundary values.** Which boundary points are regular? Compare with the exterior sphere and exterior cone conditions of §6.
> 2. **The asymmetry in the barrier lemma.** Why can the lower bound in (Q) not be proved by comparison on $B_\delta(x_0)\cap\Omega$? What would one need to know about $u$ on $\partial\Omega\cap B_\delta(x_0)$?
> 3. **Zaremba.** On $B_1(0)\setminus\{0\}$, with $g=0$ on $|x|=1$ and $g(0)=1$, why is the Perron function $\equiv0$? (A bounded harmonic function has a removable isolated singularity.)
> 4. **Two dimensions.** Why does no inward cusp in $\mathbb R^2$ produce an irregular point? Try to write down a barrier at the tip of a slit.
> 5. **Exterior cone.** On which part of the sphere does $Y$ live, and what boundary condition should it satisfy there?

---

## References

- D. Gilbarg, N. S. Trudinger, *Elliptic Partial Differential Equations of Second Order*, Springer (Classics in Mathematics), §2.8 and the Epilogue.
- Q. Han, F. Lin, *Elliptic Partial Differential Equations*, 2nd ed., AMS Courant Lecture Notes 1, 2011, §6.1 and §5.
- L. A. Caffarelli, X. Cabré, *Fully Nonlinear Elliptic Equations*, AMS Colloquium Publications 43, 1995, Ch. 2.
- L. C. Evans, *Partial Differential Equations*, 2nd ed., AMS, 2010, §2.2 (background).
- M. G. Crandall, H. Ishii, P.-L. Lions, "User's guide to viscosity solutions of second order partial differential equations", *Bull. AMS* 27 (1992), 1–67. [arXiv:math/9207212](https://arxiv.org/abs/math/9207212)
- O. Perron, "Eine neue Behandlung der ersten Randwertaufgabe für $\Delta u=0$", *Math. Z.* 18 (1923), 42–54.
