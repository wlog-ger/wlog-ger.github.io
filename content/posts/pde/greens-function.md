---
title: "Green's functions and Poisson's formula (English)"
date: 2026-12-06
description: "On a half-space and on a ball the Dirichlet problem can be solved by an explicit formula. A reflection and an inversion are all it takes."
tags: ["PDE", "harmonic function", "Green's function"]
lang: en
toc: true
draft: false
---

[한국어로 읽기](/posts/pde/greens-function-ko/)

This is a companion to [Perron's method](/posts/pde/perrons-method/), expanding tool ① there: on a few **explicit domains** the Dirichlet problem for the Laplacian has a closed-form solution. Perron's method needs exactly one such domain, the ball, because every harmonic lifting solves a Dirichlet problem on a small ball. The presentation follows Evans, *Partial Differential Equations* (2nd ed.), §2.2.1 and §2.2.4; equation and theorem numbers in parentheses are Evans's.

> [!abstract] Roadmap
> - §1: the fundamental solution $\Phi$.
> - §2: Green's representation formula on a general domain, and why one needs a *corrector*.
> - §3: the half-space, by reflection.
> - §4: the ball, by inversion through the sphere.
> - §5: what Perron's method takes from this — and Harnack's inequality for free.

---

## 1. The fundamental solution

Write $\alpha(n)$ for the volume of the unit ball in $\mathbb R^n$, so that $n\alpha(n)$ is the surface area of the unit sphere.

> [!def] Fundamental solution — Evans (6), p.22
> For $x\in\mathbb R^n$, $x\ne0$,
> $$\Phi(x):=\begin{cases}-\dfrac{1}{2\pi}\log|x| & (n=2),\\[6pt] \dfrac{1}{n(n-2)\alpha(n)}\dfrac{1}{|x|^{n-2}} & (n\ge3).\end{cases}$$

$\Phi$ is radial and harmonic away from $0$. The constants are chosen so that $-\Delta\Phi=\delta_0$ in the sense of distributions; concretely, the flux of $-D\Phi$ through every sphere $\partial B(0,\varepsilon)$ is $1$:
$$-\int_{\partial B(0,\varepsilon)}D\Phi\cdot\frac{x}{|x|}\,dS=1 .$$
Two features drive everything below: $\Phi$ is singular only at one point, and $\Phi(y-x)$ is harmonic in $y$ for $y\ne x$.

---

## 2. Green's representation formula

Let $U\subset\mathbb R^n$ be open and bounded with $C^1$ boundary, and consider
$$
\tag{29}
\begin{cases}-\Delta u=f & \text{in }U,\\ u=g & \text{on }\partial U.\end{cases}
$$

**Step 1: a formula with too much information.** Fix $x\in U$ and $u\in C^2(\overline U)$. Apply Green's second identity to $u(y)$ and $\Phi(y-x)$ on $V_\varepsilon:=U\setminus B(x,\varepsilon)$, where both are smooth. As $\varepsilon\to0$ the small sphere $\partial B(x,\varepsilon)$ contributes exactly $u(x)$: the term with $\partial u/\partial\nu$ is $O(\varepsilon^{n-1}\max_{\partial B(0,\varepsilon)}|\Phi|)=o(1)$, and the term with $\partial\Phi/\partial\nu$ is the average of $u$ over the sphere. The result is
$$
\tag{25}
u(x)=\int_{\partial U}\Big[\Phi(y-x)\frac{\partial u}{\partial\nu}(y)-u(y)\frac{\partial\Phi}{\partial\nu}(y-x)\Big]dS(y)-\int_U\Phi(y-x)\,\Delta u(y)\,dy .
$$
This holds for every $u\in C^2(\overline U)$, but it is not yet a solution formula for (29): it needs $\partial u/\partial\nu$ on $\partial U$, which the problem does not give.

**Step 2: remove the normal derivative with a corrector.** For fixed $x$, let $\phi^x$ solve
$$
\tag{26}
\begin{cases}\Delta\phi^x=0 & \text{in }U,\\ \phi^x(y)=\Phi(y-x) & \text{on }\partial U.\end{cases}
$$
Green's identity for $u$ and $\phi^x$ (no singularity this time) gives an expression for $-\int_U\phi^x\Delta u$ whose boundary term contains $\phi^x\,\partial u/\partial\nu=\Phi(y-x)\,\partial u/\partial\nu$. Adding it to (25), the two $\partial u/\partial\nu$ terms cancel.

> [!def] Green's function — Evans p.34
> $$G(x,y):=\Phi(y-x)-\phi^x(y)\qquad(x,y\in U,\ x\ne y).$$

> [!thm] Representation formula — Evans Thm 12, p.35
> If $u\in C^2(\overline U)$ solves (29), then
> $$
> \tag{30}
> u(x)=-\int_{\partial U}g(y)\,\frac{\partial G}{\partial\nu}(x,y)\,dS(y)+\int_U f(y)\,G(x,y)\,dy\qquad(x\in U),
> $$
> where $\frac{\partial G}{\partial\nu}(x,y)=D_yG(x,y)\cdot\nu(y)$ is the outer normal derivative in $y$.

Formally, for fixed $x$ the Green's function solves $-\Delta_yG(x,\cdot)=\delta_x$ in $U$ and $G(x,\cdot)=0$ on $\partial U$: it is the potential of a unit charge at $x$ in a grounded container $U$.

> [!thm] Symmetry of Green's function — Evans Thm 13, p.35
> $G(x,y)=G(y,x)$ for all $x,y\in U$, $x\ne y$.

> [!proof]- Proof idea
> Put $v(z)=G(x,z)$ and $w(z)=G(y,z)$. Both are harmonic away from their poles and vanish on $\partial U$. Green's identity on $U$ minus two small balls around $x$ and $y$ leaves only the two small spheres. As $\varepsilon\to0$, the sphere around $x$ returns $w(x)$ — the singular part $\Phi(z-x)$ of $v$ acts as a point evaluation — and the sphere around $y$ returns $v(y)$. Hence $G(y,x)=w(x)=v(y)=G(x,y)$. $\blacksquare$

**The catch.** Theorem 12 *assumes* a solution and *assumes* a corrector. Finding $\phi^x$ means solving a Dirichlet problem of the same kind, so on a general domain nothing has been gained. The point is that on a half-space and on a ball, $\phi^x$ can be written down by a geometric trick: move the singularity outside $U$ so that it is invisible inside, but still matches $\Phi(y-x)$ on $\partial U$.

---

## 3. The half-space: reflection

Let $\mathbb R^n_+=\{x=(x_1,\dots,x_n):x_n>0\}$. This domain is unbounded, so §2 does not apply as stated; we use it as a guide and then verify the result directly (Theorem 14).

**The trick.** Reflect $x$ across the boundary plane: $\tilde x:=(x_1,\dots,x_{n-1},-x_n)$. Since $\tilde x\notin\mathbb R^n_+$, the function $\phi^x(y):=\Phi(y-\tilde x)$ is harmonic in $\mathbb R^n_+$, and for $y\in\partial\mathbb R^n_+$ we have $|y-\tilde x|=|y-x|$, so $\phi^x=\Phi(y-x)$ there. That is (26).

> [!def] Green's function of the half-space — Evans p.37
> $$G(x,y):=\Phi(y-x)-\Phi(y-\tilde x)\qquad(x,y\in\mathbb R^n_+,\ x\ne y).$$

**The kernel.** The outer normal on $\partial\mathbb R^n_+$ is $-e_n$. From $D_{y_n}\Phi(y-x)=-\dfrac{1}{n\alpha(n)}\dfrac{y_n-x_n}{|y-x|^n}$ (valid for all $n\ge2$) and $|y-\tilde x|=|y-x|$ on the boundary,
$$\frac{\partial G}{\partial\nu}(x,y)=-G_{y_n}(x,y)=-\frac{2x_n}{n\alpha(n)}\frac{1}{|x-y|^n}\qquad(y\in\partial\mathbb R^n_+).$$
Plugging into (30) with $f=0$ suggests

> [!def] Poisson's kernel and Poisson's formula for $\mathbb R^n_+$ — Evans (33), p.37
> $$K(x,y):=\frac{2x_n}{n\alpha(n)}\frac{1}{|x-y|^n}\quad(x\in\mathbb R^n_+,\ y\in\partial\mathbb R^n_+),\qquad u(x)=\int_{\partial\mathbb R^n_+}K(x,y)\,g(y)\,dy .$$

> [!thm] Poisson's formula for the half-space — Evans Thm 14, p.37
> Let $g\in C(\mathbb R^{n-1})\cap L^\infty(\mathbb R^{n-1})$ and define $u$ by Poisson's formula. Then
> 1. $u\in C^\infty(\mathbb R^n_+)\cap L^\infty(\mathbb R^n_+)$,
> 2. $\Delta u=0$ in $\mathbb R^n_+$,
> 3. $\displaystyle\lim_{x\to x^0,\ x\in\mathbb R^n_+}u(x)=g(x^0)$ for every $x^0\in\partial\mathbb R^n_+$.

> [!proof]- Proof
> **Harmonic in $x$.** $y\mapsto G(x,y)$ is harmonic for $y\ne x$; by symmetry so is $x\mapsto G(x,y)$, hence also $x\mapsto K(x,y)=-\partial G/\partial y_n$ for $x\in\mathbb R^n_+$, $y\in\partial\mathbb R^n_+$. Differentiating under the integral gives $u\in C^\infty$ and $\Delta u=0$.
>
> **Total mass one.** For every $x\in\mathbb R^n_+$,
> $$
> \tag{34}
> \int_{\partial\mathbb R^n_+}K(x,y)\,dy=1 .
> $$
> (Evans omits the computation. Write $y=(x'+x_nz,0)$ with $z\in\mathbb R^{n-1}$; then the integral becomes $\frac{2}{n\alpha(n)}\int_{\mathbb R^{n-1}}(1+|z|^2)^{-n/2}\,dz$, and $\int_{\mathbb R^{n-1}}(1+|z|^2)^{-n/2}dz=\pi^{n/2}/\Gamma(n/2)=\tfrac12 n\alpha(n)$.) In particular $|u|\le\lVert g\rVert_{L^\infty}$.
>
> **Boundary values.** Fix $x^0\in\partial\mathbb R^n_+$ and $\varepsilon>0$, and pick $\delta$ with $|g(y)-g(x^0)|<\varepsilon$ for $|y-x^0|<\delta$. By (34),
> $$|u(x)-g(x^0)|\le\int_{\partial\mathbb R^n_+}K(x,y)\,|g(y)-g(x^0)|\,dy=I+J,$$
> split into $|y-x^0|<\delta$ and $|y-x^0|\ge\delta$. Then $I\le\varepsilon$ by (34). For $J$, if $|x-x^0|<\delta/2$ and $|y-x^0|\ge\delta$, then $|y-x|\ge\tfrac12|y-x^0|$, so
> $$J\le2\lVert g\rVert_{L^\infty}\frac{2^{n+1}x_n}{n\alpha(n)}\int_{|y-x^0|\ge\delta}|y-x^0|^{-n}\,dy\ \longrightarrow\ 0\qquad(x_n\to0^+),$$
> since the last integral is finite. Hence $|u(x)-g(x^0)|\le2\varepsilon$ for $x$ close to $x^0$. $\blacksquare$

The proof is the template for every "approximate identity" argument: the kernel is positive, has total mass one, and concentrates at $x^0$ as $x\to x^0$.

---

## 4. The ball: inversion through the sphere

For the unit ball $U=B^0(0,1)$ the reflection is replaced by **inversion**: for $x\ne0$,
$$\tilde x:=\frac{x}{|x|^2}$$
is the point dual to $x$ with respect to $\partial B(0,1)$. If $x\in B^0(0,1)$, then $\tilde x$ lies outside the closed ball.

**The corrector.** Take $n\ge3$ first. $y\mapsto\Phi(y-\tilde x)$ is harmonic for $y\ne\tilde x$, and so is any constant multiple; set
$$
\tag{39}
\phi^x(y):=\Phi\big(|x|(y-\tilde x)\big)=|x|^{2-n}\,\Phi(y-\tilde x),
$$
harmonic in $U$. The scaling factor $|x|$ is chosen to make the boundary values right: for $|y|=1$,
$$|x|^2|y-\tilde x|^2=|x|^2-2\,y\cdot x+1=|x-y|^2,$$
so $|x|\,|y-\tilde x|=|x-y|$ and $\phi^x(y)=\Phi(y-x)$ on $\partial B(0,1)$ — this is (40), i.e. (26). The same formula works for $n=2$, where the factor $|x|$ inside the logarithm only adds a constant in $y$.

> [!def] Green's function of the unit ball — Evans (41), p.40
> $$G(x,y):=\Phi(y-x)-\Phi\big(|x|(y-\tilde x)\big)\qquad(x,y\in B(0,1),\ x\ne y).$$

**The kernel.** On $|y|=1$ the outer normal is $\nu=y$. A direct computation of $\sum_iy_iG_{y_i}$ gives
$$\frac{\partial G}{\partial\nu}(x,y)=-\frac{1}{n\alpha(n)}\frac{1-|x|^2}{|x-y|^n}\qquad(|y|=1),$$
so (30) with $f=0$ yields $u(x)=\dfrac{1-|x|^2}{n\alpha(n)}\displaystyle\int_{\partial B(0,1)}\dfrac{g(y)}{|x-y|^n}\,dS(y)$. Rescaling, $\tilde u(x)=u(rx)$, moves this to the ball of radius $r$:

> [!def] Poisson's kernel and Poisson's formula for $B(0,r)$ — Evans (45), p.41
> $$K(x,y):=\frac{r^2-|x|^2}{n\alpha(n)\,r}\frac{1}{|x-y|^n}\quad(x\in B^0(0,r),\ y\in\partial B(0,r)),\qquad u(x)=\int_{\partial B(0,r)}K(x,y)\,g(y)\,dS(y).$$

> [!thm] Poisson's formula for the ball — Evans Thm 15, p.41
> Let $g\in C(\partial B(0,r))$ and define $u$ by Poisson's formula. Then
> 1. $u\in C^\infty(B^0(0,r))$,
> 2. $\Delta u=0$ in $B^0(0,r)$,
> 3. $\displaystyle\lim_{x\to x^0,\ x\in B^0(0,r)}u(x)=g(x^0)$ for every $x^0\in\partial B(0,r)$.

> [!proof]- Proof sketch
> Evans leaves this as an exercise; the proof of Theorem 14 goes through with two changes. Harmonicity in $x$ again follows from the symmetry of $G$ (or by computing $\Delta_xK=0$ directly). Total mass one, $\int_{\partial B(0,r)}K(x,y)\,dS(y)=1$, follows from the representation formula applied to the solution $u\equiv1$ of the problem with $g\equiv1$. The boundary limit is the same near/far splitting, now using $r^2-|x|^2\to0$ as $x\to x^0$ in place of $x_n\to0^+$. $\blacksquare$

> [!rmk] A small erratum
> In the first printing of Evans, the boundary condition in (42) on p.40 reads "$u=g$ in $\partial B(0,1)$"; it should be "on $\partial B(0,1)$".

---

## 5. What Perron's method takes from this

**Solvability on balls.** Theorem 15 says the Dirichlet problem on a ball is solvable for every *continuous* boundary datum, with an explicit solution. That is exactly what the harmonic lifting needs: replace a subharmonic $v$ on a ball by the Poisson integral of $v|_{\partial B}$. It is also what proves that a continuous function with the mean value property is harmonic: compare it on a ball with the Poisson integral of its own boundary values.

**The kernel is not translation invariant.** $K(x,y)$ depends on $|x|$ (or on $x_n$), not only on $x-y$. On $\mathbb R^n$ the solution of $-\Delta u=f$ is a convolution $\Phi\ast f$; a boundary breaks translation invariance, and the corrector is the price.

**Harnack's inequality, explicitly.** Let $u\ge0$ be harmonic in $B^0(0,r)$ and continuous up to the boundary. On $\partial B(0,r)$ we have $r-|x|\le|x-y|\le r+|x|$, and by the mean value property $\int_{\partial B(0,r)}u\,dS=n\alpha(n)r^{n-1}u(0)$. Inserting these bounds into Poisson's formula gives
$$\frac{r^{n-2}(r-|x|)}{(r+|x|)^{n-1}}\,u(0)\ \le\ u(x)\ \le\ \frac{r^{n-2}(r+|x|)}{(r-|x|)^{n-1}}\,u(0).$$
On $B(0,r/2)$ the two factors are bounded above and below by constants depending only on $n$, so $\sup_{B(0,r/2)}u\le C(n)\inf_{B(0,r/2)}u$ — tool ② of Perron's method, with explicit constants.

---

## Exercises for the reader

> [!q] Green's functions
> 1. **Symmetry, by hand.** Check $G(x,y)=G(y,x)$ directly for the half-space and for the unit ball. (For the ball, show $|x|\,|y-\tilde x|=|y|\,|x-\tilde y|$.)
> 2. **Two dimensions.** Write out the Green's function of the unit disk for $n=2$ and check that the constant coming from $\log|x|$ does not matter.
> 3. **Total mass.** Verify $\int_{\mathbb R^{n-1}}(1+|z|^2)^{-n/2}\,dz=\pi^{n/2}/\Gamma(n/2)$ using polar coordinates and a Beta integral.
> 4. **Theorem 15.** Write out the boundary-limit step for the ball in full.
> 5. **Two reflections.** For the quarter-plane $\{x_1>0,\ x_2>0\}\subset\mathbb R^2$, use three image points to write down the Green's function.

---

## References

- L. C. Evans, *Partial Differential Equations*, 2nd ed., AMS, 2010, §2.2.1 (fundamental solution, pp.21–22) and §2.2.4 (Green's function, pp.33–41).
- D. Gilbarg, N. S. Trudinger, *Elliptic Partial Differential Equations of Second Order*, Springer (Classics in Mathematics), §2.4–2.5 (Green's representation formula; the Poisson integral, Theorem 2.6).
