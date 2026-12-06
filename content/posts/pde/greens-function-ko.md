---
title: "Green's function과 Poisson's formula (한국어)"
date: 2026-12-06
description: "Half-space와 ball에서는 Dirichlet problem의 해를 식으로 바로 쓸 수 있다. 필요한 건 반사와 inversion 하나씩뿐이다."
tags: ["PDE", "harmonic function", "Green's function"]
toc: true
draft: false
---

[Read in English](/posts/pde/greens-function/)

[Perron's method](/posts/pde/perrons-method-ko/) 글의 도구 ①을 자세히 풀어 쓴 짝꿍 글이에요. 몇몇 **명시적인 domain**에서는 Laplacian의 Dirichlet problem의 해를 닫힌 식으로 쓸 수 있어요. Perron's method에 필요한 건 그중 딱 하나, ball이에요. Harmonic lifting을 할 때마다 작은 공 위에서 Dirichlet problem을 풀어야 하거든요. 내용은 Evans, *Partial Differential Equations* (2nd ed.) §2.2.1과 §2.2.4를 따랐고, 괄호 안의 식 번호와 정리 번호는 Evans의 것이에요.

> [!abstract] 글의 흐름
> - §1: fundamental solution $\Phi$.
> - §2: 일반 domain에서의 Green's representation formula, 그리고 왜 *corrector*가 필요한지.
> - §3: half-space — 반사로.
> - §4: ball — 구면에 대한 inversion으로.
> - §5: Perron's method가 여기서 가져가는 것, 그리고 덤으로 얻는 Harnack's inequality.

---

## 1. Fundamental solution

$\alpha(n)$을 $\mathbb R^n$의 unit ball의 부피라고 해요. 그러면 $n\alpha(n)$은 unit sphere의 겉넓이예요.

> [!def] Fundamental solution — Evans (6), p.22
> $x\in\mathbb R^n$, $x\ne0$에 대해
> $$\Phi(x):=\begin{cases}-\dfrac{1}{2\pi}\log|x| & (n=2),\\[6pt] \dfrac{1}{n(n-2)\alpha(n)}\dfrac{1}{|x|^{n-2}} & (n\ge3).\end{cases}$$

$\Phi$는 radial이고 $0$이 아닌 곳에서 harmonic이에요. 상수는 distribution의 의미로 $-\Delta\Phi=\delta_0$가 되도록 고른 거예요. 구체적으로는 모든 구면 $\partial B(0,\varepsilon)$을 지나는 $-D\Phi$의 flux가 $1$이에요.
$$-\int_{\partial B(0,\varepsilon)}D\Phi\cdot\frac{x}{|x|}\,dS=1 .$$
아래의 모든 것은 두 가지 성질에서 나와요. $\Phi$는 한 점에서만 singular하고, $\Phi(y-x)$는 $y\ne x$에서 $y$에 대해 harmonic이에요.

---

## 2. Green's representation formula

$U\subset\mathbb R^n$를 $C^1$ boundary를 갖는 bounded open set이라 하고, 다음 문제를 생각해요.
$$
\tag{29}
\begin{cases}-\Delta u=f & \text{in }U,\\ u=g & \text{on }\partial U.\end{cases}
$$

**1단계: 정보가 너무 많은 공식.** $x\in U$와 $u\in C^2(\overline U)$를 고정해요. 둘 다 매끄러운 영역 $V_\varepsilon:=U\setminus B(x,\varepsilon)$에서 $u(y)$와 $\Phi(y-x)$에 Green's second identity를 적용해요. $\varepsilon\to0$이면 작은 구면 $\partial B(x,\varepsilon)$에서 정확히 $u(x)$가 나와요. $\partial u/\partial\nu$가 들어간 항은 $O(\varepsilon^{n-1}\max_{\partial B(0,\varepsilon)}|\Phi|)=o(1)$이고, $\partial\Phi/\partial\nu$가 들어간 항은 구면 위에서 $u$의 평균이거든요. 결과는
$$
\tag{25}
u(x)=\int_{\partial U}\Big[\Phi(y-x)\frac{\partial u}{\partial\nu}(y)-u(y)\frac{\partial\Phi}{\partial\nu}(y-x)\Big]dS(y)-\int_U\Phi(y-x)\,\Delta u(y)\,dy
$$
예요. 이 식은 모든 $u\in C^2(\overline U)$에 대해 성립하지만, 아직 (29)의 해 공식은 아니에요. $\partial U$ 위의 $\partial u/\partial\nu$가 필요한데, 문제에서는 그걸 주지 않거든요.

**2단계: corrector로 normal derivative 없애기.** $x$를 고정하고 $\phi^x$가
$$
\tag{26}
\begin{cases}\Delta\phi^x=0 & \text{in }U,\\ \phi^x(y)=\Phi(y-x) & \text{on }\partial U\end{cases}
$$
를 푼다고 해요. $u$와 $\phi^x$에 Green's identity를 쓰면 (이번엔 singularity가 없어요) $-\int_U\phi^x\Delta u$에 대한 식이 나오는데, 그 boundary term에 $\phi^x\,\partial u/\partial\nu=\Phi(y-x)\,\partial u/\partial\nu$가 들어 있어요. 이걸 (25)에 더하면 두 $\partial u/\partial\nu$ 항이 상쇄돼요.

> [!def] Green's function — Evans p.34
> $$G(x,y):=\Phi(y-x)-\phi^x(y)\qquad(x,y\in U,\ x\ne y).$$

> [!thm] Representation formula — Evans Thm 12, p.35
> $u\in C^2(\overline U)$가 (29)를 풀면
> $$
> \tag{30}
> u(x)=-\int_{\partial U}g(y)\,\frac{\partial G}{\partial\nu}(x,y)\,dS(y)+\int_U f(y)\,G(x,y)\,dy\qquad(x\in U)
> $$
> 예요. 여기서 $\frac{\partial G}{\partial\nu}(x,y)=D_yG(x,y)\cdot\nu(y)$는 $y$에 대한 outer normal derivative예요.

형식적으로, $x$를 고정하면 Green's function은 $U$에서 $-\Delta_yG(x,\cdot)=\delta_x$, $\partial U$에서 $G(x,\cdot)=0$을 풀어요. 접지된 용기 $U$ 안의 점 $x$에 놓인 단위 전하가 만드는 potential이에요.

> [!thm] Symmetry of Green's function — Evans Thm 13, p.35
> 모든 $x,y\in U$, $x\ne y$에 대해 $G(x,y)=G(y,x)$예요.

> [!proof]- 증명 아이디어
> $v(z)=G(x,z)$, $w(z)=G(y,z)$로 둬요. 둘 다 극 바깥에서 harmonic이고 $\partial U$에서 $0$이에요. $U$에서 $x$, $y$ 주변의 작은 공 두 개를 뺀 영역에 Green's identity를 쓰면 작은 구면 두 개만 남아요. $\varepsilon\to0$이면 $x$ 주변 구면에서는 $w(x)$가 나오고 ($v$의 singular part $\Phi(z-x)$가 점에서의 값을 뽑아내요), $y$ 주변 구면에서는 $v(y)$가 나와요. 따라서 $G(y,x)=w(x)=v(y)=G(x,y)$예요. $\blacksquare$

**함정.** Theorem 12는 해가 존재한다고 *가정*하고, corrector가 존재한다고도 *가정*해요. $\phi^x$를 찾는 건 같은 종류의 Dirichlet problem을 푸는 일이라, 일반 domain에서는 얻은 게 없어요. 요점은 half-space와 ball에서는 기하학적인 트릭으로 $\phi^x$를 바로 적을 수 있다는 거예요. Singularity를 $U$ 밖으로 옮겨서 안에서는 보이지 않게 하되, $\partial U$에서는 여전히 $\Phi(y-x)$와 일치하게 만드는 거예요.

---

## 3. Half-space: 반사

$\mathbb R^n_+=\{x=(x_1,\dots,x_n):x_n>0\}$로 둬요. 이 domain은 unbounded라서 §2를 그대로 적용할 수는 없어요. §2를 길잡이로 삼아 공식을 만들고, 그다음 직접 확인할 거예요 (Theorem 14).

**트릭.** $x$를 경계 평면에 대해 반사해요: $\tilde x:=(x_1,\dots,x_{n-1},-x_n)$. $\tilde x\notin\mathbb R^n_+$이므로 $\phi^x(y):=\Phi(y-\tilde x)$는 $\mathbb R^n_+$에서 harmonic이고, $y\in\partial\mathbb R^n_+$이면 $|y-\tilde x|=|y-x|$라서 거기서 $\phi^x=\Phi(y-x)$예요. 이게 (26)이에요.

> [!def] Half-space의 Green's function — Evans p.37
> $$G(x,y):=\Phi(y-x)-\Phi(y-\tilde x)\qquad(x,y\in\mathbb R^n_+,\ x\ne y).$$

**Kernel.** $\partial\mathbb R^n_+$의 outer normal은 $-e_n$이에요. $D_{y_n}\Phi(y-x)=-\dfrac{1}{n\alpha(n)}\dfrac{y_n-x_n}{|y-x|^n}$ (모든 $n\ge2$에서 성립)과 경계에서 $|y-\tilde x|=|y-x|$임을 쓰면
$$\frac{\partial G}{\partial\nu}(x,y)=-G_{y_n}(x,y)=-\frac{2x_n}{n\alpha(n)}\frac{1}{|x-y|^n}\qquad(y\in\partial\mathbb R^n_+)$$
예요. $f=0$으로 (30)에 넣으면 다음이 나와요.

> [!def] $\mathbb R^n_+$의 Poisson's kernel과 Poisson's formula — Evans (33), p.37
> $$K(x,y):=\frac{2x_n}{n\alpha(n)}\frac{1}{|x-y|^n}\quad(x\in\mathbb R^n_+,\ y\in\partial\mathbb R^n_+),\qquad u(x)=\int_{\partial\mathbb R^n_+}K(x,y)\,g(y)\,dy .$$

> [!thm] Poisson's formula for the half-space — Evans Thm 14, p.37
> $g\in C(\mathbb R^{n-1})\cap L^\infty(\mathbb R^{n-1})$이고 $u$를 Poisson's formula로 정의하면
> 1. $u\in C^\infty(\mathbb R^n_+)\cap L^\infty(\mathbb R^n_+)$,
> 2. $\mathbb R^n_+$에서 $\Delta u=0$,
> 3. 모든 $x^0\in\partial\mathbb R^n_+$에 대해 $\displaystyle\lim_{x\to x^0,\ x\in\mathbb R^n_+}u(x)=g(x^0)$예요.

> [!proof]- Proof
> **$x$에 대해 harmonic.** $y\mapsto G(x,y)$는 $y\ne x$에서 harmonic이고, symmetry에 의해 $x\mapsto G(x,y)$도 그래요. 따라서 $x\in\mathbb R^n_+$, $y\in\partial\mathbb R^n_+$에 대해 $x\mapsto K(x,y)=-\partial G/\partial y_n$도 harmonic이에요. 적분 기호 안에서 미분하면 $u\in C^\infty$이고 $\Delta u=0$이에요.
>
> **전체 질량이 1.** 모든 $x\in\mathbb R^n_+$에 대해
> $$
> \tag{34}
> \int_{\partial\mathbb R^n_+}K(x,y)\,dy=1
> $$
> 이에요. (Evans는 계산을 생략해요. $z\in\mathbb R^{n-1}$에 대해 $y=(x'+x_nz,0)$로 치환하면 적분은 $\frac{2}{n\alpha(n)}\int_{\mathbb R^{n-1}}(1+|z|^2)^{-n/2}\,dz$가 되고, $\int_{\mathbb R^{n-1}}(1+|z|^2)^{-n/2}dz=\pi^{n/2}/\Gamma(n/2)=\tfrac12 n\alpha(n)$이에요.) 특히 $|u|\le\lVert g\rVert_{L^\infty}$예요.
>
> **경계값.** $x^0\in\partial\mathbb R^n_+$와 $\varepsilon>0$을 고정하고, $|y-x^0|<\delta$이면 $|g(y)-g(x^0)|<\varepsilon$인 $\delta$를 골라요. (34)에 의해
> $$|u(x)-g(x^0)|\le\int_{\partial\mathbb R^n_+}K(x,y)\,|g(y)-g(x^0)|\,dy=I+J$$
> 이고, $|y-x^0|<\delta$인 부분과 $|y-x^0|\ge\delta$인 부분으로 나눠요. (34)에 의해 $I\le\varepsilon$이에요. $J$는, $|x-x^0|<\delta/2$이고 $|y-x^0|\ge\delta$이면 $|y-x|\ge\tfrac12|y-x^0|$이므로
> $$J\le2\lVert g\rVert_{L^\infty}\frac{2^{n+1}x_n}{n\alpha(n)}\int_{|y-x^0|\ge\delta}|y-x^0|^{-n}\,dy\ \longrightarrow\ 0\qquad(x_n\to0^+)$$
> 이에요. 마지막 적분이 유한하거든요. 따라서 $x$가 $x^0$에 충분히 가까우면 $|u(x)-g(x^0)|\le2\varepsilon$이에요. $\blacksquare$

이 증명은 모든 "approximate identity" 논증의 틀이에요. Kernel이 양수이고, 전체 질량이 1이고, $x\to x^0$일 때 $x^0$에 몰려요.

---

## 4. Ball: 구면에 대한 inversion

Unit ball $U=B^0(0,1)$에서는 반사 대신 **inversion**을 써요. $x\ne0$에 대해
$$\tilde x:=\frac{x}{|x|^2}$$
를 $\partial B(0,1)$에 대한 $x$의 dual point라고 해요. $x\in B^0(0,1)$이면 $\tilde x$는 닫힌 공 바깥에 있어요.

**Corrector.** 먼저 $n\ge3$이라고 해요. $y\mapsto\Phi(y-\tilde x)$는 $y\ne\tilde x$에서 harmonic이고 상수배도 마찬가지예요. 그래서
$$
\tag{39}
\phi^x(y):=\Phi\big(|x|(y-\tilde x)\big)=|x|^{2-n}\,\Phi(y-\tilde x)
$$
로 두면 $U$에서 harmonic이에요. 배율 $|x|$는 경계값을 맞추려고 고른 거예요. $|y|=1$이면
$$|x|^2|y-\tilde x|^2=|x|^2-2\,y\cdot x+1=|x-y|^2$$
이므로 $|x|\,|y-\tilde x|=|x-y|$이고, $\partial B(0,1)$에서 $\phi^x(y)=\Phi(y-x)$예요. 이게 (40), 즉 (26)이에요. $n=2$에서도 같은 식이 통해요. 로그 안의 $|x|$는 $y$에 대해 상수를 더할 뿐이거든요.

> [!def] Unit ball의 Green's function — Evans (41), p.40
> $$G(x,y):=\Phi(y-x)-\Phi\big(|x|(y-\tilde x)\big)\qquad(x,y\in B(0,1),\ x\ne y).$$

**Kernel.** $|y|=1$에서 outer normal은 $\nu=y$예요. $\sum_iy_iG_{y_i}$를 직접 계산하면
$$\frac{\partial G}{\partial\nu}(x,y)=-\frac{1}{n\alpha(n)}\frac{1-|x|^2}{|x-y|^n}\qquad(|y|=1)$$
이고, $f=0$으로 (30)에 넣으면 $u(x)=\dfrac{1-|x|^2}{n\alpha(n)}\displaystyle\int_{\partial B(0,1)}\dfrac{g(y)}{|x-y|^n}\,dS(y)$예요. $\tilde u(x)=u(rx)$로 scaling하면 반지름 $r$인 공으로 옮겨져요.

> [!def] $B(0,r)$의 Poisson's kernel과 Poisson's formula — Evans (45), p.41
> $$K(x,y):=\frac{r^2-|x|^2}{n\alpha(n)\,r}\frac{1}{|x-y|^n}\quad(x\in B^0(0,r),\ y\in\partial B(0,r)),\qquad u(x)=\int_{\partial B(0,r)}K(x,y)\,g(y)\,dS(y).$$

> [!thm] Poisson's formula for the ball — Evans Thm 15, p.41
> $g\in C(\partial B(0,r))$이고 $u$를 Poisson's formula로 정의하면
> 1. $u\in C^\infty(B^0(0,r))$,
> 2. $B^0(0,r)$에서 $\Delta u=0$,
> 3. 모든 $x^0\in\partial B(0,r)$에 대해 $\displaystyle\lim_{x\to x^0,\ x\in B^0(0,r)}u(x)=g(x^0)$예요.

> [!proof]- 증명 스케치
> Evans는 연습문제로 남겨요. Theorem 14의 증명에서 두 군데만 바꾸면 돼요. $x$에 대한 harmonicity는 역시 $G$의 symmetry에서 나와요 (아니면 $\Delta_xK=0$을 직접 계산해도 돼요). 전체 질량이 1이라는 것, $\int_{\partial B(0,r)}K(x,y)\,dS(y)=1$은 $g\equiv1$인 문제의 해 $u\equiv1$에 representation formula를 적용하면 나와요. 경계 극한은 같은 가까운 쪽/먼 쪽 분할인데, $x_n\to0^+$ 대신 $x\to x^0$일 때 $r^2-|x|^2\to0$을 써요. $\blacksquare$

> [!rmk] 작은 오타
> Evans 1쇄의 p.40 식 (42)에서 경계조건이 "$u=g$ in $\partial B(0,1)$"로 인쇄돼 있는데, "on $\partial B(0,1)$"이 맞아요.

---

## 5. Perron's method가 여기서 가져가는 것

**공 위에서 풀린다.** Theorem 15는 공 위의 Dirichlet problem이 모든 *연속인* 경계값에 대해 풀리고, 해를 식으로 쓸 수 있다고 말해요. Harmonic lifting에 필요한 게 정확히 이거예요. 공 위에서 subharmonic $v$를 $v|_{\partial B}$의 Poisson integral로 바꿔치기하는 거니까요. Mean value property를 갖는 연속함수가 harmonic이라는 것도 이걸로 보여요. 그 함수를 공 위에서 자기 경계값의 Poisson integral과 비교하면 돼요.

**Kernel은 translation invariant가 아니다.** $K(x,y)$는 $x-y$만이 아니라 $|x|$ (또는 $x_n$)에도 의존해요. $\mathbb R^n$ 전체에서는 $-\Delta u=f$의 해가 convolution $\Phi\ast f$인데, 경계가 생기면 translation invariance가 깨지고, 그 대가가 corrector예요.

**Harnack's inequality를 명시적으로.** $u\ge0$이 $B^0(0,r)$에서 harmonic이고 경계까지 연속이라고 해요. $\partial B(0,r)$ 위에서 $r-|x|\le|x-y|\le r+|x|$이고, mean value property에 의해 $\int_{\partial B(0,r)}u\,dS=n\alpha(n)r^{n-1}u(0)$이에요. 이 bound들을 Poisson's formula에 넣으면
$$\frac{r^{n-2}(r-|x|)}{(r+|x|)^{n-1}}\,u(0)\ \le\ u(x)\ \le\ \frac{r^{n-2}(r+|x|)}{(r-|x|)^{n-1}}\,u(0)$$
이 나와요. $B(0,r/2)$에서 두 계수는 $n$에만 의존하는 상수로 위아래가 막히므로 $\sup_{B(0,r/2)}u\le C(n)\inf_{B(0,r/2)}u$예요. Perron's method의 도구 ②를 상수까지 명시적으로 얻은 거예요.

---

## 생각해 볼 문제

> [!q] Green's function
> 1. **Symmetry를 손으로.** Half-space와 unit ball에 대해 $G(x,y)=G(y,x)$를 직접 확인해 보세요. (Ball에서는 $|x|\,|y-\tilde x|=|y|\,|x-\tilde y|$를 보이면 돼요.)
> 2. **2차원.** $n=2$에서 unit disk의 Green's function을 적고, $\log|x|$에서 나오는 상수가 상관없다는 걸 확인해 보세요.
> 3. **전체 질량.** 극좌표와 Beta integral로 $\int_{\mathbb R^{n-1}}(1+|z|^2)^{-n/2}\,dz=\pi^{n/2}/\Gamma(n/2)$를 확인해 보세요.
> 4. **Theorem 15.** Ball에서 경계 극한 단계를 끝까지 적어 보세요.
> 5. **반사 두 번.** 사분면 $\{x_1>0,\ x_2>0\}\subset\mathbb R^2$에서 상(image) 세 개를 써서 Green's function을 적어 보세요.

---

## 참고문헌

- L. C. Evans, *Partial Differential Equations*, 2nd ed., AMS, 2010, §2.2.1 (fundamental solution, pp.21–22), §2.2.4 (Green's function, pp.33–41).
- D. Gilbarg, N. S. Trudinger, *Elliptic Partial Differential Equations of Second Order*, Springer (Classics in Mathematics), §2.4–2.5 (Green's representation formula; Poisson integral, Theorem 2.6).
