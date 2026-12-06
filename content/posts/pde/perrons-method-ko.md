---
title: "Perron's method (한국어)"
date: 2026-12-06
description: "경계값 아래에 놓인 subharmonic function을 전부 모아 그 supremum을 잡으면 Dirichlet problem의 해가 된다. 그리고 경계에서는 무엇이 잘못될 수 있는지."
tags: ["PDE", "harmonic function", "Perron's method"]
aliases: ["/posts/perrons-method-ko/"]
toc: true
draft: false
---

[Read in English](/posts/pde/perrons-method/)

**Perron's method**는 bounded domain에서 Laplacian의 Dirichlet problem을, 모든 연속인 경계값 $g$에 대해 푸는 방법이에요. $\partial\Omega$ 위에서 $g$ 아래에 놓인 subharmonic function을 **전부** 모아 그 supremum을 잡아요. 쓰는 도구는 comparison(maximum principle)과 공 위에서의 해(Poisson integral) 두 가지뿐이고, 부분적분은 한 번도 쓰지 않아요. 그래서 이 방법은 viscosity solution을 통해 nondivergence equation과 fully nonlinear equation으로 그대로 옮겨 갈 수 있어요.

## 0. 목표와 전략

**문제.** bounded domain $\Omega\subset\mathbb R^n$와 $g\in C(\partial\Omega)$가 주어졌을 때, 다음을 만족하는 $u\in C^2(\Omega)\cap C(\overline\Omega)$를 찾아요.
$$
\tag{$\ast$}
\begin{cases}
\Delta u=0 & \text{in }\Omega,\\
u=g & \text{on }\partial\Omega.
\end{cases}
$$

> [!thm] Main theorem (solvability of the Dirichlet problem)
> $\Omega$가 bounded라고 해요. $\partial\Omega$의 모든 점이 regular이면 — 특히 $\Omega$가 exterior sphere condition을 만족하면, 예를 들어 $\partial\Omega\in C^2$이면 — 모든 $g\in C(\partial\Omega)$에 대해 $(\ast)$의 해가 유일하게 존재하고, 그 해가 Perron function이에요. 역으로, 모든 연속인 $g$에 대해 $(\ast)$가 풀리면 모든 경계점이 regular예요.

**후보.**
$$\mathcal A:=\big\{v\in C(\overline\Omega):\ v\ \text{is }C^0\text{-subharmonic in }\Omega,\ v\le g\text{ on }\partial\Omega\big\},\qquad u(x):=\sup_{v\in\mathcal A}v(x)$$
를 각각 **Perron class**, **Perron function**이라고 해요. Comparison에 의해 모든 $v\in\mathcal A$는 $\partial\Omega$에서 $w\ge g$인 어떤 harmonic $w$보다도 아래에 있으니, $u$는 해가 될 수 있는 가장 큰 함수예요. 증명은 서로 독립인 세 질문으로 나뉘어요.

| | 질문 | 답 | 위치 |
|---|---|---|---|
| (A) | $u$는 $\Omega$에서 harmonic인가? | 항상 | §4, Theorem A |
| (B) | $x\to x_0\in\partial\Omega$일 때 $u(x)\to g(x_0)$인가? | 모든 regular point에서 | §5, Theorem B |
| (C) | 어떤 경계점이 regular인가? | 예: exterior ball이 있는 모든 점 | §6 |

§7에서 (A)–(C)를 조립해 main theorem을 증명해요. §§2–3은 (A)와 (B)에 필요한 재료예요. $C^0$-subharmonic function, 그리고 두 종류의 도구인 공 위에서의 solvability (§3A)와 Harnack $\Rightarrow$ compactness 사슬 (§3B)이에요. §1은 이런 방법이 왜 필요한지 설명하고, §8은 main theorem에는 필요 없는 관련 주제 두 가지를 다뤄요.

---

## 1. 동기: weak formulation이 없는 방정식

왜 이렇게 돌아가는 것처럼 보이는 존재성 증명을 공부할까요? 결국 풀고 싶은 방정식 중에는 weak formulation 자체가 없는 것이 많기 때문이에요.

- $\operatorname{div}\big(A(\nabla u,u,x)\big)=f(\nabla u,u,x)$ — **divergence type**의 2계 nonlinear equation (물리).
- $F(D^2u,Du,u,x)=f(Du,u,x)$ — **nondivergence type**의 2계 nonlinear equation (stochastic control).

Linear operator들의 family
$$L_\alpha[u]=a^\alpha_{ij}(x)D_{ij}u+b^\alpha_iD_iu+c^\alpha u,\qquad a^\alpha_{ij}=(\sigma^{t}\sigma)_{ij}$$
가 있고, 계수 $a^\alpha_{ij}$에 randomness가 들어 있다고 해요. 이때
$$\mathcal M^+[u]=\sup_\alpha L_\alpha[u]=f,\qquad\mathcal M^-[u]=\inf_\alpha L_\alpha[u]=f$$
를 **Hamilton–Jacobi–Bellman equation**이라고 불러요.

**예 (game theory).** 첨자가 두 개인 $L_{\alpha,\beta}[u]=a^{\alpha,\beta}_{ij}D_{ij}u+b^{\alpha,\beta}_iD_iu+c^{\alpha,\beta}u$에 대해
$$F[D^2u,Du,u,x]=\inf_\alpha\sup_\beta L_{\alpha\beta}[u]$$
로 두면 **Isaacs equation**이 돼요.

**예 (기하학적 양: curvature).** 그래프 $y=u(x)$의 principal curvature를 $\lambda_i$라 하면 **Gauss curvature**는
$$K=\lambda_1\cdots\lambda_n=\frac{\det(D^2u)}{\big(1+|\nabla u|^2\big)^{\frac{n+2}{2}}}$$
예요.

**어떻게 이어지나.** 이것들은 Caffarelli–Cabré §2.3 (pp.17–18)에 나오는 예들이에요: Pucci, Bellman, Isaacs equation, Monge–Ampère equation, 그리고 Gauss curvature를 주는 방정식 $\det D^2u=K(x)(1+|Du|^2)^{(n+2)/2}$. Family $\{L_\alpha\}$가 eigenvalue가 $[\lambda,\Lambda]$에 있는 $A$에 대한 operator $\operatorname{tr}(AD^2u)$ **전부**로 이루어져 있으면, $\mathcal M^\pm$는 **Pucci's extremal operator**가 돼요 (같은 책 (2.4)–(2.5), p.15). Bellman operator는 $D^2u$에 대해 concave이거나 convex이고, Isaacs operator는 둘 다 아니에요. Gauss curvature equation은 strictly convex인 $u$에 대해서만 elliptic이에요.

Nondivergence equation은 부분적분을 할 수 없어서, monotone iteration 뒤에 있는 weak formulation($H^1_0$에서의 sub-/supersolution, Evans §9.3)을 쓸 수 없어요. 남는 것은 **순서 구조(order structure)**, 즉 sub-/supersolution과 comparison이에요. 이게 Perron's method(§§2–4)와 viscosity solution(§8.1)의 출발점이에요.

### Perron vs. monotone iteration

Monotone iteration은 subsolution 하나에서 출발한 증가 수열 하나를 따라가고, 극한으로 넘어갈 때 weak formulation이 필요해요. Perron's method는 순서 구조만 남기고 나머지는 버려요. Subsolution **전부**의 supremum을 잡고, 그게 해라는 것을 comparison만으로 보여요. 위의 nondivergence equation에는 weak formulation이 없으니, 이쪽이 자연스러운 길이에요.

둘 다 "sub-와 supersolution 사이에 끼워 넣는" 방법이지만, 존재성이 나오는 곳이 달라요.

| | monotone iteration (Evans §9.3) | Perron |
|---|---|---|
| 방정식 | $-\Delta u=f(u)$, $f$ Lipschitz | $\Delta u=0$ |
| 구성 | 증가 수열 하나 $u_{k+1}=A[u_k]$ | subsolution **전부**의 supremum |
| 수렴의 근거 | 순서 + $L^2$에서의 monotone convergence | Harnack $\Rightarrow$ harmonic function의 compactness |
| 틀 | $H^1_0$의 weak solution | classical solution, $g$는 연속이기만 하면 됨 |
| 경계값 | $H^1_0$에 이미 들어 있음 | 따로 따져야 함 (barrier) |

---

## 2. $C^0$-subharmonic function

머릿속에 둘 그림: $\Delta u=0$의 해 아래에 놓인 subsolution $\underline u$를 해 쪽으로 밀어 올리는 모습.

**복습.** $u\in C^2(\Omega)$에 대해
$$\Delta u=0\quad\Longleftrightarrow\quad u(x_0)=\frac{1}{|B_\rho(x_0)|}\int_{B_\rho(x_0)}u(y)\,dy\quad\text{for every ball }\overline{B_\rho(x_0)}\subset\Omega$$
이고, 이것이 **mean value property** (MVP)예요. Evans의 Theorem 2 (p.25)와 그 역인 Theorem 3 (p.26)이에요. Evans는 역을 sphere average로 쓰는데, 둘은 동치예요.

> [!def] $C^0$-harmonic, $C^0$-subharmonic, $C^0$-superharmonic
> $u\in C(\Omega)$에 대해
> - 모든 $x\in\Omega$와 $\overline{B_R(x)}\subset\Omega$인 모든 공에 대해 $u(x)=\frac{1}{|B_R(x)|}\int_{B_R(x)}u(y)\,dy$이면 $u$는 $\Omega$에서 **$C^0$-harmonic**,
> - 같은 $x,R$에 대해 $u(x)\le\frac{1}{|B_R(x)|}\int_{B_R(x)}u(y)\,dy$이면 **$C^0$-subharmonic**,
> - 같은 $x,R$에 대해 $u(x)\ge\frac{1}{|B_R(x)|}\int_{B_R(x)}u(y)\,dy$이면 **$C^0$-superharmonic**이라고 해요.
>
> **참고.** $u$가 $C^0$-harmonic $\iff$ $C^0$-subharmonic이면서 $C^0$-superharmonic.

> [!lem] Lemma (supremum of subharmonic functions)
> $u_\alpha$ ($\alpha\in\mathcal I$)가 $\Omega$에서 $C^0$-subharmonic이고 $u(x):=\sup_{\alpha}u_\alpha(x)$가 locally bounded above라고 해요. 그러면 $u$는 **sub-mean value inequality**
> $$u(x)\le\frac{1}{|B_R(x)|}\int_{B_R(x)}u(y)\,dy\qquad\text{for every }\overline{B_R(x)}\subset\Omega$$
> 를 만족해요.

> [!proof]- Proof
> 모든 $\alpha$에 대해 $u_\alpha(x)\le\frac{1}{|B_R(x)|}\int_{B_R(x)}u_\alpha(y)\,dy\le\frac{1}{|B_R(x)|}\int_{B_R(x)}\sup_\beta u_\beta(y)\,dy=\frac{1}{|B_R(x)|}\int_{B_R(x)}u(y)\,dy$이에요. 왼쪽에서 $\alpha$에 대한 supremum을 잡으면 돼요. ($u$는 연속함수들의 supremum이라 lower semicontinuous이고, 따라서 measurable이라 평균이 의미가 있어요.) $\blacksquare$

> [!rmk] Supremum은 연속이 아닐 수 있다
> Sub-mean value inequality는 supremum을 잡아도 살아남지만, **연속성은 깨질 수 있어서** $u$가 $C^0$-subharmonic이 아닐 수 있어요. $\mathbb R^2$의 unit disk에서 $v_\varepsilon(x):=\max\big(-1,\ \varepsilon\log|x|\big)$ ($\varepsilon>0$)는 각각 연속이고 subharmonic이며 $-1\le v_\varepsilon\le0$이에요. 그런데 $\sup_\varepsilon v_\varepsilon$은 $x\ne0$에서 $0$, $x=0$에서 $-1$이에요. 연속함수들의 supremum은 lower semicontinuous일 뿐이에요. 대신 성립하는 것은 아래의 유한 버전이고, 뒤의 Perron 논증에 필요한 것도 그것뿐이에요.

> [!lem] Lemma (finite maximum)
> $v_1,\dots,v_N$이 $C^0$-subharmonic이면 $\max_{1\le i\le N}v_i$도 $C^0$-subharmonic이에요.

Gilbarg–Trudinger의 성질 (iii) (§2.8, p.24)이에요. 유한 개의 maximum은 연속이지만, 무한 개면 그렇지 않을 수 있어요.

**참고.** $u_\alpha$가 $C^0$-superharmonic이고 $\inf_\alpha u_\alpha$가 locally bounded below이면, $\inf_\alpha u_\alpha$는 super-mean value inequality를 만족해요. 이때도 연속성은 없을 수 있어요.

> [!rmk] Semicontinuous sub-/superharmonic function
> 연속함수 밖으로 넓히면, **subharmonic** function은 sub-mean value inequality를 만족하는 **upper** semicontinuous $u$이고, **superharmonic** function은 super-mean value inequality를 만족하는 **lower** semicontinuous $u$예요. Maximum principle을 성립시키는 것은 upper semicontinuity예요. 그런 함수는 compact set에서 최댓값을 가지거든요. Lower semicontinuity로는 maximum principle이 깨져요. 예를 들어 $\Omega$에서 $u\equiv1$, $\partial\Omega$에서 $u=0$으로 두면 $\overline\Omega$에서 lower semicontinuous이고 $\Omega$ 안의 모든 공에서 sub-mean value inequality를 만족하지만, $\max_{\overline\Omega}u=1>0=\max_{\partial\Omega}u$예요. 그래서 subharmonic function들의 supremum은 그 upper semicontinuous regularization으로 바꿔서 다뤄요 (§8.1).

> [!ex] Subharmonic $\iff$ 같은 경계값을 갖는 harmonic function 아래에 있음
> $u\in C(\Omega)$가 $C^0$-subharmonic일 **필요충분조건**은, $\overline{B}\subset\Omega$인 모든 공과 $\partial B$에서 $u\le h$인 모든 harmonic $h\in C(\overline B)$에 대해 $B$에서 $u\le h$인 것이에요.
>
> - ($\Leftarrow$) $h$를 $u|_{\partial B_\varepsilon(x)}$의 Poisson integral로 잡아요. 그러면 $u(x)\le h(x)$이고, $h(x)$는 sphere $\partial B_\varepsilon(x)$ 위에서 $u$의 평균이에요. $\varepsilon$에 대해 평균하면 ball average가 나와요.
> - ($\Rightarrow$) $u-h$는 $B$에서 mean value inequality를 만족하고 $\partial B$에서 $\le0$이니, maximum principle에 의해 $B$에서 $\le0$이에요.
>
> Gilbarg–Trudinger가 $C^0$ subharmonic function을 정의하는 방식이 정확히 이것이에요 (§2.8, p.23).

**참고.**
- (a) Classical solution에 대해서는 comparison principle이 성립해요.
- (b) "Weak" solution도 그래야 한다고 기대하는 게 자연스러워요. 실제로 weak sub-/supersolution을 **classical solution과의 comparison principle을 만족하는 함수**로 정의하는 경우가 많아요.

---

## 3. 도구

두 종류의 도구를 쓰는데, 서로 의존하지 않아요.

### 3A. 공 위에서 풀린다

§4의 harmonic lifting과 아래 lemma는 한 가지 사실에 기대요. 공 위에서는 연속인 경계값에 대한 Dirichlet problem을 명시적인 식으로 풀 수 있다는 거예요.

**① 명시적인 domain.** $\Omega=B_R$이나 $\mathbb R^n_+$이면 Green's function을 알고 있어서
$$u(x)=\int_{\partial\Omega}P(x,y)\,g(y)\,dS(y),\qquad P=-\partial_{\nu_y}G$$
로 쓸 수 있어요 (Evans의 부호 규약 $-\Delta\Phi=\delta_0$). 공에서는 $P(x,y)=\dfrac{R^2-|x|^2}{n\alpha(n)R\,|x-y|^n}$인데, 이건 $x-y$만의 함수가 **아니에요** (Evans §2.2.4, pp.33–41). 자세한 내용은 [Green's function과 Poisson's formula](/posts/pde/greens-function-ko/) 글에 정리했어요.

> [!lem] Lemma ($C^0$-harmonic $\Rightarrow$ harmonic)
> $u\in C(\Omega)$가 모든 공에서 mean value property를 가지면, $u$는 $\Omega$에서 harmonic이고 실은 $C^\infty$예요.

> [!proof]- Proof
> $\overline{B_{2R}(x)}\subset\Omega$인 $x\in\Omega$를 잡고, $h$를 $B_R(x)$에서 $u$의 Poisson integral로 둬요.
> $$\Delta h=0\ \text{ in }B_R(x),\qquad h=u\ \text{ on }\partial B_R(x),\qquad h(y)=\int_{\partial B_R(x)}P(y,z)\,u(z)\,dS(z) .$$
> **Comparison principle:** $u,v\in C(\overline B)$가 공 $B$에서 둘 다 mean value property를 갖고 $\partial B$에서 $u\le v$이면, $B$에서 $u\le v$예요 (mean value property를 갖는 $u-v$에 maximum principle을 적용). 특히 주어진 경계값을 갖는 그런 해는 많아야 하나예요. $u$와 $h$는 둘 다 mean value property를 갖고 $\partial B_R(x)$에서 같으므로 $B_R(x)$에서 $u\equiv h$이고, 따라서 $x$ 근처에서 $u\in C^2$, $\Delta u=0$이에요. $\blacksquare$
>
> Gilbarg–Trudinger의 Theorem 2.7 (p.21) 증명이에요. Evans는 smoothness를 다르게 보여요 (Theorem 6, p.28). Mean value property에 의해 $u=\eta_\varepsilon\ast u$이므로 $u$는 $C^\infty$예요.

### 3B. Harnack $\Rightarrow$ Hölder $\Rightarrow$ compactness

Theorem A에서 lifting들의 수렴하는 subsequence를 뽑을 수 있게 해주는 사슬이에요.

**② Harnack's inequality.** $u$가 $B_{2R}\subset\Omega$에서 harmonic이고 $u\ge0$이면
$$\sup_{B_R}u\ \le\ C\,\inf_{B_R}u ,\qquad C=C(n).$$
(Gilbarg–Trudinger, Theorem 2.5, p.16; Evans, Theorem 11, p.32 — 둘 다 임의의 connected $V\subset\subset U$에 대해 서술해요. 동심원인 공이면 scaling에 의해 $C$는 $n$에만 의존해요.)

**③ Oscillation lemma.** $\operatorname{osc}_{B_R}u:=\sup_{B_R}u-\inf_{B_R}u$로 써요. $u$가 $B_{3R}\subset\Omega$에서 harmonic이면, $n$에만 의존하는 $\gamma\in(0,1)$이 있어서
$$\operatorname{osc}_{B_R}u\ \le\ \gamma\,\operatorname{osc}_{B_{2R}}u$$
가 성립해요.

> [!proof]- Proof
> $M(\rho)=\sup_{B_\rho}u$, $m(\rho)=\inf_{B_\rho}u$로 둬요. $B_{2R}$에서 harmonic function $M(2R)-u$와 $u-m(2R)$은 nonnegative이므로 Harnack에 의해
> $$\sup_{B_R}\big(M(2R)-u\big)\le C\inf_{B_R}\big(M(2R)-u\big),\qquad \sup_{B_R}\big(u-m(2R)\big)\le C\inf_{B_R}\big(u-m(2R)\big),$$
> 즉
> $$M(2R)-m(R)\le C\big(M(2R)-M(R)\big),\qquad M(R)-m(2R)\le C\big(m(R)-m(2R)\big)$$
> 예요. 두 식을 더하면
> $$\big(M(2R)-m(2R)\big)+\big(M(R)-m(R)\big)\ \le\ C\Big(\big(M(2R)-m(2R)\big)-\big(M(R)-m(R)\big)\Big)$$
> 이므로 $(C+1)\operatorname{osc}_{B_R}u\le(C-1)\operatorname{osc}_{B_{2R}}u$, 즉 $\gamma=\dfrac{C-1}{C+1}<1$이에요. $\blacksquare$

**③′ Dyadic 감소에서 거듭제곱 감소로.** ③은 반지름을 반으로 줄일 때의 oscillation만 통제해요. Hölder continuity에는 **모든** 더 작은 반지름에서의 감소가 필요해서, 그 사이를 이어주는 단계예요.

> [!lem] Lemma (power decay)
> $n$에만 의존하는 $C_1>0$과 $\alpha\in(0,1)$이 있어서, $\Omega$에서 harmonic인 모든 $u$, $B_R(x_0)\subset\Omega$인 모든 공, 모든 $0<r\le R$에 대해
> $$\operatorname{osc}_{B_r(x_0)}u\ \le\ C_1\Big(\frac rR\Big)^\alpha\operatorname{osc}_{B_R(x_0)}u$$
> 가 성립해요.

> [!proof]- Proof
> $\gamma$를 키워도 ③은 성립하니까 $\gamma\in[3/4,1)$로 두고 $\alpha:=\log_2(1/\gamma)\in(0,1)$로 정해요. 그러면 $\gamma=2^{-\alpha}$예요.
>
> $k\ge0$에 대해 $\rho_k:=2^{-k}R/3$으로 두면 $B_{3\rho_k}(x_0)\subset B_R(x_0)\subset\Omega$이고 $2\rho_k=\rho_{k-1}$이에요. 그래서 $k\ge1$이면 ③에 의해 $\operatorname{osc}_{B_{\rho_k}}u\le\gamma\operatorname{osc}_{B_{\rho_{k-1}}}u$이고, 귀납적으로
> $$\operatorname{osc}_{B_{\rho_k}}u\le\gamma^k\operatorname{osc}_{B_{\rho_0}}u=\Big(\frac{\rho_k}{\rho_0}\Big)^\alpha\operatorname{osc}_{B_{\rho_0}}u$$
> 예요.
> - $r>\rho_0=R/3$이면: $\operatorname{osc}_{B_r}u\le\operatorname{osc}_{B_R}u\le3^\alpha(r/R)^\alpha\operatorname{osc}_{B_R}u$.
> - $r\le\rho_0$이면: $\rho_{k+1}<r\le\rho_k$인 $k\ge0$을 잡아요. $\rho_k=2\rho_{k+1}<2r$이므로
> $$\operatorname{osc}_{B_r}u\le\operatorname{osc}_{B_{\rho_k}}u\le\Big(\frac{\rho_k}{\rho_0}\Big)^\alpha\operatorname{osc}_{B_{\rho_0}}u\le\Big(\frac{6r}{R}\Big)^\alpha\operatorname{osc}_{B_R}u .$$
>
> 따라서 $C_1=6^\alpha$로 성립해요. 핵심은 $\gamma^k=(2^{-k})^\alpha$라는 등식이에요. 반지름을 $k$번 반으로 줄이는 데 드는 $\gamma^k$가 반지름 비율의 거듭제곱이 되거든요. $\blacksquare$

**상수가 $u$에 의존하면 안 되는 이유.** Harnack 상수 $C=C(n)$은 $u$, $x_0$, $R$보다 먼저 정해져요. Evans의 Theorem 11 (p.32)을 고정된 쌍 $V=B_1(0)\subset\subset U=B_2(0)$에 쓰면 이 두 집합에만, 즉 $n$에만 의존하는 상수가 나와요. 변수 변환 $v(z)=u(x_0+\rho z)$는 $B_{2\rho}(x_0)$의 nonnegative harmonic function 전체를 $B_2(0)$의 것 전체로 일대일로 보내고 $\sup$과 $\inf$를 보존하니까, 같은 상수가 모든 쌍 $B_\rho(x_0)\subset B_{2\rho}(x_0)$에서 통해요. 그래서 $\gamma$, $\alpha$, $C_1$이 모두 $n$에만 의존하고, 이게 ⑤가 수열 전체에 대해 성립하는 이유예요.

**④ Hölder continuity.** ③′과 아래 lemma에 의해 $\alpha\in(0,1)$이 있어서
$$[u]_{C^\alpha(B_R)}:=\sup_{\substack{x,y\in B_R\\ x\ne y}}\frac{|u(x)-u(y)|}{|x-y|^\alpha}\ \le\ C\,\lVert u\rVert_{L^\infty(B_{3R})}$$
가 돼요.

> [!lem] Lemma (power decay implies Hölder continuity)
> $u$가 open set $U$에서 locally bounded이고, $B_R(x)\subset U$인 모든 공과 $0<r\le R$에 대해 $\operatorname{osc}_{B_r(x)}u\le C_1(r/R)^\alpha\operatorname{osc}_{B_R(x)}u$인 $C_1>0$, $\alpha\in(0,1)$이 있다고 해요. 그러면 $u\in C^{0,\alpha}_{\mathrm{loc}}(U)$예요.

> [!proof]- Proof
> 컴팩트 $K\subset U$를 고정하고 $d:=\operatorname{dist}(K,\partial U)$ ($U=\mathbb R^n$이면 $1$), $R:=d/2$, $K':=\{z:\operatorname{dist}(z,K)\le d/2\}$, $M:=\sup_{K'}|u|<\infty$로 둬요. $x\in K$이면 $B_R(x)\subset K'$이라 $\operatorname{osc}_{B_R(x)}u\le2M$이에요. $x,y\in K$, $\rho:=|x-y|>0$이라고 해요.
> - $\rho<R/2$이면: $r:=2\rho\le R$로 두면 $x,y\in B_r(x)$이므로 $|u(x)-u(y)|\le\operatorname{osc}_{B_r(x)}u\le C_1(2\rho/R)^\alpha\,2M$.
> - $\rho\ge R/2$이면: $|u(x)-u(y)|\le2M\le2M(2\rho/R)^\alpha$.
>
> 따라서 $[u]_{C^{0,\alpha}(K)}\le2^{1+\alpha}\max(C_1,1)\,M\,R^{-\alpha}$예요. 아이디어는 두 가지예요. 공의 중심을 $x$로 잡아 두 점을 모두 담고, $R$을 $K$ 전체에서 하나로 고정해 어느 중심에서든 가정을 쓸 수 있게 하는 거예요. $\blacksquare$

**⑤ Compactness.** $\{u_n\}$이 $\Omega$에서 harmonic이고 모든 $n$에 대해 $\lVert u_n\rVert_{L^\infty(\Omega)}\le C$라고 해요. 그러면 어떤 subsequence가 $\Omega$에서 **locally uniformly** 수렴하고, 극한은 $C^0$-harmonic, 따라서 harmonic이에요. Gilbarg–Trudinger의 Theorem 2.11 (p.23)이에요. 그 책은 Theorem 2.10의 interior derivative estimate에서 이걸 끌어내지만, 여기서는 Hölder bound ④에서 나와요.

> [!proof]- Proof
> $\Omega'\subset\subset\Omega$를 고정해요. $\Omega'$을 덮는 작은 공들에 ④를 적용하면 (반지름보다 먼 $|x-y|$에 대해서는 $|u_n(x)-u_n(y)|\le2C$를 써요)
> $$\lVert u_n\rVert_{C^\alpha(\overline{\Omega'})}=\lVert u_n\rVert_{L^\infty(\Omega')}+[u_n]_{C^\alpha(\Omega')}\le\tilde C< \infty$$
> 예요. 그래서 $\{u_n\}$은 $\overline{\Omega'}$에서 uniformly bounded이고 equicontinuous이니, Arzelà–Ascoli에 의해 어떤 subsequence가 거기서 uniformly 수렴해요. $\Omega$의 exhaustion에 대해 diagonal argument를 쓰면 locally uniform convergence $u_{n_j}\to u$를 얻어요. Uniform convergence는 평균으로 넘어가므로
> $$u_{n_j}(x)=\frac{1}{|B_R(x)|}\int_{B_R(x)}u_{n_j}\,dy\ \longrightarrow\ u(x)=\frac{1}{|B_R(x)|}\int_{B_R(x)}u\,dy$$
> 이고, $u$는 $C^0$-harmonic이에요. §3A의 lemma에 의해 harmonic이에요. $\blacksquare$

#### Harnack ⇒ Hölder ⇒ compactness

②–⑤의 사슬은 De Giorgi–Nash–Moser 이론의 원형이에요. Oscillation이 $B_{2R}$에서 $B_R$로 갈 때마다 일정한 비율 $\gamma$로 줄어드니, 반지름을 $k$번 반으로 줄이면 $\gamma^k$만큼 줄어들어요. 이게 바로 $\alpha=\log_2(1/\gamma)$인 Hölder continuity예요. 여기에 equicontinuity와 Arzelà–Ascoli를 더하면 compactness가 나와요. 쓰는 건 값에 대한 명제인 Harnack's inequality뿐이고, 도함수 bound는 한 번도 쓰지 않아요. 그래서 계수가 bounded measurable이기만 해서 derivative estimate를 쓸 수 없는 operator에도 같은 사슬이 통해요. 그 설정에서는 Caffarelli–Cabré의 Proposition 4.10–4.11 (p.38)이 이것이에요. 4.10(1)의 증명이 ②자리에 Krylov–Safonov Harnack inequality를 넣은 ③의 계산이에요. Han–Lin은 그 결과인 Hölder estimate를 Corollary 5.11 (p.105)로 적어요.

---

---

## 4. Theorem A: Perron function은 harmonic이다

§0의 Perron class $\mathcal A$와 Perron function $u=\sup_{v\in\mathcal A}v$를 다시 써요.

- **$\mathcal A\neq\emptyset$.** $\lVert g\rVert_\infty\le C$이고 $\Omega\subset B_{R_0}$이면, $M\ge R_0^2+C$인 $\underline u=|x|^2-M$은 $\Delta\underline u=2n\ge0$이고 $\partial\Omega$에서 $\underline u\le-C\le g$예요. (상수함수 $\min g$도 $\mathcal A$에 들어가요.)
- **$u$는 유한하다** (Gilbarg–Trudinger, p.24). Subharmonic function의 maximum principle에 의해 모든 $v\in\mathcal A$는 $\Omega$에서 $v\le\max_{\partial\Omega}g$예요. 따라서 $\min g\le u\le\max g$예요.

§2의 supremum lemma에 의해 $u$는 sub-mean value inequality를 만족하지만, 아래 증명에서는 이 사실이 필요 없어요.

> [!thm] Theorem A (the Perron function is harmonic)
> $u$는 $\Omega$에서 harmonic이에요.

**증명.** Harmonic은 국소적인 성질이니, 모든 $x_0\in\Omega$ 주변의 공에서 $u$가 어떤 harmonic function과 같다는 걸 보이면 돼요. Harmonic lifting (§3A)으로 $\mathcal A$ 안에서 위로 올라가고, compactness ⑤ (§3B)로 극한을 잡아요.

> [!def] Harmonic lifting
> $v\in\mathcal A$와 $\overline B\subset\Omega$인 공 $B$에 대해, $B$에서는 $V$를 $v|_{\partial B}$의 Poisson integral로, $\Omega\setminus B$에서는 $V:=v$로 둬요. 그러면 $V$는 $B$에서 harmonic이고, $V\ge v$이며 ($B$에서의 comparison), $V\in\mathcal A$예요. Subharmonic function의 lifting은 다시 subharmonic이거든요 (Gilbarg–Trudinger, §2.8 성질 (ii), p.24; Han–Lin, Lemma 6.3, p.126).

![1차원에서의 harmonic lifting](/images/perron/lifting.svg)

*1차원에서는 harmonic이 affine, $C^0$-subharmonic이 convex라서, lifting은 $B$ 위의 $v$를 현(chord)으로 바꾸는 거예요. $V\ge v$이고 $V$도 여전히 convex예요. 고차원에서는 현 대신 Poisson integral이 들어가요.*

**아이디어.** $x_0\in\Omega$와 $\overline{B_{2R}(x_0)}\subset\Omega$인 $R>0$를 고정하고, $v_k(x_0)\to u(x_0)$인 $v_k\in\mathcal A$를 골라요. $v_k$를 $\max(v_k,\min g)$로 바꿔도 여전히 $\mathcal A$에 들어가니, $v_k\ge\min g$라고 가정할 수 있어요. $V_k$를 $B_{2R}(x_0)$에서 $v_k$의 harmonic lifting이라고 하면
$$\Delta V_k=0\ \text{ in }B_{2R}(x_0),\qquad V_k=v_k\ \text{ on }\partial B_{2R}(x_0),\qquad V_k\ge v_k$$
예요. 그러면 $\min g\le V_k\le\max g$예요. 위쪽 bound는 $V_k\in\mathcal A$라서, 아래쪽 bound는 $V_k\ge v_k\ge\min g$라서 나와요. Compactness ⑤에 필요한 것이 바로 이 양쪽 uniform bound예요. Gilbarg–Trudinger도 Theorem 2.12의 증명(p.24)에서 똑같이 $\max(v_n,\inf\varphi)$로 바꾸고, Han–Lin은 $m=\min_{\partial\Omega}\varphi$에 대해 $\max\{m,v_i\}$를 써요 (Lemma 6.4의 증명, p.127).

**Lifting들의 극한.** Compactness ⑤에 의해 어떤 subsequence $V_{k_j}$가 $B_{2R}(x_0)$에서 harmonic $h$로 locally uniformly 수렴해요. $V_k\in\mathcal A$이므로 $V_k\le u$이고, 따라서 $B_R(x_0)$에서 $h\le u$예요. 또 $v_k(x_0)\le V_k(x_0)\le u(x_0)$이고 $v_k(x_0)\to u(x_0)$이므로 $h(x_0)=u(x_0)$예요.

**보조 주장: $B_R(x_0)$에서 $u\equiv h$.** 아니라고 해봐요. 즉 어떤 $y_0\in B_R(x_0)$에서 $u(y_0)>h(y_0)$라고 해요. **문제는** 이거예요. $u$와 $h$를 strong maximum principle로 비교하고 싶은데, $u$에 대해서는 weak한 의미의 (sub-)harmonic이라는 것밖에 몰라요. 빠져나갈 길은 $x_0$와 $y_0$ 두 점 모두에서 $u$에 닿는, **$h$와 $u$ 사이의 또 다른 harmonic function**을 찾는 거예요.

1. $w_k(y_0)\nearrow u(y_0)$인 $w_k\in\mathcal A$를 고르고 $\tilde w_k:=\max(V_k,w_k)\in\mathcal A$로 둬요. 두 $C^0$-subharmonic function의 maximum이에요.
2. $W_k$를 $B_{2R}(x_0)$에서 $\tilde w_k$의 harmonic lifting이라고 하면
$$V_k\le W_k\le u\quad\text{in }B_{2R}(x_0),\qquad V_k(x_0)\le W_k(x_0)\le u(x_0),\qquad w_k(y_0)\le W_k(y_0)\le u(y_0)$$
예요.
3. 다시 subsequence를 잡으면 $W_{k_j}\to\tilde h$이고, $\tilde h$는 $B_R(x_0)$에서 harmonic이며
$$h\le\tilde h\le u,\qquad h(x_0)=\tilde h(x_0)=u(x_0),\qquad h(y_0)< u(y_0)=\tilde h(y_0)$$
예요.

**모순.** $\eta:=h-\tilde h\le0$은 connected인 공 $B_R(x_0)$에서 harmonic이고 내부점 $x_0$에서 최댓값 $0$을 가져요. Strong maximum principle (Evans, Theorem 4(ii), p.27)에 의해 $B_R(x_0)$에서 $\eta\equiv0$인데, $\eta(y_0)<0$이에요. 따라서 $B_R(x_0)$에서 $u\equiv h$이고, $u$는 $x_0$ 근처에서 harmonic이에요. $x_0$는 임의였으므로 **Perron function $u$는 $\Omega$에서 harmonic이에요.** $\blacksquare$

Gilbarg–Trudinger의 Theorem 2.12 (pp.24–25), Han–Lin의 Lemma 6.4 (pp.127–128)와 같은 증명이에요. Han–Lin은 귀류법 대신 직접 보여요. 공 안의 임의의 점 $\bar x$에서 $w(\bar x)=\bar w(\bar x)=u(\bar x)$임을 보이는데, 여기서 $w,\bar w$가 우리의 $h,\tilde h$예요. 그 책은 compactness theorem 대신 Harnack convergence theorem(Theorem 2.9: harmonic function의 단조증가 수열은 한 점에서 bounded이면 locally uniformly 수렴한다)을 써도 된다고 덧붙여요.

### 왜 supremum이 맞는 대상인가

Comparison에 의해 모든 subsolution은 $\partial\Omega$에서 $w\ge g$인 어떤 harmonic $w$보다도 아래에 있어요. 그러니 supremum은 그런 $w$ 전부의 아래에 머물 수 있는 가장 큰 후보예요. 증명은 이것이 harmonic임을 **국소적으로 개선하는(local improvement)** 논증으로 보여요. Harmonic이 아니라면 harmonic lifting으로 더 큰 subsolution을 만들 수 있다는 거예요. 큰 틀에서 viscosity solution과 obstacle problem에서도 같은 메커니즘이 돌아가요.

> [!note] 아직 보이지 않은 것: 경계값
> Theorem A는 $u$가 $\Omega$에서 harmonic이라는 것만 보여요. $x\to x_0\in\partial\Omega$일 때 $u(x)\to g(x_0)$인지는 경계점에 따라 달라요: §§5–7.

---

## 5. Theorem B: regular point에서의 경계값

**경계의 질문.** $x\in\Omega$가 $x_0\in\partial\Omega$로 갈 때 $u(x)\to g(x_0)$일까요?

**아이디어.** $x_0$ 근처에서 $u$를, $x_0$에서 둘 다 경계값을 지나는 supersolution $W^+$와 subsolution $W^-$ 사이에 가둬요. $g(x_0)=0$으로 정규화하면
$$
\tag{$\ast\ast$}
\begin{gathered}\text{if }W^\pm\text{ are super-/subharmonic in }\Omega,\quad W^-\le u\le W^+,\quad W^\pm(x_0)=0,\\ \text{then }u(x)\to0\text{ as }x\to x_0 .\end{gathered}
$$
조이는 일은 $x_0$에서 $W^\pm$의 연속성이 해요. 아래 정의는 $u$나 $g$를 언급하지 않아요. 그런 $W^\pm$를 만들어 주는 것은 그다음의 Theorem B예요.

![두 barrier 사이에 갇힌 u](/images/perron/squeeze.svg)

*$x_0$에서 $\Omega$ 안쪽으로 들어가는 1차원 단면이에요. $u$가 $x_0$에서 둘 다 $0$인 $W^-$와 $W^+$ 사이에 갇혀 있으니 $u(x)\to0$이에요.*

> [!def] Barrier, regular point
> $x_0\in\partial\Omega$에서의 **barrier**는 $\Omega$에서 superharmonic이고
> $$w(x_0)=0,\qquad w>0\ \text{ on }\overline\Omega\setminus\{x_0\}$$
> 인 함수 $w\in C(\overline\Omega)$예요. 어떤 $\rho>0$에 대해 $\overline{B_\rho(x_0)\cap\Omega}$ 위에서 같은 성질을 만족하면 **local barrier**라고 해요. Barrier가 존재하는 경계점을 **regular**, 그렇지 않은 점을 **irregular**라고 해요. (Gilbarg–Trudinger, p.25. 그 책은 **weak** barrier로도 충분하다고 적어요. 즉 $w$가 $\Omega$에서 연속, 양수, superharmonic이고 $x\to x_0$일 때 $w(x)\to0$이면 돼요. Han–Lin, Lemma 6.5 (p.129)는 반대 부호를 써요. $w_{x_0}(x_0)=0$이고 $\partial\Omega\setminus\{x_0\}$에서 $w_{x_0}<0$인 **subharmonic** $w_{x_0}\in C(\overline\Omega)$예요.)

> [!def] Regular point, 두 함수 형태
> $x_0\in\partial\Omega$가 regular일 필요충분조건은, $\Omega$에서 $W^+$는 superharmonic, $W^-$는 subharmonic이고
> $$W^+>0>W^-\ \text{ on }\overline\Omega\setminus\{x_0\},\qquad W^\pm(x_0)=0$$
> 인 $W^\pm\in C(\overline\Omega)$가 존재하는 것이에요. Barrier $w$가 있으면 $W^+=w$, $W^-=-w$로 잡으면 돼요. Gilbarg–Trudinger는 superharmonic $w$ (p.25)를, Han–Lin은 subharmonic $w_{x_0}$ (Lemma 6.5, p.129)를 써요.
>
> 부호 조건은 $\Omega$ 안에서만이 아니라 closure $\overline\Omega\setminus\{x_0\}$ 위에서 필요하고, $W^\pm$는 $\overline\Omega$ 전체에서 연속이어야 해요. 증명에서 $x_0$를 피하는 compact set 위에서 $\pm W^\pm$의 최솟값을 잡는데, 그게 양수여야 하거든요.

> [!thm] Theorem B (a barrier gives the boundary value) — Gilbarg–Trudinger, Lemma 2.13 (pp.25–26); 아이디어 $(\ast\ast)$를 엄밀하게
> $x_0$에서 barrier $w$가 존재하면, Perron function은 $x\to x_0$일 때 $u(x)\to g(x_0)$를 만족해요. 같은 말로, $x_0$가 regular point이면 $\displaystyle\lim_{\Omega\ni x\to x_0}u(x)=g(x_0)$예요.

> [!proof]- Proof
> $\varepsilon>0$을 잡고, $x\in\partial\Omega$, $|x-x_0|< \delta$이면 $|g(x)-g(x_0)|< \varepsilon$인 $\delta>0$를 골라요. 그다음 $\overline\Omega\setminus B_\delta(x_0)$에서 $Kw\ge2\max|g|$인 $K$를 골라요. $w$가 그 compact set에서 양의 최솟값을 가지므로 가능해요. 함수
> $$W^{\pm}:=g(x_0)\pm\big(\varepsilon+Kw\big)$$
> 는 $\partial\Omega$에서 $W^-\le g\le W^+$를 만족해요. $W^-$는 subharmonic이라 $W^-\in\mathcal A$이고, 따라서 $W^-\le u$예요. $W^+$는 superharmonic이라 comparison에 의해 모든 $v\in\mathcal A$가 $v\le W^+$를 만족하고, 따라서 $u\le W^+$예요. 그러므로
> $$|u(x)-g(x_0)|\le\varepsilon+Kw(x)\ \longrightarrow\ \varepsilon\qquad(x\to x_0)$$
> 이고 $\varepsilon$은 임의예요. 정규화 $g(x_0)=0$을 $\varepsilon$만큼의 여유로 바꾼 $(\ast\ast)$예요. (Gilbarg–Trudinger의 증명이고, 그 책의 $k$가 우리의 $K$예요. Han–Lin의 Lemma 6.5 증명도 $\varphi(x_0)\mp\varepsilon\pm Kw_{x_0}$로 똑같아요.) $\blacksquare$

### Theorem B를 ε–δ 논증으로

같은 증명을 두 단계로 나눠 볼게요. 먼저 $x_0$ 근처에서의 양쪽 bound (Q), 그다음 조이기예요. $W^\pm$를 두 함수 형태의 것으로 두고, $\varepsilon>0$에 대해
$$|g(x)-g(x_0)|< \varepsilon\qquad\text{for }x\in\partial\Omega,\ |x-x_0|\le\delta$$
인 $\delta>0$를 골라요.

**주장.** 상수 $C_1,C_2>0$가 있어서
$$
\tag{Q}
g(x_0)-\varepsilon+C_2W^-\ \le\ u\ \le\ g(x_0)+\varepsilon+C_1W^+\qquad\text{in }\Omega\cap B_\delta(x_0)
$$
가 성립해요.

**(Q)에서 Theorem B로.** $W^\pm$는 $x_0$에서 연속이고 $W^\pm(x_0)=0$이므로, $0< \tilde\delta< \delta$가 있어서
$$|W^\pm(x)|=|W^\pm(x)-W^\pm(x_0)|< \frac{\varepsilon}{\max(C_1,C_2)}\qquad\text{for }x\in B_{\tilde\delta}(x_0)\cap\overline\Omega$$
예요. 그러면 (Q)에 의해 $x\in B_{\tilde\delta}(x_0)\cap\Omega$에서 $|u(x)-g(x_0)|\le2\varepsilon$이고, $\varepsilon$은 임의였어요. $C_1,C_2$는 $\varepsilon$에 의존해도 괜찮아요. $\tilde\delta$를 그 뒤에 고르니까요.

**(Q)의 증명.** $M:=\max_{\partial\Omega}|g|$로 둬요. Maximum principle에 의해 모든 $v\in\mathcal A$는 $\Omega$에서 $v\le M$이고, $|u|\le M$이에요. 지금 증명하려는 게 $u$의 경계값이니, 비교는 $\overline\Omega$에서 연속이고 $\partial\Omega$에서 $g$ 아래에 있는 $\mathcal A$의 원소들과 해요. (Q)의 두 쪽은 **서로 다른** 논증이 필요해요.

**위쪽 bound — 각 $v\in\mathcal A$에 대한 comparison.** $m:=\min_{\overline\Omega\cap\partial B_\delta(x_0)}W^+>0$, $C_1:=2M/m$으로 둬요. (이 집합이 비어 있으면 아래 두 번째 조건은 공허하게 참이에요.)
- $\partial\Omega\cap\overline{B_\delta(x_0)}$에서: $v\le g\le g(x_0)+\varepsilon\le g(x_0)+\varepsilon+C_1W^+$.
- $\overline\Omega\cap\partial B_\delta(x_0)$에서: $v-g(x_0)\le2M\le C_1W^+$.

따라서 $\partial(\Omega\cap B_\delta(x_0))$에서 $v\le g(x_0)+\varepsilon+C_1W^+$예요. 왼쪽은 $C^0$-subharmonic, 오른쪽은 superharmonic이고, 둘 다 closure에서 연속이에요. 그 차이는 sub-mean value inequality를 만족하므로, maximum principle에 의해 이 부등식은 $\Omega\cap B_\delta(x_0)$에서도 성립해요 (Han–Lin, Lemma 6.2). $v\in\mathcal A$에 대해 supremum을 잡으면
$$u\le g(x_0)+\varepsilon+C_1W^+\qquad\text{in }\Omega\cap B_\delta(x_0)$$
예요. 이쪽은 국소적이에요. $W^+$를 $\overline{\Omega\cap B_\delta(x_0)}$ 위에서만 써요.

**아래쪽 bound — $\mathcal A$에 속함을 보이기.** Supremum의 아래쪽 bound는 원소 하나를 보여주면 나와요. $m':=\min_{\partial\Omega\setminus B_\delta(x_0)}(-W^-)>0$, $C_2:=2M/m'$, 그리고
$$\underline w:=g(x_0)-\varepsilon+C_2W^-$$
로 둬요. 그러면 $\underline w\in C(\overline\Omega)$는 $\Omega$에서 $C^0$-subharmonic이에요. $\partial\Omega\cap B_\delta(x_0)$에서는 $\underline w\le g(x_0)-\varepsilon\le g$이고, $\partial\Omega\setminus B_\delta(x_0)$에서는 $\underline w\le g(x_0)-2M\le-M\le g$예요. 따라서 $\underline w\in\mathcal A$이고
$$g(x_0)-\varepsilon+C_2W^-\le u\qquad\text{in all of }\Omega$$
예요. 이쪽은 전역적이에요. $W^-$가 $\overline\Omega$ 전체에서 필요해요. Local barrier는 다음 lemma처럼 먼저 확장해야 해요. $\blacksquare$

이것도 Gilbarg–Trudinger의 Lemma 2.13, Han–Lin의 Lemma 6.5의 증명을 $\varepsilon$과 $\delta$로 쓴 거예요.

### Local barrier, 그리고 irregular point

> [!lem] Lemma — local barrier면 충분하다
> $x_0\in\partial\Omega$가 regular일 필요충분조건은 $x_0$에 local barrier가 존재하는 것이에요.

> [!proof]- Proof
> ($\Rightarrow$) 당연해요.
>
> ($\Leftarrow$) $W^+$를 $B_\rho(x_0)\cap\Omega$ 위의 local barrier라 하고 $m:=\inf_{\partial B_\rho(x_0)\cap\Omega}W^+$로 둬요. $x_0$를 포함하지 않는 compact set $\partial B_\rho(x_0)\cap\overline\Omega$ 위에서 $W^+>0$이므로 $m>0$이에요. $M>0$을 고정하고
> $$\tilde W^+:=\begin{cases}\min\big(M,\ \tfrac Mm W^+\big)&\text{in }B_\rho(x_0)\cap\overline\Omega,\\[2pt] M&\text{elsewhere in }\overline\Omega\end{cases}$$
> 로 둬요. 공 안에서 $\tilde W^+$는 두 superharmonic function의 minimum이에요. $\partial B_\rho(x_0)$에서는 $\tfrac Mm W^+\ge M$이므로 $M$과 같아요. 공 밖에서는 상수 $M$이에요. 따라서 $\tilde W^+$는 연속이에요. 구면을 가로질러서도 superharmonic인데, 그 점들에서 최댓값 $M$을 가지므로 mean value inequality가 자명하게 성립하기 때문이에요. 또 $\tilde W^+(x_0)=0$이고 다른 곳에서는 $\tilde W^+>0$이니 전역 barrier예요. 대칭적으로 $\tilde W^-=\max\big(-M,\tfrac Mm W^-\big)$가 local subharmonic $W^-$를 확장해요. $\blacksquare$
>
> Gilbarg–Trudinger (p.25)도 같은 구성을 하는데, $M=m$으로 두고 $m:=\inf_{N\setminus B}w$를 구면이 아니라 annulus $N\setminus B$ 전체에서 잡아요. 즉 $\overline\Omega\cap B$에서 $\bar w=\min(m,w)$, $\overline\Omega\setminus B$에서 $\bar w=m$이에요. Annulus를 쓰면 $\partial B$를 가로지르는 superharmonicity가 finite-minimum 성질에서 바로 나와요. 어느 쪽이든 돼요.

**Irregular point의 예.** $\mathbb R^3$에서 충분히 뾰족하게 안으로 들어간 **cusp**의 끝점 $x_0$에서는, potential의 서로 다른 level set들이 $x_0$에서 만나요. $u=10^{-10}$까지 모든 높이의 level set이 끝점에 닿으니, $u$는 거기서 극한을 갖지 않아요.

> [!rmk] 어떤 cusp가 irregular인가
> Irregularity는 차원과, $x_0$ 근처에서 complement가 얼마나 얇은지에 달려 있어요.
> - **Zaremba**: $\mathbb R^n$ ($n\ge2$)에서 구멍 뚫린 공의 중심은 irregular예요. $|x|=1$에서 $g=0$, $g(0)=1$로 두면 Perron function은 $u\equiv0$이에요.
> - **Lebesgue의 예**: $\mathbb R^3$에서 충분히 뾰족하게 안으로 들어간 cusp의 끝점은 irregular예요 (Gilbarg–Trudinger, p.27).
> - $\mathbb R^2$에서는 irregular인 cusp가 없어요. $z_0$ 중심의 극좌표 $(r,\theta)$에 대해, 어떤 근방 $N$에서 $\Omega\cap N$ 위에 $\theta$의 single-valued branch가 존재한다고 해요. 그러면
> $$w=-\operatorname{Re}\frac{1}{\log z}=-\frac{\log r}{\log^2r+\theta^2}$$
> 은 $z_0$에서의 weak local barrier예요 (Gilbarg–Trudinger, p.26). 예를 들어 $z_0$가 $\Omega$ 밖에 놓인 호의 끝점이면 이게 적용돼요. 그래서 평면에서는 $\Omega$의 complement의 모든 component가 한 점보다 크기만 하면 Dirichlet problem이 풀려요.
>
> 일반적으로는 **Wiener's criterion**이, $x_0$ 근처에서 $\Omega^c$의 capacity들로 이루어진 급수의 발산으로 regular point를 특징지어요.

---

## 6. 어떤 점이 regular인가: exterior sphere와 exterior cone

> [!def] Exterior sphere condition
> 1. 모든 $x_0\in\partial\Omega$에 대해 $\rho>0$와 $y_0\in\Omega^c$가 있어서
> $$B_\rho(y_0)\subset\Omega^c,\qquad\overline{B_\rho(y_0)}\cap\overline\Omega=\{x_0\}$$
> 이면 $\Omega$가 **exterior sphere condition**을 만족한다고 해요.
> 2. $\rho$를 $x_0$와 무관하게 잡을 수 있으면 **uniform** exterior sphere condition을 만족한다고 해요.

**예.** $\Omega$가 $\partial\Omega\in C^2$인 bounded open domain이면, $\Omega$는 uniform exterior sphere condition을 만족해요. ($C^{1,1}$이면 충분해요.)

> [!lem] Lemma — exterior sphere $\Rightarrow$ regular
> $\Omega$가 $x_0\in\partial\Omega$에서 exterior sphere condition을 만족하면 $x_0$는 regular예요.

> [!proof]- Proof
> $B_R(y_0)\subset\Omega^c$이고 $\overline{B_R(y_0)}\cap\overline\Omega=\{x_0\}$인 $R>0$, $y_0$를 잡으면, $\overline\Omega\setminus\{x_0\}$에서 $|x-y_0|>R$예요.
> $$w(x):=\begin{cases}R^{2-n}-|x-y_0|^{2-n}, & n\ge3,\\[2pt] \log\dfrac{|x-y_0|}{R}, & n=2\end{cases}$$
> 로 두면, $y_0\notin\overline\Omega$이므로 $w$는 $\Omega$에서 harmonic이고, $w(x_0)=0$, $\overline\Omega\setminus\{x_0\}$에서 $w>0$이에요. 따라서 $w$는 barrier이고, $W^-=-w$가 그 subharmonic 짝이에요. Gilbarg–Trudinger의 식 (2.34) (p.27)예요. $\blacksquare$
>
> 이 barrier는 fundamental solution을 "자르고 뒤집은" 거예요. $|x-y_0|^{2-n}$을 높이 $R^{2-n}$에서 자르고 부호를 뒤집었어요. $n=2$에서는 거듭제곱 공식이 퇴화해서 $\log$를 써요.

![Exterior ball에서 만든 barrier](/images/perron/exterior-sphere.svg)

*Barrier $w$는 $|x-y_0|$에만 의존해요. $\Omega$ 안의 level set은 $y_0$ 중심의 구면 조각이고, 닿는 점 $x_0$에서만 $w=0$, $\overline\Omega$의 나머지에서는 $w>0$이에요.*

> [!def] Exterior cone condition
> 단위벡터 $e$와 $\theta\in(0,\pi/2)$에 대해
> $$C_{x_0,\theta,e}=\big\{x\ne x_0:\ \langle x-x_0,e\rangle>|x-x_0|\cos\theta\big\}$$
> 를 꼭짓점 $x_0$, 축 $e$, 반각 $\theta$인 open cone이라고 해요. 어떤 cone과 $\rho>0$에 대해
> $$\overline{C_{x_0,\theta,e}}\cap\overline{B_\rho(x_0)}\cap\overline\Omega=\{x_0\}$$
> 이면 $\partial\Omega$가 $x_0$에서 **exterior cone condition**을 만족한다고 해요. 특히 $C_{x_0,\theta,e}\cap B_\rho(x_0)\subset\Omega^c$예요. Gilbarg–Trudinger (Problem 2.12, p.29)는 같은 것을 꼭짓점이 $x_0$이고 $\overline K\cap\overline\Omega=\{x_0\}$인 **유한한** 직원뿔 $K$로 서술해요.
>
> Exterior ball은 그런 cone을 포함하므로, 이 조건은 exterior sphere condition보다 약해요. 예를 들어 L자 모양 domain의 안쪽으로 꺾인 모서리에서는 exterior ball이 없지만 이 조건은 성립하고, 모든 Lipschitz boundary에서도 성립해요.

> [!exercise] Exterior cone $\Rightarrow$ regular
> $\partial\Omega$가 $x_0\in\partial\Omega$에서 exterior cone condition을 만족하면, $x_0$는 regular boundary point예요.
>
> **힌트:** $r=|x-x_0|$, $\theta=\dfrac{x-x_0}{|x-x_0|}$에 대해 $r^\alpha Y(\theta)$ 꼴을 시도해 보세요. 구면 위의 eigenvalue problem이 나와요.

Gilbarg–Trudinger의 Problem 2.12 (p.29)이고, 같은 힌트로 $w=r^\lambda f(\theta)$ 꼴의 local barrier를 제시해요. 여기서는 풀지 않을게요.

> [!rmk] Han–Lin에서 조심할 부호 (pp.129–130)
> Han–Lin은 Lemma 6.5의 barrier로 $w_{x_0}(x)=\Gamma(x-y_0)-\Gamma(x_0-y_0)$를 잡는데, 이건 subharmonic이고 $\partial\Omega\setminus\{x_0\}$에서 **음수**여야 해요. 그런데 그 책의 fundamental solution (§1.3, p.8)은 $n\ge3$에서 $\Gamma(a,x)=\frac{1}{\omega_n(2-n)}|a-x|^{2-n}$, $n=2$에서 $\frac{1}{2\pi}\log|a-x|$라서 $|a-x|$에 대해 **증가**해요. 그러면 인쇄된 $w_{x_0}$는 $\overline\Omega\setminus\{x_0\}$에서 양수예요. 그 책의 $\Gamma$로 쓰면 Lemma 6.5의 barrier는 $\Gamma(x_0-y_0)-\Gamma(x-y_0)$이고, 이건 양의 상수배를 빼면 §8 exterior sphere 증명의 $w$에 대한 $-w$예요. $\Gamma$가 Evans처럼 $-\Delta$의 양수이고 감소하는 fundamental solution을 뜻한다면 인쇄된 식이 맞아요.

### Barrier와 Hopf's lemma

Exterior ball은 $x_0$에서 $0$이고 $\overline\Omega$의 나머지에서 양수인 harmonic function을 줘요. Hopf's lemma (Evans §6.4.2)는 **interior** ball을 써서 $x_0$에서의 normal derivative를 통제하는 비교 함수를 줘요. 둘 다 $\partial\Omega$에 한 점에서 닿는 공을, 명시적인 radial (sub)harmonic function을 통해 경계에 대한 정량적인 명제로 바꿔요.

---

## 7. Main theorem의 조립

> [!thm] Main theorem (solvability of the Dirichlet problem)
> $\Omega$가 bounded라고 해요. $\partial\Omega$의 모든 점이 regular이면 — 특히 $\Omega$가 exterior sphere condition을 만족하면, 예를 들어 $\partial\Omega\in C^2$이면 — 모든 $g\in C(\partial\Omega)$에 대해 Perron function이 $(\ast)$를 푸는 유일한 $u\in C^2(\Omega)\cap C(\overline\Omega)$예요.
>
> 역으로, 모든 연속인 $g$에 대해 $(\ast)$가 풀리면 모든 경계점이 regular예요.

> [!proof]- Proof
> **존재.** Theorem A (§4)에 의해 $u$는 $\Omega$에서 harmonic이에요. Theorem B (§5)에 의해 모든 regular $x_0\in\partial\Omega$에서 $x\to x_0$일 때 $u(x)\to g(x_0)$예요. 모든 경계점이 regular이면 $\partial\Omega$에서 $u:=g$로 두면 $u\in C(\overline\Omega)$가 $(\ast)$를 풀어요. Exterior sphere condition이 있으면 §6의 lemma에 의해 모든 경계점이 regular예요.
>
> **유일성.** 두 해의 차는 $\Omega$에서 harmonic, $\overline\Omega$에서 연속, $\partial\Omega$에서 $0$이므로 maximum principle에 의해 $0$이에요.
>
> **역.** $x_0\in\partial\Omega$를 고정하고 $w$를 $g(x)=|x-x_0|$에 대한 $(\ast)$의 해라고 해요. 그러면 $w$는 harmonic이고 $w(x_0)=0$이며, $\overline\Omega\setminus\{x_0\}$에서 $w>0$이에요. $\partial\Omega\setminus\{x_0\}$에서는 $g>0$이라서, $\Omega$에서는 $w\ge0$이고 $w\not\equiv0$이라 strong maximum principle에 의해서예요. 따라서 $w$는 $x_0$에서의 barrier예요 (Gilbarg–Trudinger, Theorem 2.14, p.26). $\blacksquare$

---

## 8. 관련 주제

둘 다 main theorem에는 필요 없어요. §8.1은 Perron's method가 fully nonlinear 설정에서도 살아남는 이유를, §8.2는 같은 "극단의 sub/supersolution" 아이디어를 obstacle problem에 쓰는 걸 보여줘요.

### 8.1 Perron's method와 viscosity solution

볼록한 곡선에 포물선이 위에서 한 점으로 닿는 그림을 떠올려 보세요. "weak한 의미에서 $u''\ge0$"이라는 거예요. $u$를 미분하는 대신, $u$에 닿는 매끄러운 함수로 $u$를 시험해요.

> [!def] $\Delta u=0$의 viscosity sub-/supersolution
> 1. $u\in\mathrm{USC}(\Omega)$가 **viscosity subsolution**이라는 것은, 모든 $x_0\in\Omega$와
> $$u(x)-\varphi(x)\ \le\ u(x_0)-\varphi(x_0)=0\quad\text{near }x_0$$
> 인 (즉 $\varphi$가 $x_0$에서 $u$에 위에서 닿는) 모든 $\varphi\in C^2$에 대해 $\Delta\varphi(x_0)\ge0$인 것이에요.
> 2. $u\in\mathrm{LSC}(\Omega)$가 **viscosity supersolution**이라는 것은, 모든 $x_0$와 $x_0$에서 $u$에 아래에서 닿는 모든 $\varphi\in C^2$에 대해 $\Delta\varphi(x_0)\le0$인 것이에요. $-u$가 viscosity subsolution인 것과 같아요.
> 3. $u\in C(\Omega)$가 viscosity subsolution이면서 **동시에** viscosity supersolution이면 **viscosity solution**이에요.

**왜 이게 맞는 개념인가.** $u\in C^2$이고 $\varphi$가 $x_0$에서 $u$에 위에서 닿으면, $\varphi-u$는 $x_0$에서 local minimum을 가지므로 $\Delta\varphi(x_0)\ge\Delta u(x_0)$예요. 따라서 classical subharmonic function은 모두 viscosity subsolution이에요. 이 정의는 도함수를 $\varphi$로 옮겨요. $H^1$ weak formulation이 도함수를 test function으로 옮기는 것과 같은데, 부분적분 대신 점별 부등식을 통해서 옮긴다는 점이 달라요. 연속인 $u$와 Laplacian에 대해서는 viscosity subsolution이 정확히 §2의 $C^0$-subharmonic function이에요. Gilbarg–Trudinger의 Epilogue (p.507)도 viscosity sub-/supersolution을 이렇게 정의하되 $x_0$ 근처가 아니라 전역적으로 닿게 하고, linear equation에 대해서는 이 개념이 그 책의 comparison 정의(§2.8, §6.3)와 일치한다고 적어요. 그래서 $\Delta u=0$의 연속인 viscosity solution은 $C^0$-harmonic이고, 따라서 classical하게 harmonic이에요 (§3A; Gilbarg–Trudinger, Theorem 2.7). Han–Lin (Definition 5.1, p.100)과 Caffarelli–Cabré (Definition 2.3, p.12)도 같은 "닿는" 정의를 쓰지만, **연속인** $u$에 대해서만이에요. Caffarelli–Cabré는 (p.11) 두 조건을 모두 만족하는 연속함수는 $\Delta$에 대해 harmonic이라고 덧붙이고, 증명은 독자에게 남겨요. 위의 semicontinuous 버전은 Crandall–Ishii–Lions의 *User's guide*의 설정이에요.

> [!lem] Lemma (suprema of viscosity subsolutions)
> $u_\alpha$ ($\alpha\in I$)가 viscosity subsolution이고 $u:=\sup_\alpha u_\alpha$가 locally bounded above라고 해요. 그러면 그 **upper semicontinuous envelope**
> $$u^{\ast}(x)=\limsup_{y\to x}u(y)$$
> 는 viscosity subsolution이에요 (Crandall–Ishii–Lions, *User's guide*, §4 참고). 유한 개의 $u_\alpha$라면 envelope이 필요 없고 $u$ 자체가 viscosity subsolution이에요. 연속인 subsolution 두 개에 대해서는 Caffarelli–Cabré, Proposition 2.7 (p.14)이에요.

Envelope을 뺄 수는 없어요. $u$ 자체는 upper semicontinuous가 아닐 수 있거든요. §2의 family $\max(-1,\varepsilon\log|x|)$는 viscosity subsolution들로 이루어져 있는데, 그 supremum은 $0$에서 upper semicontinuous가 아니고 $u^{\ast}\equiv0$이에요.

Supremum에 대한 이런 안정성 덕분에 Perron's method가 fully nonlinear equation의 viscosity solution으로 옮겨 가요. Comparison principle을 이용해 이것을 보인 사람이 Ishii예요 (Gilbarg–Trudinger, Epilogue, p.507; Caffarelli–Cabré, Notes to Chapter 5, p.49).

#### Weak solution의 세 가지 개념

| 개념 | 시험 대상 | 무엇에 대해 극한으로 넘어가나 |
|---|---|---|
| $H^1$-weak | 부분적분한 뒤의 $v\in H^1_0$ | weak convergence, energy bound |
| comparison / Perron | 공 위의 harmonic function | supremum, locally uniform limit |
| viscosity | 한 점에서 닿는 $C^2$ 함수 | supremum과 infimum (envelope 통해), uniform limit |

Laplacian에 대해서는 셋 다 내부에서 classical harmonic function을 줘요. 차이는 극한에서 무엇이 살아남느냐예요. 부분적분에는 divergence 구조가 필요하지만, "닿기"에는 아무것도 필요 없어요. 그래서 fully nonlinear equation에는 viscosity solution이 자연스러운 개념이고, Perron's method가 그쪽으로 옮겨 가는 거예요.

### 8.2 Obstacle problem에서의 Perron's method

Obstacle problem의 해 $u$ ($K=\{v\in H^1_0(\Omega):v\ge\varphi\}$ 위에서 energy $\frac12\int_\Omega|\nabla v|^2$를 최소화하는 것)를 $\varphi$ 위에 놓인 가장 작은 supersolution으로 쓸 수 있어요.
$$
u(x)=\inf\big\{v(x): -\Delta v\ge0\text{ in }\Omega,\ v\ge\varphi\text{ in }\Omega,\ v=0\text{ on }\partial\Omega\big\}.
$$
이게 Perron/viscosity의 관점이에요. 점별 infimum은 lower semicontinuous envelope이나 superharmonic envelope으로 해석해야 할 수 있어요. 여기서는 아이디어만 적고, 기술적인 구성은 다루지 않을게요.

---

## 생각해 볼 문제

> [!q] Subharmonic function
> 1. **Semicontinuity.** Sub-mean value inequality를 만족하는 upper semicontinuous function에 대해 maximum principle을 증명해 보세요. Lower semicontinuous이면 증명의 정확히 어디서 깨지나요?
> 2. **Comparison $\iff$ mean value inequality.** 연속인 $u$에 대해 §2의 예의 양방향을 증명해 보세요.
> 3. **Viscosity $\iff$ mean value inequality.** 연속인 $u$에 대해 sub-mean value inequality가 viscosity subsolution 성질을 함의함을 보이세요. 역은 더 어려워요.

> [!q] Perron function
> 1. **Theorem A 증명의 아래쪽 bound.** $v_k$를 $\max(v_k,\min g)$로 바꾸지 않으면 증명이 어디서 깨질까요?
> 2. **Harmonic lifting.** $C^0$-subharmonic $v$의 lifting $V$가 $\partial B$ 위의 점을 포함해 $\Omega$에서 $C^0$-subharmonic임을 증명해 보세요.

> [!q] 경계값
> 1. **경계값.** 어떤 경계점이 regular인가요? §6의 exterior sphere, exterior cone condition과 비교해 보세요.
> 2. **Barrier lemma의 비대칭.** (Q)의 아래쪽 bound는 왜 $B_\delta(x_0)\cap\Omega$에서의 comparison으로 증명할 수 없을까요? $\partial\Omega\cap B_\delta(x_0)$ 위에서 $u$에 대해 무엇을 알아야 할까요?
> 3. **Zaremba.** $B_1(0)\setminus\{0\}$에서 $|x|=1$일 때 $g=0$, $g(0)=1$이면 Perron function은 왜 $\equiv0$일까요? (Bounded harmonic function의 isolated singularity는 removable이에요.)
> 4. **2차원.** $\mathbb R^2$에서는 왜 안으로 들어간 cusp가 irregular point를 만들지 않을까요? Slit의 끝점에서 barrier를 직접 적어 보세요.
> 5. **Exterior cone.** $Y$는 구면의 어느 부분에서 살고, 거기서 어떤 경계조건을 만족해야 할까요?

---

## 참고문헌

- D. Gilbarg, N. S. Trudinger, *Elliptic Partial Differential Equations of Second Order*, Springer (Classics in Mathematics), §2.8, Epilogue.
- Q. Han, F. Lin, *Elliptic Partial Differential Equations*, 2nd ed., AMS Courant Lecture Notes 1, 2011, §6.1, §5.
- L. A. Caffarelli, X. Cabré, *Fully Nonlinear Elliptic Equations*, AMS Colloquium Publications 43, 1995, Ch. 2.
- L. C. Evans, *Partial Differential Equations*, 2nd ed., AMS, 2010, §2.2 (배경).
- M. G. Crandall, H. Ishii, P.-L. Lions, "User's guide to viscosity solutions of second order partial differential equations", *Bull. AMS* 27 (1992), 1–67. [arXiv:math/9207212](https://arxiv.org/abs/math/9207212)
- O. Perron, "Eine neue Behandlung der ersten Randwertaufgabe für $\Delta u=0$", *Math. Z.* 18 (1923), 42–54.
