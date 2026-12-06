---
title: "경계만 알면 안쪽을 채울 수 있을까: Perron's method"
date: 2026-12-06
description: 가능한 후보를 전부 모아 그중 가장 큰 것을 고르면, 그게 답이 된다.
tags:
  - PDE
  - harmonic function
  - Perron's method
toc: true
draft: false
---

<!--
✍️ 뼈대만 잡아둔 초안이에요. 이런 회색 주석 안의 메모는 사이트에 안 보여요. 다 쓰면 지우고 draft: false 로.
독자: Laplacian과 harmonic function을 들어본 이공계 학부생 정도.
분량: 3,000~5,000자. 수식은 꼭 필요한 것만.
재료: vault의 01_Concepts/PDE/Perron's method.md (§ 번호는 그 노트 기준)
제목 후보:
  - 경계만 알면 안쪽을 채울 수 있을까: Perron's method
  - 아래에서 받치는 모든 함수의 꼭대기 — Perron's method
  - 가장 큰 후보가 답이 되는 이유
-->

<!-- 리드 (2~3문장): 질문 하나로 시작해서 이 글의 답을 미리 말해주기.
예: "원판 테두리의 온도만 정해져 있을 때, 안쪽 온도는 어떻게 정해질까? 1923년 Perron은 이상한 방법을 제안했다. 가능한 후보를 전부 모아 그중 가장 큰 것을 고르는 것." -->

## 문제: 경계값만 주어진 Dirichlet problem

<!-- 물리적 그림 먼저(정상 상태의 온도, 테두리를 고정한 막) → 그다음 수식. 노트 §2 -->

$$
\begin{cases}
\Delta u = 0 & \text{in } \Omega,\\
u = g & \text{on } \partial\Omega,
\end{cases}
\qquad g \in C(\partial\Omega)
$$

<!-- 왜 어려운가: g가 연속이기만 하면 되고, Ω가 아무 bounded domain이어도 되게 하고 싶다. -->

## 아이디어: 아래에서 받치는 모든 함수의 꼭대기

<!-- subharmonic = mean value보다 작거나 같은 함수 = "harmonic 함수 아래에 깔리는 함수". 노트 §3 -->

> [!def] Subharmonic function
> <!-- C^0-subharmonic의 정의 (노트 §3 def) -->

> [!def] Perron function
> $$u(x) := \sup\{\, v(x) : v \text{ is subharmonic in } \Omega,\ v \le g \text{ on } \partial\Omega \,\}$$

<!-- 왜 sup인가 (노트 §5 "Why a supremum is the right object"): 모든 후보는 진짜 해 아래에 있으니, 가장 큰 후보가 답일 수밖에 없다. -->

## 왜 그 꼭대기가 harmonic이 되는가

<!-- 핵심 한 가지만: harmonic lifting(공 안에서 Poisson integral로 바꿔치기). 안 harmonic하면 lifting으로 더 큰 후보를 만들 수 있다 → 모순. 노트 §5 -->

> [!def] Harmonic lifting
> <!-- 노트 §5 def를 쉬운 말로 -->

> [!proof]- 증명의 흐름
> <!-- 3~4줄 요약. 엄밀한 증명은 참고문헌으로 넘기기 -->

## 경계에서는 무슨 일이 생길 수 있나

<!-- 여기가 이 글의 재미 포인트. 안쪽은 늘 harmonic인데, 경계값이 안 맞을 수 있다! 노트 §7 -->

> [!ex] Zaremba의 구멍 뚫린 공
> <!-- punctured ball, g = 0 on |x|=1, g(0) = 1 → Perron function은 u ≡ 0. 중심에서 경계값 1을 못 맞춘다. 그림 하나 있으면 좋음 -->

<!-- barrier = 경계점에서 "여기로 정확히 내려온다"를 보장하는 보조 함수. regular point. Lebesgue cusp(3차원)도 한 줄 언급 -->

> [!thm] Solvability of the Dirichlet problem
> <!-- 노트 §9: 모든 경계점이 regular(예: exterior sphere condition)면 해가 존재하고 유일하다 -->

## 100년이 지나도 쓰이는 이유

<!-- 부분적분을 한 번도 안 쓴다 → weak formulation이 없는 nondivergence/fully nonlinear equation에도 통한다. HJB, Monge–Ampère, viscosity solution. 노트 §1, §6 -->

## 맺으며

<!-- 리드의 질문으로 돌아가서 한 문단. -->

---

**더 읽을거리**
- D. Gilbarg, N. S. Trudinger, *Elliptic Partial Differential Equations of Second Order*, §2.8
- Q. Han, F. Lin, *Elliptic Partial Differential Equations*, Ch. 6
- L. A. Caffarelli, X. Cabré, *Fully Nonlinear Elliptic Equations*
