---
title: "예시 글: 서식과 수식 확인용"
date: 2026-12-06
description: "사이트가 제대로 보이는지 확인하는 예시 글입니다. 확인 후 지우세요."
tags: ["예시"]
draft: false
---

이 글은 사이트가 제대로 동작하는지 확인하기 위한 예시예요. 확인이 끝나면 이 파일(`content/posts/sample.md`)을 지우면 됩니다.

## 인라인 수식

본문 안에서는 $i\partial_t u + \Delta u = 0$ 처럼 달러 기호 하나로 씁니다. 아래첨자 $u_{n}$ 이나 $\|u\|_{L^2}$ 같은 것도 그대로 써요.

## 별도 줄 수식

$$
\|e^{it\Delta} f\|_{L^\infty(\mathbb{R}^d)} \le C\, |t|^{-d/2}\, \|f\|_{L^1(\mathbb{R}^d)}
$$

## 그 밖의 서식

> 인용문은 이렇게 보입니다.

- 목록 하나
- 목록 둘

**굵게**, *기울임*, [링크](https://example.org).

## 수학 상자

Obsidian의 callout 문법을 그대로 쓰면 이렇게 보여요.

> [!definition] Dispersive equation
> 해의 서로 다른 진동수 성분이 서로 다른 속도로 퍼져 나가는 evolution equation을 말합니다.

> [!theorem] Dispersive estimate
> 모든 $t \neq 0$에 대해 다음이 성립합니다.
> $$\|e^{it\Delta} f\|_{L^\infty} \lesssim |t|^{-d/2} \|f\|_{L^1}$$

> [!proof]- 증명 보기
> Fundamental solution을 직접 계산하면 됩니다.

> [!example]
> $d = 1$이면 decay rate는 $|t|^{-1/2}$입니다.

> [!remark]
> `-`를 붙이면 처음에 접힌 상자, `+`를 붙이면 펼쳐진 상자가 돼요.

각주도 쓸 수 있어요.[^1]

[^1]: 이렇게 글 맨 아래에 모여요.
