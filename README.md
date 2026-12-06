# 수학 블로그 (Hugo + KaTeX + GitHub Pages)

## 처음 한 번만: 사이트 올리기

1. GitHub에서 새 저장소를 만듭니다.
   - 이름을 `아이디.github.io`로 하면 주소가 `https://아이디.github.io/`가 됩니다.
   - 다른 이름(예: `math-blog`)이면 `https://아이디.github.io/math-blog/`가 됩니다.
2. 이 폴더 전체를 그 저장소의 `main` 브랜치에 올립니다.
   ```
   git init
   git add .
   git commit -m "first commit"
   git branch -M main
   git remote add origin https://github.com/아이디/저장소이름.git
   git push -u origin main
   ```
3. 저장소 **Settings → Pages → Build and deployment → Source**를 **GitHub Actions**로 바꿉니다.
4. **Actions** 탭에서 배포가 끝나면(1~2분) 사이트 주소로 들어가 확인합니다.

이후로는 `main`에 push할 때마다 자동으로 다시 배포됩니다.

## 사이트 정보 바꾸기

- 사이트 이름, 한 줄 소개, 이름: `hugo.toml`의 `title`, `description`, `author`
- 첫 화면 소개 문구: `content/_index.md`
- 소개 페이지: `content/about.md`
- 디자인: `static/css/style.css`

## 글 쓰기

`content/posts/` 안에 `.md` 파일을 하나 만들면 글 하나가 됩니다. 파일 맨 위에 아래 머리말을 붙입니다.

```
---
title: "글 제목"
date: 2026-12-06
description: "목록에 보일 한두 줄 요약"
tags: ["dispersive PDE"]
draft: false
---

본문...
```

- `draft: true`면 사이트에 올라가지 않습니다. 다 쓰면 `false`로 바꾸세요.
- 수식은 Obsidian과 똑같이 씁니다: 인라인 `$...$`, 별도 줄 `$$...$$`.
- 이미지는 `static/images/`에 넣고 `![설명](/images/파일.png)`로 넣습니다.
- 예시 글 `content/posts/sample.md`는 확인 후 지우세요.

Obsidian vault 안에 이 폴더를 두거나, `content/posts`를 Obsidian에서 열어 바로 써도 됩니다.

## 내 컴퓨터에서 미리 보기 (선택)

[Hugo](https://gohugo.io/installation/)를 설치한 뒤 이 폴더에서:

```
hugo server -D
```

`http://localhost:1313`에서 보입니다. `-D`를 붙이면 draft 글도 보여요.

## 나중에 내 도메인 연결하기

도메인을 산 뒤 저장소 **Settings → Pages → Custom domain**에 입력하고, 도메인 업체 DNS에 GitHub Pages 안내대로 레코드를 추가하면 됩니다.
