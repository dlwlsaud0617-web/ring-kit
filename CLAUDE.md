# ring-kit 작업 규칙

## 답변 방식 (사용자 요청)
- 항상 **요약 · 간단 · 쉽게**. 사용자에게 진짜 필요한 정보만 표/목록으로 정리해서 보고.
- 과정 설명, 코드 설명은 생략. 결과와 다음 할 일만.

## 시작 시 준비
처음 실행 전 한 번:
```bash
pip install rhino3dm trimesh manifold3d numpy
```
(미리보기 PNG는 Node + Playwright 사용 — 클라우드 세션에 기본 설치되어 있음)

## 할 수 있는 일
- 반지 주문 문장 → `/ring` 스킬 (`.claude/skills/ring/SKILL.md`) → `ringgen.py`로 .3dm + 미리보기 생성
- ★ 서포트 요청 → `python3 support_v3.py 입력.3dm 출력.3dm` (회사 정답 방식, STYLE_GUIDE C-3)
- 볼(구슬) 반지 눕힘 → `python3 support_ballring.py 입력.3dm 출력.3dm --label 호수` (STYLE_GUIDE C-4)
- 펜던트 헤드(목걸이) → `python3 support_pendant.py 입력.3dm 출력.3dm` (STYLE_GUIDE C-5)
- 펜던트 알 크기 변형(기출 변형) → `python3 pendant_resize.py 원본.3dm 출력.3dm --stone 5.6` (Scale + 고리 이동 + 표시 교체 + 서포트 자동)
- 반지 호수 변경(이터니티) → `python3 ring_resize.py 입력.3dm 출력.3dm` (사분점 중심 맞춤 + 틀 Scale2D + 알·발 반지름 이동)
- 가드링/이터니티(알 한 바퀴) 서포트 → `python3 support_eternity.py 입력.3dm 출력.3dm [--layer 레이어]` (바깥 아치+발 접점+안쪽 트리, 250722 방식)
- 반 이터니티(위쪽 바스켓 알 여러 개) 서포트 → `python3 support_halfeternity.py 입력.3dm 출력.3dm`
- (이전) `python3 support_v2.py 입력.3dm 출력.3dm` (최신 규칙: 바닥판 4mm·바닥기둥·옆기둥+가장자리 접점·트리·헤드기둥·둥근 끝·차수3 없음)
- (구버전) `python3 supportgen.py 입력.3dm 출력.3dm` (회사 방식: 바닥판+바깥기둥+안쪽 트리, 부품은 오버행 기둥) → `node render.js <출력경로(확장자 없이)>` 로 미리보기
- 사용자가 올린 .3dm 분석 → 렌더(정면/측면/윗면/투시) + 핵심 치수 + 제작 방법 키워드 요약
- 회사 규칙은 `STYLE_GUIDE.md` 참고 (A: 솔리테어 계열, B: 가드링 계열)
- 새로 분석한 렌더는 `analysis/`에 저장 후 커밋·푸시

## 핵심 규칙 (자주 쓰는 것)
- 내경 = (38 + 호수) / 3
- 좌표: Front 뷰(XZ)에 링 세움, 손가락 축 Y, 메인알 +Z
- 솔리테어 라벨: `18wg` / 가드링 라벨: `18k WG`

## ★ 서포트 공통 규칙 (사용자 지정 — 모든 서포트 생성기에 적용)
- 길이 있는 서포트(기둥·몸통·가지)는 **아래 지름이 더 굵고, 위 지름 = 아래 - 0.2**
- 발·모델에 닿는 쪽 서포트 구조물(아치 등)은 **발과 최소 1mm 이상 떨어지게** (출력 후 자르기 쉽게)
- 2층(위쪽) 받치는 얇은 접점 파이프는 Ø0.3 통일
- 단면 원형, 끝 둥글게 (바닥판에 서는 끝만 평평), 곧은 파이프 차수 1~2 / 곡선만 차수 3
- 보기 좋은 것보다 **출력 시 안 무너지고, 자르기 쉬운 것**이 우선
