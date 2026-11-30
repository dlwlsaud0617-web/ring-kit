#!/usr/bin/env python3
"""
support_eternity.py — 가드링/이터니티(알이 한 바퀴) 서포트 (회사 250722 퀸스 가드링 방식)

회사 파일 실측 규칙 → 적용
  바닥판   : 직사각, 두께 0.3, 아치 맨 아래가 판에 0.15 박힘
  바깥 아치 : 반지와 같은 중심의 원호 Ø0.82 (곡선, 차수3), 반지 아래쪽 약 190°~350°
             (이 반지는 밴드가 넓고 발이 앞뒤 2줄 → 발 줄마다 아치 1개씩, 총 2개)
  ★ 긴 서포트는 항상 아래 굵고 위 가늘게: 위 지름 = 아래 - 0.2 (사용자 규칙)
  아치 기둥 : 아래 Ø1.2 → 위 Ø1.0, 아치 아래 ±47°, ±65° 위치 (판 → 아치)
  아치 거리 : 아치 표면 ↔ 발 끝 최소 1.0mm (자르기 쉽게, 사용자 지정)
  가운데 아래 기둥 : 사용 안 함 (CENTER_POSTS=False)
  접점     : 아치 → 아래쪽 발마다 Ø0.3, 끝 둥글게, 발에 0.2 박힘
  안쪽 트리 : 몸통 Ø0.96 (안쪽 바닥 → 중심), 가지 Ø0.96 ×4 (41°, 73°), 끝 둥글게
             (틀 가운데가 빈 창틀형이면 앞뒤 레일마다 트리 1개씩)
사용: python3 support_eternity.py 입력.3dm 출력.3dm [--layer 11호]
"""
import sys, math, json, argparse, numpy as np, rhino3dm as r, trimesh
from collections import Counter
sys.path.insert(0, '/home/user/ring-kit')
from pipe_rules import pipe, max_degree
from support_v3 import curved_pipe, mesh_of

ARCH_R, ARCH_GAP, POST_R, TIP_R, TRUNK_R, EMB = 0.41, 1.0, 0.52, 0.15, 0.48, 0.2
TAPER = 0.1                                 # ★ 긴 서포트: 위 지름 = 아래 지름 - 0.2 (사용자 규칙)
POST_BOT_R = 0.6; POST_TOP_R = POST_BOT_R - TAPER   # 아치 기둥: 아래 Ø1.2 → 위 Ø1.0
CENTER_POSTS = False                        # 가운데 아래 기둥 (사용자: 불필요)
CENTER_TIP_LEN = 1.0                        # 가운데 기둥 끝 얇은 접점 길이
UP = np.array([0, 0, 1.0])


def true_center(fm, guess):
    v = fm.vertices; x = v[:, 0] - guess[0]; z = v[:, 2] - guess[1]
    a = np.arctan2(z, x); rr = np.hypot(x, z); P = []
    for t in np.linspace(-np.pi, np.pi, 72, endpoint=False):
        m = np.abs(((a - t + np.pi) % (2 * np.pi)) - np.pi) < 0.03
        if m.sum(): k = np.argmin(rr[m]); P.append([x[m][k], z[m][k]])
    P = np.array(P); s = np.linalg.lstsq(np.c_[2 * P, np.ones(len(P))], (P ** 2).sum(1), rcond=None)[0]
    return guess + s[:2]


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('src'); ap.add_argument('dst'); ap.add_argument('--layer', default='')
    ap.add_argument('--near', default='0,0', help='반지 대략 중심 x,z')
    ap.add_argument('--meshes', default='', help='변형 직후 메시(glb+json) — 라이노 캐시 메시가 옛 위치일 때 사용')
    a = ap.parse_args()
    f = r.File3dm.Read(a.src)
    names = {i: l.FullPath for i, l in enumerate(f.Layers)}
    near = np.array([float(t) for t in a.near.split(',')])
    parts = []
    if a.meshes:
        sc0 = trimesh.load(a.meshes); inf0 = json.load(open(a.meshes[:-4] + '.json'))
        parts = [sc0.geometry[i['name']] for i in inf0 if i['label'] in ('frame', 'seat', 'prong')]
    for o in ([] if a.meshes else f.Objects):
        g = o.Geometry
        if not isinstance(g, r.Brep) or not o.Attributes.Visible or not f.Layers[o.Attributes.LayerIndex].Visible: continue
        if a.layer and names[o.Attributes.LayerIndex] != a.layer: continue
        m = mesh_of(g); c = (m.bounds[0] + m.bounds[1]) / 2
        if np.hypot(c[0] - near[0], c[2] - near[1]) > 14 or (m.bounds[1][1] - m.bounds[0][1]) < 0.5: continue
        parts.append(m)
    frame = max(parts, key=lambda m: (m.bounds[1][0] - m.bounds[0][0]))
    fb = frame.bounds; C = true_center(frame, np.array([(fb[0][0] + fb[1][0]) / 2, (fb[0][2] + fb[1][2]) / 2]))
    model = trimesh.util.concatenate(parts)
    L = r.Layer(); L.Name = 's'; L.Color = (0, 0, 255, 255); S = f.Layers.Add(L)
    prev, log = [], []

    def add(b, tm, tag):
        at = r.ObjectAttributes(); at.LayerIndex = S; f.Objects.Add(b, at); prev.append(tm); log.append(tag)

    def P3(rad, ang, y):  # 반지 평면 좌표
        return np.array([C[0] + rad * math.cos(ang), y, C[1] + rad * math.sin(ang)])

    # 발(프롱) = 폭 좁고 손가락 방향으로 짧은 조각
    prongs = [m for m in parts if m is not frame and (m.bounds[1][1] - m.bounds[0][1]) < 2.0]
    rows = sorted(set(round(float(m.vertices.mean(0)[1]), 1) for m in prongs))
    rmax = max(np.hypot(m.vertices[:, 0] - C[0], m.vertices[:, 2] - C[1]).max() for m in prongs)
    Ra = rmax + ARCH_GAP + ARCH_R          # 아치 표면 ↔ 발 끝 최소 1.0mm
    PT = C[1] - Ra - ARCH_R + 0.15          # 바닥판 윗면 (아치 맨 아래가 0.15 박힘)
    a0, a1 = math.radians(190), math.radians(350)
    for y in rows:   # 아치 (발 줄마다)
        ctrl = [P3(Ra, t, y) for t in np.linspace(a0, a1, 25)]
        b, tm = curved_pipe(ctrl, ARCH_R); add(b, tm, '바깥 아치 Ø0.82')
        for deg in (227.4, 244.8, 295.2, 312.6):     # 아치 기둥
            p = P3(Ra, math.radians(deg), y)
            b, tm = pipe([p[0], y, PT - 0.3], p, POST_BOT_R, flat_start=True, rad_end=POST_TOP_R); add(b, tm, '아치 기둥 Ø1.2→1.0')
    # 접점: 아래쪽 발마다
    n_tip = 0; tip_gaps = []
    for m in prongs:
        c = m.vertices.mean(0); ang = math.atan2(c[2] - C[1], c[0] - C[0]) % (2 * math.pi)
        if not (a0 + 0.02 < ang < a1 - 0.02): continue
        y = min(rows, key=lambda yy: abs(yy - c[1]))
        o = P3(Ra, ang, y); d = np.array([C[0], y, C[1]]) - o; d /= np.linalg.norm(d)
        loc, _, _ = m.ray.intersects_location([o], [d])
        if not len(loc): continue
        h = loc[np.argmin(np.linalg.norm(loc - o, axis=1))]
        b, tm = pipe(o, h + d * EMB, TIP_R); add(b, tm, '발 접점 Ø0.3'); n_tip += 1
        tip_gaps.append(float(np.linalg.norm(h - o)) - ARCH_R)
    # 안쪽 트리 — 틀 가운데가 비어 있으면(창틀형) 앞뒤 레일마다 1개씩
    ymax = frame.bounds[1][1]
    loc, _, _ = frame.ray.intersects_location([[C[0], 0, C[1]]], [[0, 0, -1.0]])
    tree_ys = [0.0] if len(loc) else [-(ymax - 0.35), ymax - 0.35]
    for ty in tree_ys:
        org = np.array([C[0], ty, C[1]])
        loc, _, _ = frame.ray.intersects_location([org], [[0, 0, -1.0]])
        ib = loc[np.argmin(np.linalg.norm(loc - org, axis=1))]
        b, tm = pipe(ib - UP * 0.2, [C[0], ty, C[1] - 0.29], TRUNK_R, flat_start=True, flat_end=True, rad_end=TRUNK_R - TAPER); add(b, tm, '안쪽 몸통 Ø0.96→0.76')
        fork = np.array([C[0], ty, C[1] - 0.76])
        for deg in (41.3, 72.9, 107.1, 138.7):
            d = np.array([math.cos(math.radians(deg)), 0, math.sin(math.radians(deg))])
            loc, _, _ = frame.ray.intersects_location([org], [d])
            if not len(loc): continue
            h = loc[np.argmin(np.linalg.norm(loc - org, axis=1))]
            b, tm = pipe(fork, h + d * 0.1, TRUNK_R - TAPER, rad_end=TRUNK_R - 2 * TAPER); add(b, tm, '안쪽 가지 Ø0.76→0.56')
    # 가운데 아래 기둥: 안쪽 트리 바로 아래 (판 → 반지 맨 아래), 아래 굵고 위 가늘게 + 끝 얇은 접점
    for ty in (tree_ys if CENTER_POSTS else []):
        o = np.array([C[0], ty, PT - 1.0])
        loc, _, _ = model.ray.intersects_location([o], [UP])
        if not len(loc): continue
        h = loc[np.argmin(loc[:, 2])]
        mid = h - UP * CENTER_TIP_LEN
        b, tm = pipe([C[0], ty, PT - 0.3], mid, POST_BOT_R, flat_start=True, rad_end=POST_TOP_R); add(b, tm, '가운데 기둥 Ø1.2→0.7')
        b, tm = pipe(mid, h + UP * EMB, TIP_R); add(b, tm, '가운데 접점 Ø0.3')
    # 바닥판: 아치 기둥·아치 바닥을 덮는 직사각 (여유 0.3)
    xs = [C[0] + Ra * math.cos(math.radians(d)) for d in (227.4, 312.6)]
    x0, x1 = min(xs) - POST_BOT_R - 0.3, max(xs) + POST_BOT_R + 0.3
    y0, y1 = min(rows) - POST_BOT_R - 0.3, max(rows) + POST_BOT_R + 0.3
    bb = r.BoundingBox(r.Point3d(x0, y0, PT - 0.3), r.Point3d(x1, y1, PT))
    add(r.Brep.CreateFromBoundingBox(bb), trimesh.creation.box(bounds=[[x0, y0, PT - 0.3], [x1, y1, PT]]), '바닥판')
    f.Write(a.dst, 7)
    print(f'중심 ({C[0]:.3f},{C[1]:.3f}), 발 {len(prongs)}개 (줄 y={rows}), 발 끝 최대 r {rmax:.2f}, 아치 r {Ra:.2f}')
    print(f'바닥판 {x1-x0:.2f} x {y1-y0:.2f}, 윗면 z {PT:.2f} (반지 최저 {model.bounds[0][2]:.2f})')
    print(f'아치 표면 ↔ 발 거리: {min(tip_gaps):.2f} ~ {max(tip_gaps):.2f} mm')
    print(Counter(log))
    print('최대 차수별:', dict(Counter(max_degree(o.Geometry) for o in r.File3dm.Read(a.dst).Objects if o.Attributes.LayerIndex == S and isinstance(o.Geometry, r.Brep))))
    sc = trimesh.Scene(); info = []
    sc.add_geometry(model, node_name='m', geom_name='m'); info.append(dict(name='m', label='part', layer='기본값', vis=True, lc=[201, 201, 201], color=False))
    for i, tm in enumerate(prev):
        sc.add_geometry(tm, node_name=f's{i}', geom_name=f's{i}'); info.append(dict(name=f's{i}', label='support', layer='S', vis=True, lc=[40, 70, 230], color=True))
    sc.export(a.dst[:-4] + '.glb'); json.dump(info, open(a.dst[:-4] + '.json', 'w'), ensure_ascii=False)


if __name__ == '__main__':
    main()
