#!/usr/bin/env python3
"""
support_halfeternity.py — 반 이터니티(위쪽에 바스켓 알 여러 개) 반지 서포트

학습 규칙 적용 (STYLE_GUIDE C-3 + C-6 사용자 공통 규칙)
  바닥판     : '+' 모양 (가로 띠 + 헤드 기둥 세로 띠), 0.3T, 반지 최저점 3.0 아래, 기둥 + 0.3 여유
  바닥 기둥  : 4개 x=±0.295R, ±0.59R  Ø1.2→1.0 / 가운데 Ø1.4→1.2  (아래 굵고 위 -0.2)
  안쪽 트리  : 몸통 Ø1.0→0.8 (밴드 안쪽 바닥→중심), 가지 Ø0.8→0.6 → 각 바스켓 '아래 갤러리' 밑면
  옆        : 양쪽 기둥 1개 (바스켓 끝에서 1mm+ 바깥) Ø0.8→0.6 + 갈고리 Ø0.3 → 끝쪽 발 2줄 + 끝 바스켓 갤러리
  앞뒤      : 헤드 기둥 2개 (바스켓에서 1mm+ 바깥) Ø1.2→1.0 + 곡선 갈래 Ø0.5 → 위쪽 바스켓 '위 갤러리' 밑면
  접점/끝   : 모델에 0.15~0.2 박힘, 끝 둥글게, 바닥판 쪽만 평평 / 곧은 파이프 차수≤2, 곡선만 3
사용: python3 support_halfeternity.py 입력.3dm 출력.3dm
"""
import sys, math, json, numpy as np, rhino3dm as r, trimesh
from collections import Counter
sys.path.insert(0, '/home/user/ring-kit')
from pipe_rules import pipe, max_degree
from support_v3 import curved_pipe, mesh_of

UP = np.array([0, 0, 1.0]); GAP, PT_T, EMB, TAPER, CLEAR = 3.0, 0.3, 0.15, 0.1, 1.0


def true_center(m):
    v = m.vertices; b = m.bounds; g = np.array([(b[0][0] + b[1][0]) / 2, 0.0])
    x = v[:, 0] - g[0]; z = v[:, 2] - g[1]; a = np.arctan2(z, x); rr = np.hypot(x, z); P = []
    for t in np.linspace(-np.pi, np.pi, 90, endpoint=False):
        k = np.abs(((a - t + np.pi) % (2 * np.pi)) - np.pi) < 0.025
        if k.sum(): j = np.argmin(rr[k]); P.append([x[k][j], z[k][j]])
    P = np.array(P); s = np.linalg.lstsq(np.c_[2 * P, np.ones(len(P))], (P ** 2).sum(1), rcond=None)[0]
    return g + s[:2], math.sqrt(s[2] + s[0] ** 2 + s[1] ** 2)


def main(src, dst):
    f = r.File3dm.Read(src)
    names = {i: l.FullPath for i, l in enumerate(f.Layers)}
    metal = []
    for o in f.Objects:
        g = o.Geometry
        if not isinstance(g, r.Brep) or not o.Attributes.Visible or not f.Layers[o.Attributes.LayerIndex].Visible: continue
        m = mesh_of(g); e = m.bounds[1] - m.bounds[0]
        if e[1] < 0.05 or e.max() > 30: continue        # 평면 글자·참고 이미지 제외
        metal.append(m)
    band = max(metal, key=lambda m: m.bounds[1][0] - m.bounds[0][0])
    C, Rin = true_center(band)
    R = max(-band.bounds[0][0] + C[0], band.bounds[1][0] - C[0])
    model = trimesh.util.concatenate(metal)
    lo, hi = model.bounds
    ang = lambda c: math.degrees(math.atan2(c[2] - C[1], c[0] - C[0])) % 360
    prongs = [m for m in metal if m is not band and (m.bounds[1][1] - m.bounds[0][1]) < 2.2]
    galls = [m for m in metal if m is not band and (m.bounds[1][1] - m.bounds[0][1]) >= 2.2]
    # 바스켓별 아래(안쪽)/위(바깥) 갤러리
    groups = {}
    for m in sorted(galls, key=lambda m: ang(m.vertices.mean(0))):
        a0 = ang(m.vertices.mean(0)); key = next((k for k in groups if abs(k - a0) < 6), a0)
        groups.setdefault(key, []).append(m)
    lower = {a: min(g, key=lambda m: np.hypot(*(m.vertices.mean(0)[[0, 2]] - C))) for a, g in groups.items()}
    upper = {a: max(g, key=lambda m: np.hypot(*(m.vertices.mean(0)[[0, 2]] - C))) for a, g in groups.items()}
    L = r.Layer(); L.Name = 's'; L.Color = (0, 0, 255, 255); S = f.Layers.Add(L)
    prev, log, feet = [], [], []

    def add(b, tm, tag):
        at = r.ObjectAttributes(); at.LayerIndex = S; f.Objects.Add(b, at); prev.append(tm); log.append(tag)

    def hit(o, d, mesh=None):
        mesh = mesh or model
        loc, _, _ = mesh.ray.intersects_location([o], [d])
        if not len(loc): return None
        return loc[np.argmin(np.linalg.norm(loc - o, axis=1))]

    PT = lo[2] - GAP
    # 1) 바닥 기둥 + 가운데
    for fx, rb in ((0.295, 0.6), (-0.295, 0.6), (0.59, 0.6), (-0.59, 0.6), (0.0, 0.7)):
        x = C[0] + fx * R; h = hit(np.array([x, 0, PT - 1]), UP)
        if h is None: continue
        b, tm = pipe([x, 0, PT - PT_T], h + UP * (EMB - (rb - TAPER)), rb, flat_start=True, rad_end=rb - TAPER)
        add(b, tm, '가운데 몸통 Ø1.4→1.2' if fx == 0 else '바닥 기둥 Ø1.2→1.0'); feet.append((x, 0, rb))
    # 2) 안쪽 트리 → 각 바스켓 아래 갤러리
    org = np.array([C[0], 0, C[1]]); ib = hit(org, -UP, band)
    b, tm = pipe(ib - UP * 0.2, org - UP * 0.6, 0.5, flat_start=True, rad_end=0.4); add(b, tm, '안쪽 몸통 Ø1.0→0.8')
    fork = org - UP * 1.0
    for a, gm in sorted(lower.items()):
        h = trimesh.proximity.closest_point(gm, [fork])[0][0]          # 갤러리에서 중심과 가장 가까운 점(밑면)
        d = h - fork; d /= np.linalg.norm(d)
        b, tm = pipe(fork, h + d * 0.1, 0.4, rad_end=0.3); add(b, tm, '안쪽 가지 Ø0.8→0.6')
    # 3) 옆: 기둥 + 갈고리 (끝쪽 발 2줄 + 끝 바스켓 위 갤러리)
    for sx in (1, -1):
        side = [m for m in metal if m is not band and sx * (m.vertices.mean(0)[0] - C[0]) > 0]
        xmax = max(sx * (m.bounds[1][0] if sx > 0 else m.bounds[0][0]) for m in side) - sx * C[0] * 0
        xc = C[0] + sx * (abs(xmax - C[0]) + CLEAR + 0.4)
        sp = sorted([m for m in prongs if sx * (m.vertices.mean(0)[0] - C[0]) > 0], key=lambda m: m.bounds[0][2])
        targets = sp[:2]                      # 맨 아래 발 줄만 (그 위 줄은 알에 닿음)
        end_a = min(upper, key=lambda a: abs(a - (0 if sx > 0 else 180)))
        targets.append(upper[end_a])
        top = -1e9
        for m in targets:
            c = m.vertices.mean(0)
            for yy in ([c[1]] if m in prongs else [-1.2, 1.2]):
                o = np.array([xc, 0, 0]); tz = m.bounds[0][2] + 0.25
                aim = np.array([c[0], yy, tz]); dd = aim - np.array([xc, yy, tz - 1.6])
                h = hit(np.array([xc, yy, tz - 1.6]), dd / np.linalg.norm(dd), m)
                if h is None: continue
                st = np.array([xc, 0, h[2] - 1.6])
                ctrl = [st, st + UP * 1.0, h + np.array([sx * 0.9, 0, -0.2]), h + np.array([-sx * EMB, 0, 0])]
                b, tm = curved_pipe(ctrl, 0.15); add(b, tm, '옆 갈고리 Ø0.3'); top = max(top, st[2])
        b, tm = pipe([xc, 0, PT - PT_T], [xc, 0, top + 0.3], 0.4, flat_start=True, rad_end=0.3); add(b, tm, '옆 기둥 Ø0.8→0.6')
        feet.append((xc, 0, 0.4))
    # 4) 앞뒤 헤드 기둥 + 갈래 → 위쪽 바스켓(위 갤러리) 밑면
    ymax = max(m.bounds[1][1] for m in metal)
    top_as = sorted(upper, key=lambda a: abs(a - 90))[:3]
    for sy in (1, -1):
        yc = sy * (ymax + CLEAR + 0.5)
        ztop = min(upper[a].bounds[0][2] for a in top_as) - 4.0
        b, tm = pipe([C[0], yc, PT - PT_T], [C[0], yc, ztop], 0.6, flat_start=True, rad_end=0.5); add(b, tm, '헤드 기둥 Ø1.2→1.0')
        feet.append((C[0], yc, 0.6))
        st = np.array([C[0], yc, ztop])
        for a in top_as:
            m = upper[a]; c = m.vertices.mean(0)
            for xo in ((-0.9, 0.9) if abs(a - 90) < 5 else (0.0,)):
                o = np.array([c[0] + xo, sy * (ymax + 0.5), m.bounds[0][2] - 1.0])
                h = trimesh.proximity.closest_point(m, [o])[0][0]
                ctrl = [st, st + UP * 1.5, h - UP * 1.5, h + UP * EMB]
                b, tm = curved_pipe(ctrl, 0.25, round_ends=True); add(b, tm, '헤드 갈래 Ø0.5')
    # 5) 바닥판: '+' 모양 (가로 띠 + 헤드 기둥용 세로 띠), 기둥 + 0.3 여유 (C-3 / C-6)
    from shapely.geometry import box as sbox
    from shapely.ops import unary_union
    inline = [p for p in feet if abs(p[1]) < 0.01]; heads = [p for p in feet if abs(p[1]) >= 0.01]
    w = max(p[2] for p in inline) + 0.3
    shp = [sbox(min(p[0] - p[2] for p in inline) - 0.3, -w, max(p[0] + p[2] for p in inline) + 0.3, w)]
    if heads:
        hw = max(p[2] for p in heads) + 0.3
        shp.append(sbox(C[0] - hw, min(p[1] - p[2] for p in heads) - 0.3, C[0] + hw, max(p[1] + p[2] for p in heads) + 0.3))
    poly = unary_union(shp)
    crv = r.PolylineCurve([r.Point3d(x, y, PT - PT_T) for x, y in poly.exterior.coords])
    ext = r.Extrusion.Create(crv, PT_T, True); eb = ext.GetBoundingBox()
    if abs(eb.Max.Z - PT) > 1e-3: ext.Translate(r.Vector3d(0, 0, PT - eb.Max.Z))
    at = r.ObjectAttributes(); at.LayerIndex = S; f.Objects.Add(ext, at); log.append('바닥판 +')
    pl = trimesh.creation.extrude_polygon(poly, PT_T); pl.apply_translation((0, 0, PT - PT_T)); prev.append(pl)
    bx = poly.bounds; x0, y0, x1, y1 = bx
    f.Write(dst, 7)
    # 검증: 발과 옆/헤드 기둥 거리
    def dist(p, ms): return min(trimesh.proximity.closest_point(mm, [p])[1][0] for mm in ms)
    print(f'중심 ({C[0]:.2f},{C[1]:.2f}), 밴드 안지름 {2*Rin:.2f}, 바스켓 {len(groups)}개, 발 {len(prongs)}개')
    print(f'바닥판 {x1-x0:.1f} x {y1-y0:.1f}, 반지 최저 → 판 {GAP}')
    print(Counter(log))
    print('최대 차수별:', dict(Counter(max_degree(o.Geometry) for o in r.File3dm.Read(dst).Objects if o.Attributes.LayerIndex == S and isinstance(o.Geometry, r.Brep))))
    sc = trimesh.Scene(); info = []
    sc.add_geometry(model, node_name='m', geom_name='m'); info.append(dict(name='m', label='part', layer='기본값', vis=True, lc=[201, 201, 201], color=False))
    for i, tm in enumerate(prev):
        sc.add_geometry(tm, node_name=f's{i}', geom_name=f's{i}'); info.append(dict(name=f's{i}', label='support', layer='S', vis=True, lc=[40, 70, 230], color=True))
    sc.export(dst[:-4] + '.glb'); json.dump(info, open(dst[:-4] + '.json', 'w'), ensure_ascii=False)


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
