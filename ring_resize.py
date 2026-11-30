#!/usr/bin/env python3
"""
ring_resize.py — 이터니티(알 둘러박힌) 반지 호수 변경 (늘리기/줄이기)

원리: 그냥 Scale 하면 알·발·밴드가 다 커지므로 ×
  1) 사분점 확인: 반지 틀 안쪽면에 원을 맞춰 '실제 중심'을 찾음 (사이즈 원 중심과 다를 수 있음)
  2) 틀(밴드)  : 반지 평면(XZ)에서만 비율 k 로 늘림, 손가락 방향(Y) 폭은 그대로
  3) 알·발     : 크기 그대로, 각자 자기 방향(반지름)으로 틀 바깥면 이동량만큼 이동 → 같은 각도 유지, 알 사이 간격만 넓어짐
  4) 새 사이즈 원 중심으로 이동 (사분점 맞춤)
  k = 새 사이즈 원 반지름 / 기존 사이즈 원 반지름
사용: python3 ring_resize.py 입력.3dm 출력.3dm  (파일 안의 '#13' 반지 + '15' 라운드 자동 인식)
"""
import sys, math, json, numpy as np, rhino3dm as r, trimesh
sys.path.insert(0, '/home/user/ring-kit')
from support_v3 import mesh_of


def main(src, dst):
    f = r.File3dm.Read(src)
    objs = list(f.Objects)
    circles = []
    for o in objs:
        g = o.Geometry
        if isinstance(g, r.Curve) and g.IsClosed:
            bb = g.GetBoundingBox(); d = bb.Max.X - bb.Min.X
            circles.append((o, np.array([(bb.Min.X + bb.Max.X) / 2, (bb.Min.Z + bb.Max.Z) / 2]), d / 2))
    breps = [(o, mesh_of(o.Geometry)) for o in objs if isinstance(o.Geometry, r.Brep)]
    # 반지 = 두께 있는 객체들 (y 폭 > 0) 이 모인 곳
    ring = [(o, m) for o, m in breps if (m.bounds[1][1] - m.bounds[0][1]) > 0.5]
    rc = np.array([np.mean([(m.bounds[0][0] + m.bounds[1][0]) / 2 for _, m in ring]), np.mean([(m.bounds[0][2] + m.bounds[1][2]) / 2 for _, m in ring])])
    old_c = min(circles, key=lambda c: np.linalg.norm(c[1] - rc))
    others = [c for c in circles if c is not old_c and abs(c[2] - old_c[2]) > 0.05]
    new_c = max(others, key=lambda c: c[2]) if others else None
    k = new_c[2] / old_c[2]
    frame = max(ring, key=lambda om: len(om[0].Geometry.Faces))
    # 1) 사분점: 틀 안쪽면 원 맞춤 → 실제 중심
    v = frame[1].vertices; x = v[:, 0] - old_c[1][0]; z = v[:, 2] - old_c[1][1]
    a = np.arctan2(z, x); rr = np.hypot(x, z); P = []
    for t in np.linspace(-np.pi, np.pi, 72, endpoint=False):
        msk = np.abs(((a - t + np.pi) % (2 * np.pi)) - np.pi) < 0.03
        if msk.sum(): kk = np.argmin(rr[msk]); P.append([x[msk][kk], z[msk][kk]])
    P = np.array(P); sol = np.linalg.lstsq(np.c_[2 * P, np.ones(len(P))], (P ** 2).sum(1), rcond=None)[0]
    cf = old_c[1] + sol[:2]; r_in = math.sqrt(sol[2] + sol[0] ** 2 + sol[1] ** 2)
    quad = {}
    for nm, ang in (('오른쪽', 0), ('위', 90), ('왼쪽', 180), ('아래', 270)):
        d = np.array([math.cos(math.radians(ang)), math.sin(math.radians(ang))])
        xx = v[:, 0] - old_c[1][0]; zz = v[:, 2] - old_c[1][1]
        on = np.abs(-xx * d[1] + zz * d[0]) < 0.3; proj = xx * d[0] + zz * d[1]
        quad[nm] = round(float(proj[on & (proj > 0)].min()), 3)
    move = np.array([new_c[1][0] - cf[0], 0, new_c[1][1] - cf[1]])
    rr_f = np.hypot(v[:, 0] - cf[0], v[:, 2] - cf[1]); r_out = float(np.percentile(rr_f, 99))
    DR = (k - 1) * r_out          # 알·발 모두 같은 거리만큼 바깥으로 (틀 바깥면 이동량과 같게)
    out_meshes, n_rigid = [], 0
    for o, m in ring:
        g = o.Geometry.Duplicate(); mm = m.copy()
        if o is frame[0]:
            pl = r.Plane(r.Point3d(cf[0], 0, cf[1]), r.Vector3d(1, 0, 0), r.Vector3d(0, 1, 0))
            g.Transform(r.Transform.Scale(pl, k, 1.0, k))
            mm.vertices[:, 0] = cf[0] + (mm.vertices[:, 0] - cf[0]) * k
            mm.vertices[:, 2] = cf[1] + (mm.vertices[:, 2] - cf[1]) * k
            tag = 'frame'
        else:
            c = (m.bounds[0] + m.bounds[1]) / 2
            u = np.array([c[0] - cf[0], c[2] - cf[1]]); u /= np.linalg.norm(u)
            d = np.array([DR * u[0], 0, DR * u[1]])
            g.Translate(r.Vector3d(*d)); mm.apply_translation(d); n_rigid += 1
            tag = 'part'
        g.Translate(r.Vector3d(*move)); mm.apply_translation(move)
        f.Objects.Add(g, o.Attributes); out_meshes.append((tag, mm))
    f.Write(dst, 7)
    # 검증
    fm = [m for t, m in out_meshes if t == 'frame'][0]
    vv = fm.vertices; rr2 = np.hypot(vv[:, 0] - new_c[1][0], vv[:, 2] - new_c[1][1])
    parts = [m for t, m in out_meshes if t == 'part']
    gaps = []
    for m in parts:
        p, d, _ = trimesh.proximity.closest_point(fm, m.vertices[::5]); gaps.append(d.min())
    print(json.dumps(dict(
        기존원=round(2 * old_c[2], 2), 새원=round(2 * new_c[2], 2), 비율=round(k, 5),
        사분점_틀안쪽r_기존=quad, 실제중심_어긋남=np.round(sol[:2], 3).tolist(),
        틀안쪽지름_기존=round(2 * r_in, 3), 틀안쪽지름_새=round(2 * r_in * k, 3),
        틀두께_변화=round((k - 1) * 0.6, 3), 알발_이동개수=n_rigid, 알발_이동거리=round(DR, 3),
        알발_틀과_최대틈=round(float(max(gaps)), 3)), ensure_ascii=False, indent=1))
    sc = trimesh.Scene(); info = []
    for i, (t, m) in enumerate(out_meshes):
        sc.add_geometry(m, node_name=f'n{i}', geom_name=f'n{i}'); info.append(dict(name=f'n{i}', label=t, layer='기본값', vis=True, lc=[201, 201, 201], color=False))
    base = dst[:-4]; sc.export(base + '.glb'); json.dump(info, open(base + '.json', 'w'), ensure_ascii=False)


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
