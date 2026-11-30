# ring_resize_to_round.py — 원본 반지(13호 등)를 대상 파일의 사이즈 원(0점 라운드)에 맞춰 줄이기/늘리기 + 다이아 앉히기
# 사용: python3 ring_resize_to_round.py 원본.3dm 대상(라운드+다이아 있는 파일).3dm 출력.3dm
import sys, math, json, numpy as np, rhino3dm as r, trimesh
from scipy.spatial import cKDTree
sys.path.insert(0, '/home/user/ring-kit')
from support_v3 import mesh_of
src13, tgt, dst = sys.argv[1:4]

def true_center(frame_mesh, guess):
    v = frame_mesh.vertices; x = v[:, 0] - guess[0]; z = v[:, 2] - guess[1]
    a = np.arctan2(z, x); rr = np.hypot(x, z); P = []
    for t in np.linspace(-np.pi, np.pi, 72, endpoint=False):
        m = np.abs(((a - t + np.pi) % (2 * np.pi)) - np.pi) < 0.03
        if m.sum(): k = np.argmin(rr[m]); P.append([x[m][k], z[m][k]])
    P = np.array(P); s = np.linalg.lstsq(np.c_[2 * P, np.ones(len(P))], (P ** 2).sum(1), rcond=None)[0]
    return guess + s[:2], math.sqrt(s[2] + s[0] ** 2 + s[1] ** 2)

def ang(c, cen): return math.degrees(math.atan2(c[2] - cen[1], c[0] - cen[0])) % 360

# ---- 13호 원본
A = r.File3dm.Read(src13)
ring13 = [(o, mesh_of(o.Geometry)) for o in A.Objects if isinstance(o.Geometry, r.Brep)]
ring13 = [(o, m) for o, m in ring13 if (m.bounds[1][1] - m.bounds[0][1]) > 0.5]
frame13 = max(ring13, key=lambda om: len(om[0].Geometry.Faces))
circ13 = [o.Geometry for o in A.Objects if isinstance(o.Geometry, r.Curve) and o.Geometry.IsClosed]
fc = (frame13[1].bounds[0] + frame13[1].bounds[1]) / 2
c13 = min(circ13, key=lambda g: abs((g.GetBoundingBox().Min.X + g.GetBoundingBox().Max.X) / 2 - fc[0]))
d13 = c13.GetBoundingBox().Max.X - c13.GetBoundingBox().Min.X
cf, rin13 = true_center(frame13[1], np.array([fc[0], fc[2]]))
# ---- 대상 파일
T = r.File3dm.Read(tgt)
circT = [(o, o.Geometry) for o in T.Objects if isinstance(o.Geometry, r.Curve) and o.Geometry.IsClosed]
c11 = min(circT, key=lambda og: np.hypot((og[1].GetBoundingBox().Min.X + og[1].GetBoundingBox().Max.X) / 2, (og[1].GetBoundingBox().Min.Z + og[1].GetBoundingBox().Max.Z) / 2))[1]
bb = c11.GetBoundingBox(); d11 = bb.Max.X - bb.Min.X; new_c = np.array([(bb.Min.X + bb.Max.X) / 2, (bb.Min.Z + bb.Max.Z) / 2])
k = d11 / d13
rr = np.hypot(frame13[1].vertices[:, 0] - cf[0], frame13[1].vertices[:, 2] - cf[1]); r_out = float(np.percentile(rr, 99))
DR = (k - 1) * r_out
move = np.array([new_c[0] - cf[0], 0, new_c[1] - cf[1]])
# 사용자 작업중 1세트(0점) 숨김 레이어로
Lh = r.Layer(); Lh.Name = '작업중_11호_1세트(숨김)'; Lh.Visible = False; Lh.Color = (150, 150, 150, 255); hidx = T.Layers.Add(Lh)
for o in list(T.Objects):
    g = o.Geometry
    if isinstance(g, r.Brep):
        m = mesh_of(g); c = (m.bounds[0] + m.bounds[1]) / 2; e = m.bounds[1] - m.bounds[0]
        if np.hypot(c[0] - new_c[0], c[2] - new_c[1]) < 13 and e[1] > 0.5:
            a = o.Attributes; a.LayerIndex = hidx; a.Visible = False
            T.Objects.Delete(o.Attributes.Id); T.Objects.Add(g.Duplicate(), a)
# 새 레이어
Ln = r.Layer(); Ln.Name = '11호'; Ln.Color = (0, 0, 0, 255); nidx = T.Layers.Add(Ln)
Ld = next(i for i, l in enumerate(T.Layers) if l.FullPath == '레이어 02')
out = []
for o, m in ring13:
    g = o.Geometry.Duplicate(); mm = m.copy()
    if o is frame13[0]:
        pl = r.Plane(r.Point3d(cf[0], 0, cf[1]), r.Vector3d(1, 0, 0), r.Vector3d(0, 1, 0))
        g.Transform(r.Transform.Scale(pl, k, 1.0, k))
        mm.vertices[:, 0] = cf[0] + (mm.vertices[:, 0] - cf[0]) * k; mm.vertices[:, 2] = cf[1] + (mm.vertices[:, 2] - cf[1]) * k
        tag = 'frame'
    else:
        c = (m.bounds[0] + m.bounds[1]) / 2; u = np.array([c[0] - cf[0], c[2] - cf[1]]); u /= np.linalg.norm(u)
        d = np.array([DR * u[0], 0, DR * u[1]]); g.Translate(r.Vector3d(*d)); mm.apply_translation(d)
        tag = 'seat' if (m.bounds[1][1] - m.bounds[0][1]) > 5 else 'prong'
    g.Translate(r.Vector3d(*move)); mm.apply_translation(move)
    a = r.ObjectAttributes(); a.LayerIndex = nidx; T.Objects.Add(g, a); out.append((tag, mm))
seats = [m for t, m in out if t == 'seat']; frame = [m for t, m in out if t == 'frame'][0]; prongs = [m for t, m in out if t == 'prong']
# ---- 다이아: 15호 반지의 맨 위 받침+다이아 관계를 그대로 옮김
f15 = None; seats15 = []; dias15 = []
names = {i: l.FullPath for i, l in enumerate(T.Layers)}
for o in T.Objects:
    g = o.Geometry
    if not isinstance(g, r.Brep) or o.Attributes.LayerIndex in (hidx, nidx): continue
    try: m = mesh_of(g)
    except Exception: continue
    e = m.bounds[1] - m.bounds[0]; c = (m.bounds[0] + m.bounds[1]) / 2
    if np.hypot(c[0] - new_c[0], c[2] - new_c[1]) < 13: continue
    if e[0] > 15 and e[2] > 15 and abs(c[0] + 46) < 5: f15 = m
    elif e[1] > 5 and abs(c[0] + 46) < 14:
        (dias15 if names[o.Attributes.LayerIndex] == '레이어 02' else seats15).append((o, m))
C15, _ = true_center(f15, np.array([-46.0, 0.0]))
top15 = min(seats15, key=lambda om: abs(ang(om[1].vertices.mean(0), C15) - 90))
s15c = top15[1].vertices.mean(0)
dtop = min(dias15, key=lambda om: np.linalg.norm(om[1].vertices.mean(0) - s15c))
rel_d = dtop[1].vertices.mean(0) - s15c
dias = []
for sm in seats:
    sc = sm.vertices.mean(0); th = ang(sc, new_c); th15 = ang(s15c, C15)
    g = dtop[0].Geometry.Duplicate(); dm = dtop[1].copy()
    # 15호 위 받침 → 원점 기준으로 옮기고, 각도 맞추고, 11호 받침 위치로
    t1 = np.array([-C15[0], 0, -C15[1]]); g.Translate(r.Vector3d(*t1)); dm.apply_translation(t1)
    rot = math.radians(th - th15)
    g.Rotate(rot, r.Vector3d(0, -1, 0), r.Point3d(0, 0, 0))
    R = trimesh.transformations.rotation_matrix(rot, [0, -1, 0]); dm.apply_transform(R)
    sc15_rot = (R[:3, :3] @ (s15c - np.array([C15[0], 0, C15[1]])))
    t2 = (sc - np.array([new_c[0], 0, new_c[1]])) - sc15_rot + np.array([new_c[0], 0, new_c[1]])
    g.Translate(r.Vector3d(*t2)); dm.apply_translation(t2)
    a = r.ObjectAttributes(); a.LayerIndex = Ld; T.Objects.Add(g, a); dias.append(dm)
T.Write(dst, 7)
# ---- 검증
v = frame.vertices; q = {}
for nm, an in (('오른쪽', 0), ('위', 90), ('왼쪽', 180), ('아래', 270)):
    dd = np.array([math.cos(math.radians(an)), math.sin(math.radians(an))]); xx = v[:, 0] - new_c[0]; zz = v[:, 2] - new_c[1]
    on = np.abs(-xx * dd[1] + zz * dd[0]) < 0.3; pj = xx * dd[0] + zz * dd[1]; q[nm] = round(float(pj[on & (pj > 0)].min()), 3)
_, rin = true_center(frame, new_c)
def mind(a, b):
    p, d, _ = trimesh.proximity.closest_point(b, a.vertices[::3]); return d.min()
clear = [mind(s, frame) for s in seats]
pr_touch = sum(1 for p in prongs if mind(p, frame) < 0.02)
dias_sorted = sorted(dias, key=lambda m: ang(m.vertices.mean(0), new_c))
gaps = []
for i in range(len(dias_sorted)):
    A_ = trimesh.sample.sample_surface_even(dias_sorted[i], 15000)[0]; B_ = trimesh.sample.sample_surface_even(dias_sorted[(i + 1) % len(dias_sorted)], 15000)[0]
    gaps.append(cKDTree(B_).query(A_)[0].min())
# 15호 다이아 간격 참고 + 13 기준 다이아-받침 관계 확인
print(json.dumps(dict(배율=round(k, 5), 이동=round(DR, 3), 안지름=round(2 * rin, 3), 사분점=q,
    받침수=len(seats), 발수=len(prongs), 다이아수=len(dias),
    받침_틀_띄움=[round(min(clear), 3), round(max(clear), 3)], 발_틀_붙음=f'{pr_touch}/{len(prongs)}',
    다이아_사이=[round(min(gaps), 3), round(max(gaps), 3)]), ensure_ascii=False, indent=1))
sc_ = trimesh.Scene(); info = []
for i, (t, m) in enumerate(out + [('dia', m) for m in dias]):
    sc_.add_geometry(m, node_name=f'n{i}', geom_name=f'n{i}'); info.append(dict(name=f'n{i}', label=t, layer='기본값', vis=True, lc=[90, 200, 230] if t == 'dia' else [201, 201, 201], color=(t == 'dia')))
sc_.export(dst[:-4] + '.glb'); json.dump(info, open(dst[:-4] + '.json', 'w'), ensure_ascii=False)
