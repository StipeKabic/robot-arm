"""Unit-load finite elements: every structural part is clamped at one mating face and loaded with the six unit wrenches at the other.
Linear superposition with the joint wrench history then gives the stress at every node for every sample of the duty."""
import sys, numpy as np, gmsh, pickle, time, scipy.sparse as sp, subprocess
from pathlib import Path; from skfem import *; from skfem.models.elasticity import linear_elasticity, lame_parameters
ROOT = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(ROOT))
EM = {'EN AW-7075-T651': (71.7e3, .33), 'EN AW-6082-T6': (70e3, .33), 'S355J2': (210e3, .30)}
def mesh(shape, h, hmin, name):
    import cadquery as cq; f = ROOT / f'out/{name}.brep'; shape.exportBrep(str(f)); gmsh.initialize(interruptible=False); gmsh.option.setNumber('General.Terminal', 0)
    gmsh.model.occ.importShapes(str(f)); gmsh.model.occ.synchronize(); o = gmsh.option.setNumber
    o('Mesh.MeshSizeMax', h); o('Mesh.MeshSizeMin', hmin); o('Mesh.MeshSizeFromCurvature', 7); o('Mesh.MeshSizeExtendFromBoundary', 1); o('Mesh.Algorithm3D', 10); gmsh.model.mesh.generate(2)
    try: gmsh.model.mesh.generate(3)
    except Exception: o('Mesh.Algorithm3D', 1); gmsh.model.mesh.generate(3)
    tag, x, _ = gmsh.model.mesh.getNodes(); x = x.reshape(-1, 3); idx = np.zeros(int(tag.max()) + 1, int); idx[tag.astype(int)] = np.arange(len(tag)); et, _, en = gmsh.model.mesh.getElements(3); t = idx[en[0].astype(int).reshape(-1, 4)]; gmsh.finalize(); f.unlink()
    use = np.unique(t); mp = np.zeros(len(x), int); mp[use] = np.arange(len(use)); return MeshTet(x[use].T, mp[t].T)
def solve(name, shape, mat, fix, load, ref, h=12, hmin=4):
    """fix, load: predicates on facet midpoints (3,n) in mm. ref: wrench reference point (mm). Returns nodal unit stresses (6 comps x nodes x 6 loads), 6x6 compliance."""
    t0 = time.time(); m = mesh(shape, h, hmin, name); E, nu = EM[mat]; ib = Basis(m, ElementVector(ElementTetP2()), intorder=2); A = asm(linear_elasticity(*lame_parameters(E, nu)), ib)
    bf = m.boundary_facets(); mid = m.p[:, m.facets[:, bf]].mean(1); ff = bf[fix(mid)]; lf = bf[load(mid)]; assert len(ff) > 10 and len(lf) > 10, (name, len(ff), len(lf))
    D = ib.get_dofs(facets=ff).all(); fb = FacetBasis(m, ElementVector(ElementTetP2()), facets=lf, intorder=3); r = np.asarray(ref, float)
    # traction field t = a + b x (x-r) that produces each unit wrench: solve the 6x6 moment system (rigid-plate distribution, no added stiffness)
    X = fb.global_coordinates().value; dx = fb.dx; R = X - r[:, None, None]; one = np.ones_like(R[0])
    mode = [np.stack([one * (i == k) for i in range(3)]) for k in range(3)] + [np.cross(np.eye(3)[k], R, axisb=0, axisc=0) for k in range(3)]
    G = np.zeros((6, 6))
    for k, q in enumerate(mode): G[:3, k] = (q * dx).sum((1, 2)); G[3:, k] = (np.cross(R, q, axisa=0, axisb=0, axisc=0) * dx).sum((1, 2))
    L = np.stack([asm(LinearForm(lambda v, w: sum(w['q'][i] * v[i] for i in range(3))), fb, q=q) for q in mode], 1); Fm = L @ np.linalg.inv(G)      # columns: unit Fx..Mz (N, Nmm)
    I = np.setdiff1d(np.arange(A.shape[0]), D); K = A.tocsr()[I][:, I]; n = len(I); U = np.zeros((ib.N, 6)); Lw = sp.tril(K).tocsc(); Lw.sort_indices(); t1 = time.time()
    fi, fo = ROOT / f'out/{name}.in', ROOT / f'out/{name}.out'
    with open(fi, 'wb') as f: np.array([n, Lw.nnz, 6], np.int64).tofile(f); Lw.indptr.astype(np.int64).tofile(f); Lw.indices.astype(np.int32).tofile(f); Lw.data.astype(float).tofile(f); np.asfortranarray(Fm[I]).T.astype(float).tofile(f)
    subprocess.run([str(ROOT / 'tools/spsolve'), str(fi), str(fo)], check=True); U[I] = np.fromfile(fo).reshape(6, n).T; fi.unlink(); fo.unlink(); res = [np.linalg.norm(K @ U[I, k] - Fm[I, k]) / np.linalg.norm(Fm[I, k]) for k in range(6)]
    C = Fm.T @ U; la, mu = lame_parameters(E, nu); nb = Basis(m, ElementVector(ElementTetP2()), quadrature=(np.array([[0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1.]]), np.full(4, 1/24))); cnt = np.zeros(m.p.shape[1]); SG = np.zeros((6, m.p.shape[1], 6)); vol = nb.dx.sum(1)
    for a in range(4): np.add.at(cnt, m.t[a], vol)
    for k in range(6):
        g = nb.interpolate(U[:, k]).grad; e = .5 * (g + np.swapaxes(g, 0, 1)); tr = e[0, 0] + e[1, 1] + e[2, 2]
        for q, (i, j) in enumerate(((0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2))):
            s = 2 * mu * e[i, j] + (la * tr if i == j else 0)
            for a in range(4): np.add.at(SG[q, :, k], m.t[a], s[:, a] * vol)
    SG /= cnt[None, :, None]; un = np.stack([U[ib.nodal_dofs[c]] for c in range(3)])
    print(f'{name}: {m.t.shape[1]} tets, {ib.N} dof, residual {max(res):.1e}, {time.time()-t0:.0f} s', flush=True)
    return dict(p=m.p, t=m.t, bf=m.facets[:, bf], S=SG.astype(np.float32), U=un.astype(np.float32), C=C, ref=r, dof=ib.N, nt=m.t.shape[1], name=name, mat=mat, h=h)
