"""Kvasistatisk krock/intryckning i CalculiX: en eller flera STEP-solider (C3D10) mot en stel platta eller halvsfär,
förskjutningsstyrd, NLGEOM, J2-plasticitet, SURFACE TO SURFACE-kontakt med linjär penalty.

    from femtools import impact
    r = impact.run(dict(wd="run", step="del.step", tags=[1], h=2.0, wall="sphere", R=20, dir=[0, -1, 0],
                        center=[0, 0, 0], contact_depth=3, fix=[{"y": [-30.01, -29.99]}],
                        mat=dict(E=2400, nu=0.38, plastic=[[60, 0], [65, 0.02], [75, 0.5]]), dmax=5))
    r["d"], r["F"], r["W"]        # förskjutning [mm], kraft [N], energi [J] (W = ∫F dδ)
    impact.strain_max(r["wd"])    # största huvudtöjning e1 och plats ur sista steget

Nycklar i cfg (mm, N, MPa):
  wd, step, tags (solidtaggar i STEP; flera fragmenteras ihop), h (elementstorlek)
  hbox [x0,x1,y0,y1,z0,z1,h] eller hfine [xc,yc,zc,r,h]: finare nät i låda eller kula
  wall "plane" | "sphere" (halvsfär R, nsph lappar per sida, standard 16), dir (väggens rörelseriktning mot delen),
  center (kontaktpunktens läge tvärs dir), gap (startavstånd, standard 0,2 mm)
  contact_depth: noder närmare än så från första kontaktpunkten (längs dir) får bli slavyta
  nmin: ta bara slavytor vars utåtnormal pekar mot väggen (n·(−dir) ≥ nmin), t.ex. inte ett rörs insida
  fix: lista med lådor {"x": [lo, hi], "y": ..., "z": ..., "r": [lo, hi] (radie kring x)}; noderna låses i x, y, z
  mat: E, nu, plastic [[σ, εp], ...] (får inte mjukna: fallande σ stoppar lösaren)
  kpen (penalty, standard E/5; linjekontakt mot plan kräver lägre, cirka E/10), dmax, inc0, incmax, ncpu, timeout, exe
  freq: utskrift var freq:e inkrement; gäller i CalculiX både NODE PRINT (kraftkurvan) och frd-filen, så freq 1 ger hela kurvan
Verifierad i femtools.verify.impact_test (Hertz, styv sfär mot block). Se docs/verifiering.md.
Lärdomar som är inbyggda: stel kropp med egen låst rotationsnod (ROT NODE), annars är sfärens rotation kring centrum en nollmod;
referensnoderna numreras över sfärens noder."""
import os, re, subprocess
from collections import Counter
import numpy as np
from .shell import ccx_exe


def _mesh(C):
    import gmsh
    gmsh.initialize(); gmsh.option.setNumber("General.Verbosity", 1)
    try:
        gmsh.model.occ.importShapes(C["step"]); gmsh.model.occ.synchronize()
        keep = set(C["tags"]); rm = [(3, t) for d, t in gmsh.model.getEntities(3) if t not in keep]
        gmsh.model.occ.remove(rm, recursive=True); gmsh.model.occ.synchronize()
        if len(keep) > 1:
            k = sorted(keep); gmsh.model.occ.fragment([(3, k[0])], [(3, t) for t in k[1:]]); gmsh.model.occ.synchronize()
        h = C["h"]; gmsh.option.setNumber("Mesh.MeshSizeMax", h); gmsh.option.setNumber("Mesh.MeshSizeMin", h / 3)
        fld = gmsh.model.mesh.field
        if "hbox" in C:
            X = C["hbox"]; f = fld.add("Box")
            for k, v in zip(["XMin", "XMax", "YMin", "YMax", "ZMin", "ZMax", "VIn"], X): fld.setNumber(f, k, v)
            fld.setNumber(f, "VOut", h); fld.setNumber(f, "Thickness", 10)
            fld.setAsBackgroundMesh(f); gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
        elif "hfine" in C:
            X = C["hfine"]; f = fld.add("Ball")
            for k, v in [("XCenter", X[0]), ("YCenter", X[1]), ("ZCenter", X[2]), ("Radius", X[3]), ("VIn", X[4]), ("VOut", h), ("Thickness", X[3])]:
                fld.setNumber(f, k, v)
            fld.setAsBackgroundMesh(f); gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
        gmsh.option.setNumber("Mesh.ElementOrder", 2); gmsh.option.setNumber("Mesh.HighOrderOptimize", 1)
        gmsh.model.mesh.generate(3)
        nt, xyz, _ = gmsh.model.mesh.getNodes(); P = xyz.reshape(-1, 3); idx = {int(t): i + 1 for i, t in enumerate(nt)}
        et, _, enodes = gmsh.model.mesh.getElements(3)
        E = enodes[list(et).index(11)].reshape(-1, 10)
        E = np.vectorize(idx.get)(E)[:, [0, 1, 2, 3, 4, 5, 6, 7, 9, 8]]     # gmsh -> ccx: nod 9 och 10 byter plats
        sn, _, _ = gmsh.model.mesh.getNodes(2, -1, includeBoundary=True)
        surf = np.zeros(len(P), bool); surf[[idx[int(t)] - 1 for t in sn if int(t) in idx]] = True
        vol = sum(gmsh.model.occ.getMass(3, t) for t in keep)
    finally:
        gmsh.finalize()
    return P, E, surf, vol


def write_inp(C, P, E, surf):
    """Skriver <wd>/k.inp. Returnerar (rn, antal kontaktytor, antal fasta noder)."""
    wd = C["wd"]; nn, ne = len(P), len(E)
    d = np.array(C["dir"], float); d /= np.linalg.norm(d); s = P @ d; s0 = s.min()
    o = open(f"{wd}/k.inp", "w"); w = o.write
    w("*NODE\n"); [w(f"{i + 1},{p[0]:.5f},{p[1]:.5f},{p[2]:.5f}\n") for i, p in enumerate(P)]
    n = C.get("nsph", 16); rn = nn + 2 * (n + 1) ** 2 + 10           # referensnoder över halvsfärens noder
    u = np.cross(d, [0, 0, 1.0]) if abs(d[2]) < 0.9 else np.cross(d, [1.0, 0, 0]); u /= np.linalg.norm(u); v = np.cross(d, u)
    if C["wall"] == "plane":
        c0 = np.array(C.get("center", list(P[np.argmin(s)])), float); c0 = c0 - (c0 @ d - s0) * d - C.get("gap", 0.2) * d
        Q = [c0 + zz * d + a * u + b * v for zz in (-5.0, 0.0) for a, b in ((-200, -200), (200, -200), (200, 200), (-200, 200))]
        for i, q in enumerate(Q): w(f"{nn + 1 + i},{q[0]:.5f},{q[1]:.5f},{q[2]:.5f}\n")
        rc = c0 - 10 * d
    else:
        R = C["R"]; c0 = np.array(C["center"], float); cen = c0 - (c0 @ d - s0) * d - R * d - C.get("gap", 0.2) * d
        th = np.linspace(-1.2, 1.2, n + 1); nid = {}; cnt = nn
        for i, a in enumerate(th):
            for j, b in enumerate(th):
                dv = np.tan(a) * u + np.tan(b) * v + d; dv /= np.linalg.norm(dv)
                for kk, rr in enumerate((R - 4, R)):
                    cnt += 1; nid[(i, j, kk)] = cnt; q = cen + rr * dv; w(f"{cnt},{q[0]:.5f},{q[1]:.5f},{q[2]:.5f}\n")
        rc = cen
    w(f"{rn},{rc[0]:.5f},{rc[1]:.5f},{rc[2]:.5f}\n{rn + 1},{rc[0]:.5f},{rc[1]:.5f},{rc[2]:.5f}\n")
    w("*ELEMENT,TYPE=C3D10,ELSET=DEL\n"); [w(f"{i + 1}," + ",".join(map(str, e)) + "\n") for i, e in enumerate(E)]
    if C["wall"] == "plane":
        w(f"*ELEMENT,TYPE=C3D8,ELSET=WALL\n{ne + 1}," + ",".join(str(nn + 1 + i) for i in range(8)) + "\n")
        w(f"*SURFACE,NAME=MW,TYPE=ELEMENT\n{ne + 1},S2\n")
    else:
        w("*ELEMENT,TYPE=C3D8,ELSET=WALL\n"); q = ne
        for i in range(n):
            for j in range(n):
                q += 1; a = [nid[(i, j, 0)], nid[(i + 1, j, 0)], nid[(i + 1, j + 1, 0)], nid[(i, j + 1, 0)],
                             nid[(i, j, 1)], nid[(i + 1, j, 1)], nid[(i + 1, j + 1, 1)], nid[(i, j + 1, 1)]]
                w(f"{q}," + ",".join(map(str, a)) + "\n")
        w("*SURFACE,NAME=MW,TYPE=ELEMENT\nWALL,S2\n")
    M = C["mat"]; w(f"*MATERIAL,NAME=M\n*ELASTIC\n{M['E']},{M['nu']}\n*PLASTIC\n"); [w(f"{a},{b}\n") for a, b in M["plastic"]]
    w("*SOLID SECTION,ELSET=DEL,MATERIAL=M\n")
    w(f"*MATERIAL,NAME=RIG\n*ELASTIC\n{M['E'] * 10},0.3\n*SOLID SECTION,ELSET=WALL,MATERIAL=RIG\n"
      f"*RIGID BODY,ELSET=WALL,REF NODE={rn},ROT NODE={rn + 1}\n")
    cz = (s < s0 + C["contact_depth"]) & surf
    fd = {1: (0, 1, 2), 2: (0, 3, 1), 3: (1, 3, 2), 4: (2, 3, 0)}
    cnt = Counter(tuple(sorted((e[a], e[b], e[c]))) for e in E for (a, b, c) in fd.values())
    w("*SURFACE,NAME=SS,TYPE=ELEMENT\n"); nf = 0
    for q, e in enumerate(E):
        for f, (a, b, c) in fd.items():
            if cnt[tuple(sorted((e[a], e[b], e[c])))] == 1 and cz[e[a] - 1] and cz[e[b] - 1] and cz[e[c] - 1]:
                if "nmin" in C:
                    oo = [x for x in e[:4] if x not in (e[a], e[b], e[c])][0]
                    pa, pb, pc, po = P[e[a] - 1], P[e[b] - 1], P[e[c] - 1], P[oo - 1]; nv = np.cross(pb - pa, pc - pa)
                    if nv @ (po - pa) > 0: nv = -nv
                    if (nv / np.linalg.norm(nv)) @ (-d) < C["nmin"]: continue
                w(f"{q + 1},S{f}\n"); nf += 1
    w("*CONTACT PAIR,INTERACTION=I1,TYPE=SURFACE TO SURFACE\nSS,MW\n")
    w(f"*SURFACE INTERACTION,NAME=I1\n*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR\n{C.get('kpen', M['E'] / 5):.1f},0.,0.\n")
    fx = np.zeros(nn, bool)
    for box in (C["fix"] if isinstance(C["fix"], list) else [C["fix"]]):
        m = np.ones(nn, bool)
        for ax, (lo, hi) in box.items():
            if ax == "r": r = np.hypot(P[:, 1], P[:, 2]); m &= (r >= lo) & (r <= hi)
            else: a = "xyz".index(ax); m &= (P[:, a] >= lo) & (P[:, a] <= hi)
        fx |= m
    w("*NSET,NSET=FIX\n"); [w(f"{i + 1},\n") for i in np.where(fx)[0]]
    w(f"*NSET,NSET=RN\n{rn}\n*BOUNDARY\nFIX,1,3\n{rn + 1},1,3\n")
    dd = C["dmax"] * d
    for i in range(3):
        if abs(d[i]) < 1e-9: w(f"{rn},{i + 1},{i + 1}\n")
    w(f"*STEP,NLGEOM,INC=3000\n*STATIC,SOLVER={C.get('solver', 'PARDISO')}\n{C.get('inc0', 0.005)},1.0,1e-8,{C.get('incmax', 0.01)}\n*BOUNDARY\n")
    for i in range(3):
        if abs(d[i]) > 1e-9: w(f"{rn},{i + 1},{i + 1},{dd[i]:.5f}\n")
    fq = C.get("freq", 10)
    w(f"*NODE PRINT,NSET=RN\nU,RF\n*NODE FILE,FREQUENCY={fq}\nU\n*EL FILE,FREQUENCY={fq}\nS,E,PEEQ\n*END STEP\n"); o.close()
    return rn, nf, int(fx.sum())


def curve(wd, direction):
    """Kraft–förskjutning ur k.dat (referensnodens U och RF längs direction) och energi W = ∫F dδ [J]."""
    d = np.array(direction, float); d /= np.linalg.norm(d); txt = open(f"{wd}/k.dat").read()
    U = re.findall(r"displacements \(vx,vy,vz\) for set RN and time\s+(\S+)\s*\n\s*\n\s*\d+\s+(\S+)\s+(\S+)\s+(\S+)", txt)
    F = re.findall(r"forces \(fx,fy,fz\) for set RN and time\s+(\S+)\s*\n\s*\n\s*\d+\s+(\S+)\s+(\S+)\s+(\S+)", txt)
    dd = np.array([np.array(list(map(float, u[1:]))) @ d for u in U]); FF = np.array([-np.array(list(map(float, f[1:]))) @ d for f in F])
    n = min(len(dd), len(FF)); dd, FF = np.r_[0, dd[:n]], np.r_[0, FF[:n]]
    if n and FF[np.argmax(np.abs(FF))] < 0: FF = -FF              # tryckande kontaktkraft redovisas positiv
    W = np.r_[0, np.cumsum(0.5 * (FF[1:] + FF[:-1]) * np.diff(dd))] / 1000
    return dd, FF, W


def run(C):
    """Nät, indatafil, CalculiX och kraftkurva. Returnerar dict med d, F, W, noder, element, volym, kontaktytor, fasta noder, wd."""
    wd = C["wd"]; os.makedirs(wd, exist_ok=True)
    P, E, surf, vol = _mesh(C)
    rn, nf, nfix = write_inp(C, P, E, surf)
    if nf == 0: raise ValueError("Inga kontaktytor: öka contact_depth eller kontrollera dir/nmin.")
    if nfix == 0: raise ValueError("Inga fasta noder: kontrollera fix-lådorna.")
    np.save(f"{wd}/P.npy", P); np.save(f"{wd}/E.npy", E)
    r = subprocess.run([C.get("exe") or ccx_exe(), "-i", "k"], cwd=wd, capture_output=True, text=True,
                       env={**os.environ, "OMP_NUM_THREADS": str(C.get("ncpu", 4))}, timeout=C.get("timeout", 20000))
    open(f"{wd}/ccx.log", "w").write(r.stdout[-20000:] + r.stderr)
    d, F, W = curve(wd, C["dir"])
    np.savetxt(f"{wd}/curve.csv", np.c_[d, F, W], delimiter=",", header="d_mm,F_N,W_J", comments="")
    return dict(wd=wd, d=d, F=F, W=W, noder=len(P), element=len(E), volym=vol, kontaktytor=nf, fasta=nfix)


def strain_max(wd, step=-1):
    """Största huvudtöjning e1 (Lagrange, ur ccx TOSTRAIN) i nod och dess läge [mm] i angivet utskriftssteg (standard sista)."""
    from .shell import read_frd
    P = np.load(f"{wd}/P.npy"); blocks = _frd_blocks(f"{wd}/k.frd", "TOSTRAIN", len(P))
    if not blocks: raise ValueError("Ingen TOSTRAIN i k.frd")
    T = blocks[step]; Et = np.zeros((len(T), 3, 3))
    Et[:, 0, 0], Et[:, 1, 1], Et[:, 2, 2], Et[:, 0, 1], Et[:, 1, 2], Et[:, 2, 0] = T.T
    Et[:, 1, 0], Et[:, 2, 1], Et[:, 0, 2] = Et[:, 0, 1], Et[:, 1, 2], Et[:, 2, 0]
    e1 = np.linalg.eigvalsh(Et)[:, 2]; i = int(np.nanargmax(e1))
    return dict(e1=float(e1[i]), nod=i + 1, xyz=P[i].tolist(), steg=len(blocks) if step == -1 else step)


def _frd_blocks(frd, name, nnodes):
    out = []; cur = None
    for L in open(frd):
        if L.startswith(" -4") and name in L:
            cur = np.full((nnodes, 6), np.nan)
        elif cur is not None and L.startswith(" -1"):
            k = int(L[3:13]); vals = [float(L[13 + 12 * j:25 + 12 * j]) for j in range(6)]
            if k <= nnodes: cur[k - 1] = vals
        elif cur is not None and L.startswith(" -3"):
            out.append(cur); cur = None
    return out


def hertz_sphere(E, nu, R, delta):
    """Hertz: styv sfär radie R mot elastiskt halvrum, F = 4/3·E*·√R·δ^1,5 med E* = E/(1−ν²)."""
    return 4.0 / 3.0 * E / (1 - nu ** 2) * np.sqrt(R) * np.asarray(delta) ** 1.5
