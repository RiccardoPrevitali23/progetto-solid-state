"""Test dei solutori: onde piane, k.p generale, tight-binding.  Avvio: python test_engine.py"""
import numpy as np

import crystal as C
import epm
import kp_core as K
import kp_general as KP
import tb

CB = C.load_json("epm_cohen_bergstresser_1966.json")["materials"]
VG = C.load_json("tb_vogl_1983.json")["materials"]


def material(formula):
    m = next(m for m in C.materials() if m["formula"] == formula and m["prototype"] in
             ("diamond", "zincblende", "fcc"))
    cr = C.build_material(m)
    std = cr.standard()
    return m, cr, std, C.material_card(cr)


def check(cond, msg):
    assert cond, msg


# (a) V = 0: le bande sono le parabole ripiegate esatte C|k+G|^2
m, cr, std, card = material("GaAs")
prim = std["primitive"]
free = epm.PlaneWaves(prim, epm.Free())
rng = np.random.default_rng(0)
for k in rng.normal(size=(5, 3)) * 0.4:
    E = free.solve(k, 12)[0]
    exact = np.sort(epm.C0A * np.sum((k + free.G)**2, axis=1))[:12]
    check(np.allclose(E, exact, atol=1e-9), "reticolo vuoto: parabole ripiegate")
print("(a) reticolo vuoto: ok")

# (b) Cohen-Bergstresser: splitting calcolati della Tabella I (arrotondati a 0.1 eV)
def splittings(formula):
    m, cr, std, card = material(formula)
    prim = std["primitive"]
    mod = epm.model_for(prim, "epm", card, data_epm=CB[formula])
    B = prim.reciprocal()
    pc = std["point_coords"]
    G, X, L = (mod.solve(np.array(pc[p]) @ B, 10)[0] for p in ("GAMMA", "X", "L"))
    v = G[3]
    s = {"G25-G15": G[4:8].max() - v if formula == "Si" else G[5] - v,
         "G25-L1": L[4] - v, "G25-X1": X[4] - v, "L3-L1": L[4] - L[2], "L3-L3": L[5] - L[2],
         "X4-X1": X[4] - X[2]}
    if formula == "Si":
        s["G25-G2'"] = G[7] - v
        s["G25-G15"] = G[4] - v
    else:
        s["G25-G2'"] = G[4] - v
        s["X1-X3"] = X[5] - X[4]
    return s, CB[formula]["splittings_exp_calc"]

worst = 0
for f in ("Si", "GaAs"):
    s, ref = splittings(f)
    for key, val in s.items():
        calc = ref[key][1]
        if calc is None:
            continue
        worst = max(worst, abs(val - calc))
        check(abs(val - calc) < 0.2, f"{f} {key}: {val:.2f} invece di {calc} (Cohen-Bergstresser)")
print(f"(b) Cohen-Bergstresser Si e GaAs: ok (scarto massimo {worst:.2f} eV)")

# convergenza nel cutoff
mod = epm.model_for(prim, "epm", card, data_epm=CB["GaAs"])
dE, n2 = mod.convergence(np.array([[0, 0, 0], np.array(std["point_coords"]["X"]) @ prim.reciprocal()]), 8)
check(dE < 0.1, f"convergenza: {dE:.3f} eV")
print(f"    convergenza: {mod.n_pw} -> {n2} onde piane, variazione {1000*dE:.0f} meV")

# (c) GaAs in Gamma: massa dal k.p generale = curvatura numerica delle bande
nv = card["n_valence_primitive"] // 2
E, P = KP.momentum_matrix(mod, np.zeros(3))
masses, _, _ = KP.effective_masses(E, P, nv)
dq = 2e-3
for d in ((1, 0, 0), (1, 1, 1), (1, 2, 3)):
    d = np.array(d, float) / np.linalg.norm(d)
    e = [np.linalg.eigvalsh(mod.hamiltonian(s * dq * d))[nv] for s in (-1, 0, 1)]
    m_num = 2 * epm.C0A / ((e[0] - 2 * e[1] + e[2]) / dq**2)
    check(abs(m_num / masses[0] - 1) < 2e-3, f"massa k.p {masses[0]:.4f} vs curvatura {m_num:.4f}")
print(f"(c) GaAs: m_e dal k.p = curvatura EPM = {masses[0]:.4f} m0: ok")

# (d) Lowdin sul blocco s+p senza bande remote = Kane 8x8 (Delta = 0) con E_G, E_P dal pseudopotenziale
kp = KP.gamma_kane_params(mod, nv)
blk = kp["p_indices"] + [kp["s_index"]]
p = K.kane_params(kp["Eg"], 0.0, kp["Ep"])
for d in ((1, 0, 0), (1, 1, 1), (1, 1, 0), (1, 2, 3)):
    d = np.array(d, float) / np.linalg.norm(d)
    qs = np.linspace(0, 0.15, 7)[:, None] * d
    low = KP.lowdin(E - E[nv - 1], P, blk, qs, remote=False)
    kane = K.bands_8x8(qs * 10, p)[:, ::2]                 # k in 1/nm; uno per coppia di spin
    check(np.max(np.abs(np.sort(low, 1) - np.sort(kane, 1))) < 1e-3, "Lowdin s+p diverso dal Kane")
print(f"(d) Lowdin s+p = Kane 8x8: ok (E_G = {kp['Eg']:.3f} eV, E_P = {kp['Ep']:.1f} eV dal pseudopotenziale)")

# (e) Elettrone quasi libero: gap in L = 2|V0| |S(G_111)| (fcc: |S| = 1, diamante: 1/sqrt2)
for f, S in (("Cu", 1.0), ("Si", 1 / np.sqrt(2))):
    mm = next(x for x in C.materials() if x["formula"] == f)
    st = C.build_material(mm).standard()
    pr = st["primitive"]
    nfe = epm.PlaneWaves(pr, epm.NearlyFree(-0.2), ecut=60)
    EL = nfe.solve(np.array(st["point_coords"]["L"]) @ pr.reciprocal(), 4)[0]
    gap = EL[1] - EL[0]
    check(abs(gap - 2 * 0.2 * S) < 5e-3, f"NFE {f}: gap in L {gap:.4f} invece di {2*0.2*S:.4f}")
print("(e) elettrone quasi libero, fattore di struttura: ok")

# (f) Tight-binding di Vogl: livelli della Tabella 2 riprodotti dal modello
for f in ("GaAs", "AlAs"):
    mm = next(x for x in C.materials() if x["formula"] == f)
    st = C.build_material(mm).standard()
    pr = st["primitive"]
    t = tb.vogl_model(pr, VG[f], mm["species"]["A"], 8)
    G = t.solve(np.zeros(3))[0]
    X = t.solve(np.array(st["point_coords"]["X"]) @ pr.reciprocal())[0]
    v = G[3]
    ref = VG[f]["table2"]
    got = dict(G1v=G[0] - v, G1c=G[4] - v, G15c=G[5] - v, X5v=X[2] - v, X1c=X[4] - v, X3c=X[5] - v)
    for key, val in got.items():
        check(abs(val - ref[key]) < 0.02, f"Vogl {f} {key}: {val:.2f} invece di {ref[key]}")
mm = next(x for x in C.materials() if x["formula"] == "Si")
cr = C.build_material(mm)
ks, xs, ticks, labels, st = C.kpath(cr)
t = tb.vogl_model(st["primitive"], VG["Si"], "Si", 8)
Eb = t.solve(ks)
check(abs(t.band_edges(Eb)["gap"] - 1.17) < 0.02, "Vogl Si: gap indiretta")
print("(f) tight-binding di Vogl: ok (Si: gap indiretta "
      f"{t.band_edges(Eb)['gap']:.2f} eV)")

# (g) Empty-core: si costruisce e gira su una struttura qualsiasi (parametri di prova, non fisici)
mm = next(x for x in C.materials() if x["formula"] == "TiO2")
cr = C.build_material(mm)
pr = cr.standard()["primitive"]
ec = epm.PlaneWaves(pr, epm.EmptyCore({"Ti": (4, 0.5), "O": (6, 0.3)}), ecut=40)
Eg = ec.solve(np.zeros(3), 6)
check(np.all(np.isfinite(Eg)), "empty-core su rutilo")
print(f"(g) empty-core su cella non cubica (rutilo, {ec.n_pw} onde piane): ok")
# (h) Energie atomiche NIST (LDA): valori del Si letti sulla pagina e Harrison qualitativo
nist = C.nist_levels()
check(nist["Si"]["eps_s_Ha"] == -0.398139 and nist["Si"]["eps_p_Ha"] == -0.153293, "NIST Si")
check(nist["Na"]["eps_p_eV"] is None and nist["Zn"]["eps_p_eV"] is None, "NIST: p di core scartati")
for f in ("Si", "GaAs"):
    mm = next(x for x in C.materials() if x["formula"] == f)
    cr = C.build_material(mm)
    ks, xs, ticks, labels, st = C.kpath(cr)
    tv = {s: (nist[s]["eps_s_eV"], nist[s]["eps_p_eV"]) for s in set(st["primitive"].species)}
    h = tb.harrison_model(st["primitive"], tv, 8)
    gap = h.band_edges(h.solve(ks))["gap"]
    check(0.3 < gap < 4, f"Harrison + NIST {f}: gap {gap:.2f} eV")
mm = next(x for x in C.materials() if x["formula"] == "GaN")
check(C.solvers_for(C.build_material(mm))[0]["tb"]["ok"], "tight-binding B disponibile per GaN")
check(not C.solvers_for(C.build_material(next(x for x in C.materials() if x["formula"] == "Cu")))[0]["tb"]["ok"],
      "Cu: niente e_p NIST, tight-binding B non disponibile")
print("(h) energie atomiche NIST e tight-binding di Harrison: ok")
print("Tutti i test dei solutori superati.")
