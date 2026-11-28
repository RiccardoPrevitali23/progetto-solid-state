"""Test del motore dei fononi (passo 5).  Avvio:  python test_phonons.py"""

import math

import numpy as np

import crystal as C
import phonons as P

MATS = {m["name"]: m for m in C.materials()}


def prim_of(name):
    return C.build_material(MATS[name]).standard()["primitive"]


def keating_for(name, key):
    pr = prim_of(name)
    d = P.PHONON_DATA["keating"]["materials"][key]
    al = d["alpha"]
    return pr, P.keating_model(pr, al, al * d["beta_over_alpha"]), al, al * d["beta_over_alpha"]


def elastic_from_model(pr, m):
    rho = sum(P.atomic_mass(s) for s in pr.species) * P.AMU / (pr.volume * 1e-30)
    v100, v110 = m.sound_velocities([1, 0, 0]), m.sound_velocities([1, 1, 0])
    C11, C44 = rho * v100["L"]**2, rho * v100["T1"]**2
    C12 = 2 * rho * v110["L"]**2 - C11 - 2 * C44
    return C11, C12, C44


def test_acoustic_sum_rule():
    for name, key in (("Silicio", "Si"), ("GaAs", "GaAs")):
        _, m, _, _ = keating_for(name, key)
        w = m.solve(np.zeros((1, 3)), np.array([[1.0, 0, 0]]))[0]
        assert np.all(np.abs(w[:3]) < 1e6), w                 # < 1 MHz: zero numerico
        assert np.all(w[3:] > 1e12)


def test_keating_elastic_constants():
    """Le velocita' del suono del modello riproducono le formule analitiche di Keating
    (anche C44, che contiene il rilassamento interno)."""
    for name, key in (("Silicio", "Si"), ("GaAs", "GaAs"), ("Diamante", "C")):
        pr, m, al, be = keating_for(name, key)
        a = (4 * pr.volume)**(1 / 3) * 1e-10
        C11, C12, C44 = elastic_from_model(pr, m)
        assert abs(C11 / ((al + 3 * be) / a) - 1) < 1e-3
        assert abs(C12 / ((al - be) / a) - 1) < 2e-3
        assert abs(C44 / (4 * al * be / (a * (al + be))) - 1) < 1e-3


def test_keating_vs_experiment():
    """Ordini di grandezza rispetto ai dati sperimentali (Keating sovrastima i TO)."""
    pr, m, _, _ = keating_for("Silicio", "Si")
    nu = m.solve(np.zeros((1, 3)), np.array([[1.0, 0, 0]]))[0][3] / (2 * np.pi * 1e12)
    assert abs(nu / 15.5 - 1) < 0.10                         # nu_LTO(Gamma) = 15.5 THz (Ioffe)
    th, _ = m.debye_temperature(60)
    assert abs(th / 645 - 1) < 0.05                          # Kittel: 645 K


def test_fcc_springs_analytic():
    """fcc con molle centrali ai primi vicini: omega_L(X)^2 = 8K/M."""
    pr = prim_of("Rame")
    K = 10.0
    m = P.spring_model(pr, K, 0.0)
    a = (4 * pr.volume)**(1 / 3)
    X = np.array([[2 * np.pi / a, 0, 0]])
    w = m.solve(X, X)[0]
    M = P.atomic_mass("Cu") * P.AMU
    assert abs(w.max() / math.sqrt(8 * K / M) - 1) < 1e-6


def test_group_velocity_finite_difference():
    pr, m, _, _ = keating_for("Silicio", "Si")
    q = np.array([0.31, 0.12, -0.05])
    t = np.array([1.0, 0.4, 0.2])
    t /= np.linalg.norm(t)
    w, v, _ = m.group_velocity(q, t)
    h = 1e-5
    wp, wm = m.solve((q + h * t)[None])[0], m.solve((q - h * t)[None])[0]
    fd = (wp - wm) / (2 * h) * 1e-10
    assert np.allclose(v @ t, fd, rtol=1e-3, atol=5.0)


def test_lo_to_splitting():
    pr, m, _, _ = keating_for("GaAs", "GaAs")
    z = P.nac_charges_from_splitting(pr, 8.02, 8.55)
    w0 = m.solve(np.zeros((1, 3)), np.array([[1.0, 0, 0]]))[0][3:]
    m.set_nac(z)
    w = m.solve(np.zeros((1, 3)), np.array([[1.0, 0, 0]]))[0][3:] / (2 * np.pi * 1e12)
    nu0 = w0[0] / (2 * np.pi * 1e12)
    assert abs(w[0] - nu0) < 1e-6 and abs(w[1] - nu0) < 1e-6        # due TO invariati
    assert abs(w[2]**2 - nu0**2 - (8.55**2 - 8.02**2)) < 1e-6       # LO: stesso salto in omega^2
    w2 = m.solve(np.zeros((1, 3)), np.array([[1.0, 1, 1]]))[0][3:] / (2 * np.pi * 1e12)
    assert abs(w2[2] - w[2]) < 1e-6                                 # cubico: non dipende dalla direzione


def test_debye_einstein_limits():
    assert abs(P.cv_debye(1e5, 300) - 1) < 1e-3
    assert abs(float(P.cv_einstein(1e5, 300)) - 1) < 1e-3
    T, th = 3.0, 400.0
    low = 4 * math.pi**4 / 5 * (T / th)**3
    assert abs(P.cv_debye(T, th) / low - 1) < 1e-4
    assert float(P.cv_einstein(5.0, 400)) < 1e-6
    # Debye (acustici) + Einstein (ottici): stesso limite T^3 del Debye completo
    assert abs(P.cv_debye_einstein(T, th, 1000, 2) / low - 1) < 1e-3


def test_model_heat_capacity():
    pr, m, _, _ = keating_for("Silicio", "Si")
    W = m.mesh_frequencies(8)
    assert abs(P.cv_model([3000.0], W)[0] - 1) < 0.01
    grid, g = P.phdos(W)
    area = float(np.sum(0.5 * (g[1:] + g[:-1]) * np.diff(grid)))
    assert abs(area - 3) < 1e-6


def test_path_branches():
    cr = C.build_material(MATS["GaAs"])
    ks, xs, ticks, labels, std = C.kpath(cr)
    pr, m, _, _ = keating_for("GaAs", "GaAs")
    r = P.phonon_path(m, ks, xs)
    assert r["acoustic"].sum() == 3
    assert np.all(r["Wt"][:, r["acoustic"]].max(axis=1) <= r["W"].max(axis=1) + 1)


def test_acoustic_are_translations():
    """Anche con molti modi a frequenza nulla (grafite con sole molle centrali) i 3 rami acustici
    sono le traslazioni rigide in Gamma."""
    cr = C.build_material(MATS["Grafite"])
    ks, xs, ticks, labels, std = C.kpath(cr)
    m = P.spring_model_n(std["primitive"], [1.0, 0.5])
    r = P.phonon_path(m, ks, xs)
    T = P.translation_basis(m.masses)
    V0 = r["V"][0]
    w = np.sum(np.abs(T.T @ V0[:, r["acoustic"]])**2, axis=0)
    assert np.all(w > 0.999)


def test_transport_text():
    import kp_step5 as S
    x = dict(T=300.0, model_name="Keating", level="A", reduced=False, N=2, unit="THz", uf=1.0, gap=-0.1,
             stable=True, keating=True, theta_lit=645.0, theta_model=645.0, vL=8400.0, vT1=5800.0, vT2=5800.0,
             vm=6000.0, vdir="[100]", vg_ac=2000.0, vg_op=600.0, odd=False, metal=False, polar=False,
             elec=dict(model="TB", gap=1.1, direct=False, q_ph=[("TA", 30.0)], q_abs=0.85))
    out = S.transport_comments(x)
    txt = " ".join(t for _, t in out)
    assert "umklapp" in txt and "Fröhlich" in txt and "indiretta" in txt


if __name__ == "__main__":
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    for t in tests:
        t()
        print("ok  ", t.__name__)
    print(f"{len(tests)} test superati")
