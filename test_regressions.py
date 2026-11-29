"""Test di regressione per i bug del report di verifica del 28/11/2026 (commit ec53d07).
Avvio:  python test_regressions.py"""

import os
import tempfile

import numpy as np

import crystal as C
import epm
import kp_core as K
import kp_general as KP
import tb as TB

MATS = {m["name"]: m for m in C.materials()}


def mat(name):
    return C.build_material(MATS[name])


def write_cif(text):
    p = os.path.join(tempfile.mkdtemp(), "t.cif")
    with open(p, "w") as fh:
        fh.write(text)
    return p


CELL = """_cell_length_a {a}
_cell_length_b {a}
_cell_length_c {a}
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
"""


def test_bug02_hexagonal_4_decimals():
    """Wurtzite con 1/3 scritto 0.3333: spglib e seekpath devono vedere lo stesso reticolo esagonale."""
    lat = C.lattice_from_params(3.25, 3.25, 5.21, 90, 90, 120)
    fr = [[0.3333, 0.6667, 0.0], [0.6667, 0.3333, 0.5], [0.3333, 0.6667, 0.382], [0.6667, 0.3333, 0.882]]
    cr = C.Crystal(lat, ["Zn", "Zn", "O", "O"], fr)
    assert cr.symmetry()["number"] == 186
    assert cr.standard()["bravais"].startswith("hP")


def test_bug03_dedupe_keeps_different_elements():
    sp, fr = C._dedupe(["Si", "Ge", "Si"], np.array([[0, 0, 0], [0, 0, 0], [1, 0, 0]]))
    assert sp == ["Si", "Ge"]


def test_bug03_disordered_cif_rejected():
    cif = "data_x\n" + CELL.format(a=3.9) + """_symmetry_space_group_name_H-M 'P m -3 m'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
Sr1 Sr 0.5 0.5 0.5 0.6
La1 La 0.5 0.5 0.5 0.4
Ti1 Ti 0 0 0 1
O1 O 0.5 0 0 1
"""
    try:
        C.from_cif(write_cif(cif))
    except C.CrystalError as e:
        assert "disordine chimico" in str(e)
    else:
        raise AssertionError("CIF disordinato accettato")


def test_bug05_plane_wave_limit():
    cr = mat("Silicio")
    big = C.Crystal(cr.lattice * 4, cr.species, cr.frac)           # cella 64 volte piu' grande
    prim = big                                                    # basta il volume
    try:
        epm.PlaneWaves(prim, epm.NearlyFree(-1.0), 140.0, 8)
    except ValueError as e:
        assert "onde piane" in str(e)
    else:
        raise AssertionError("nessun limite sulle onde piane")
    e = epm.ecut_for_npw(prim, 400)
    m = epm.PlaneWaves(prim, epm.NearlyFree(-1.0), e, 8)
    assert 300 < m.n_pw < 500


def test_bug05_same_potential():
    """La costruzione di V sulle differenze distinte da' la stessa matrice di quella diretta."""
    pr = mat("GaAs").standard()["primitive"]
    m = epm.PlaneWaves(pr, epm.NearlyFree(-1.0), 60.0, 8)
    dG = (m.G[:, None, :] - m.G[None, :, :]).reshape(-1, 3)
    V = m.pot.V(dG, pr).reshape(m.n_pw, m.n_pw)
    assert np.allclose(V, m.Vmat)


def test_bug06_harrison_no_fake_orbital():
    pr = mat("Alluminio").standard()["primitive"]
    model = TB.harrison_model(pr, {"Al": (-7.83, -2.78)}, 3)       # valori di prova, non dati
    E = model.solve(np.zeros((1, 3)))
    assert model.norb == 4 and E.max() < 100


def test_bug07_rhombohedral_setting():
    cr = C.from_spacegroup("R -3 m:R", {"a": 4.76, "c": 12.99}, [("Bi", [0.4, 0.4, 0.4])])
    assert cr.symmetry()["number"] == 166


def test_bug08_kane_from_epm():
    data = C.load_json("epm_cohen_bergstresser_1966.json")["materials"]
    for name, ok in (("GaAs", True), ("Stagno grigio (alfa-Sn)", False)):
        m = MATS[name]
        cr = C.build_material(m)
        pr = cr.standard()["primitive"]
        model = epm.model_for(pr, "epm", C.material_card(cr), data_epm=data[m["data"]["epm"]])
        try:
            k = KP.gamma_kane_params(model, 4)
            assert ok and abs(k["Eg"] - 1.417) < 0.01 and k["Ep"] > 10
        except ValueError as e:
            assert not ok and "invertita" in str(e)


def test_bug09_neighbors_per_atom():
    pr = mat("Titanato di stronzio").standard()["primitive"]
    pairs, _ = TB.neighbors(pr)
    sr = pr.species.index("Sr")
    assert any(i == sr for i, j, d in pairs)                      # Sr ha i suoi vicini O
    ti = pr.species.index("Ti")
    assert not any({i, j} == {sr, ti} for i, j, d in pairs)       # ma non e' legato a Ti


def test_bug11_cif_number_only():
    cif = "data_x\n" + CELL.format(a=5.64) + """_symmetry_Int_Tables_number 225
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Na1 Na 0 0 0
Cl1 Cl 0.5 0.5 0.5
"""
    c = C.from_cif(write_cif(cif))
    assert len(c.species) == 8 and c.symmetry()["number"] == 225


def _bz_volume(verts, faces):
    v = 0.0
    for f in faces:
        p = verts[f]
        for i in range(1, len(p) - 1):
            v += abs(np.linalg.det(np.array([p[0], p[i], p[i + 1]]))) / 6
    return v


def test_bug11_brillouin_zone_oblique():
    lat = C.lattice_from_params(3.0, 3.2, 30.0, 90, 115, 90)       # c/a = 10, beta = 115 gradi
    rec = C.Crystal(lat, ["Si"], [[0, 0, 0]]).reciprocal()
    verts, faces = C.brillouin_zone(rec)
    assert abs(_bz_volume(verts, faces) / abs(np.linalg.det(rec)) - 1) < 1e-6
    G = np.array([i * rec[0] + j * rec[1] + k * rec[2] for i in range(-3, 4) for j in range(-3, 4)
                  for k in range(-3, 4) if (i, j, k) != (0, 0, 0)])
    for v in verts:                                               # Wigner-Seitz: nessun G piu' vicino di Gamma
        assert np.all(np.linalg.norm(v - G, axis=1) >= np.linalg.norm(v) - 1e-6)


def test_bug11_database_volume():
    m = MATS["GaAs"]
    p = dict(m["params"])
    p["a"] *= 1.33                                                # volume +135%
    cr = C.from_prototype(C.prototypes()[m["prototype"]], m["species"], p)
    card = C.material_card(cr)
    assert card["database"]["status"] == "volume_diverso"
    assert all(v["level"] != "A" for v in card["solvers"].values())


def test_bug12_znte_default_not_vogl():
    card = C.material_card(mat("ZnTe"))
    assert card["default_solver"] != "tb" and "⚠" in card["solvers"]["tb"]["why"]


def test_bug12_znte_chip_is_orange():
    """L'etichetta del modello non verificato e' arancione «A · da verificare», non verde (29/11/2026)."""
    from ui_widgets import LEVEL_CHIP, UNVERIFIED_COLOR, solver_chip_spec
    sv = C.material_card(mat("ZnTe"))["solvers"]
    text, color = solver_chip_spec(sv["tb"])
    assert "da verificare" in text and color == UNVERIFIED_COLOR != LEVEL_CHIP["A"]
    text, color = solver_chip_spec(C.material_card(mat("GaAs"))["solvers"]["tb"])
    assert text == "A" and color == LEVEL_CHIP["A"]


def test_bug13_zero_gap():
    for f in (lambda: K.masses_slide(0.0, 0.34, 28.8), lambda: K.bands_slide(np.array([0.1]), 0.0, 0.34, 28.8)):
        try:
            f()
        except ValueError:
            pass
        else:
            raise AssertionError("E_G = 0 accettato")


def test_bug14_lowdin_quasi_degenerate():
    E = np.array([0.0, 1.0, 1.0 + 1e-6])
    P = np.ones((3, 3, 3)) * 0.1
    try:
        KP.lowdin(E, P, [0, 1], np.zeros((1, 3)))
    except ValueError as e:
        assert "Löwdin" in str(e)
    else:
        raise AssertionError("denominatore quasi nullo non segnalato")


def test_bug14_deuterium():
    cif = "data_x\n" + CELL.format(a=5.0) + """_symmetry_space_group_name_H-M 'P 1'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
D1 D 0 0 0
Li1 Li 0.5 0.5 0.5
"""
    c = C.from_cif(write_cif(cif))
    assert "H" in c.species and "deuterio" not in str(c.meta) or "idrogeno" in c.meta.get("warning", "")


def test_kp_step3_level_b_warning():
    """Diamante (e simili) senza form factor di livello A: il passo 3 usa l'empty-core di livello B e deve dire che
    i risultati sono solo qualitativi; se il modello chiude la gap di un isolante, lo deve dire."""
    d = mat("Diamante")
    sv, _ = C.solvers_for(d)
    assert sv["epm"]["level"] == "B" and sv["kp_general"]["level"] == "B"
    model = epm.PlaneWaves(d.standard()["primitive"], epm.EmptyCore({"C": (4, 0.6)}), 10.0, 8)
    note = KP.model_reliability_note(model.pot.level, model.pot.name, "insulator", -0.5, "lungo il percorso")
    assert "Livello B" in note and "qualitativi" in note and "non sono separate da una gap" in note
    assert "gap" not in KP.model_reliability_note("B", "x", "semimetal", 0.0).split("didattici")[1]  # grafite
    assert "Livello C" in KP.model_reliability_note("C", "NFE", "insulator", 3.0)
    assert KP.model_reliability_note("A", "Cohen-Bergstresser", "semiconductor", 1.2) is None


def test_bug16_slide_equals_kane_second_order():
    """Formule delle slide e Kane 8x8 puro: stesse masse al 2° ordine (convenzione degli elettroni)."""
    for m in K.MATERIALS.values():
        ms = K.masses_slide(m["Eg0"], m["Delta"], m["Ep"])
        mk = K.masses_8x8(K.kane_params(m["Eg0"], m["Delta"], m["Ep"]), "[100]")
        for b in ("e", "hh", "lh", "so"):
            assert abs(ms[b] - mk[b]) < 1e-3 * max(1, abs(mk[b])), (b, ms[b], mk[b])
    g = K.MATERIALS["GaAs"]
    ms = K.masses_slide(g["Eg0"], g["Delta"], g["Ep"])
    for b, v in (("e", 0.0532), ("lh", 0.0859), ("so", 0.2403), ("hh", -1.0)):
        assert abs(ms[b] - v) < 1e-3, (b, ms[b])


def test_bug17_remote_with_epm_source():
    """GaAs con E_G, E_P dal pseudopotenziale e termini remoti di Vurgaftman: niente scarto di Foreman,
    Ac = 1 + 2F, e il caso ibrido e' segnalato."""
    g = K.MATERIALS["GaAs"]
    Eg, Ep = 1.417, 18.3                       # valori del pseudopotenziale nella segnalazione
    p = K.remote_params_at(g, Eg, g["Delta"], Ep, renormalize=True, literature=False)
    assert abs(p["Ep"] - Ep) < 1e-12 and abs(p["Ac"] - (1 + 2 * g["F"])) < 1e-12
    lit = K.remote_params_at(g, g["Eg0"], g["Delta"], g["Ep"], renormalize=True)
    assert lit["Ac"] == 0.0 and abs(lit["Ep"] - g["Ep"]) > 1    # con Vurgaftman resta Foreman
    note = K.hybrid_remote_note(False, g["Ep"], Ep)
    assert note and "28.8" in note and "18.3" in note and "livello B" in note
    assert K.hybrid_remote_note(True, g["Ep"], g["Ep"]) is None


ATOMS = """loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
"""


def test_bug18_cif_disorder_without_occupancy():
    """Cl1 e Br1 sullo stesso sito senza colonna di occupazione: disordine chimico riconosciuto dalle
    posizioni, con lo stesso messaggio del caso con occupazioni parziali (non l'errore grezzo di seekpath)."""
    cif = "data_x\n" + CELL.format(a=5.6) + "_symmetry_space_group_name_H-M 'P 1'\n" + ATOMS + \
        "Na1 Na 0 0 0\nCl1 Cl 0.5 0.5 0.5\nBr1 Br 0.5 0.5 0.5\n"
    try:
        C.from_cif(write_cif(cif))
        raise AssertionError("CIF disordinato accettato")
    except C.CrystalError as e:
        assert "disordine chimico" in str(e) and "Br1/Cl1" in str(e), e
    # qualsiasi errore di seekpath diventa un CrystalError con una spiegazione, mai il testo della libreria
    import seekpath
    orig = seekpath.get_path
    seekpath.get_path = lambda *a, **k: (_ for _ in ()).throw(RuntimeError("Problem creating primitive cell"))
    try:
        mat("GaAs").standard()
        raise AssertionError("errore di seekpath non intercettato")
    except C.CrystalError as e:
        assert "Problem" not in str(e) and "seekpath" in str(e)
    finally:
        seekpath.get_path = orig


def test_bug18_cif_warnings_not_overwritten():
    """D (trattato come H) e occupazioni parziali: i due avvisi si sommano."""
    cif = "data_x\n" + CELL.format(a=5.0) + "_symmetry_space_group_name_H-M 'P 1'\n" + ATOMS + \
        "_atom_site_occupancy\nD1 D 0 0 0 1.0\nLi1 Li 0.5 0.5 0.5 0.9\n"
    w = C.from_cif(write_cif(cif)).meta["warning"]
    assert "idrogeno" in w and "occupazione parziale" in w, w


def _na_model():
    na = mat("Sodio")
    prim = na.standard()["primitive"]
    return na, epm.PlaneWaves(prim, epm.NearlyFree(-1.0), 30.0, C.valence_electrons("Na") * len(prim.species))


def test_bug19_odd_electrons_message():
    """Na: 1 elettrone per cella. I riquadri dicono «metallo», non «valenza non nota»; mai una gap negativa;
    per Cu/Fe/Ti la scheda spiega perché manca la valenza."""
    import kp_step2
    na, model = _na_model()
    assert model.n_electrons == 1 and model.band_edges(np.zeros((3, 4))) is None
    st = epm.edge_status(model.n_electrons, None)
    assert st == "odd" and "semipiena" in epm.EDGE_REASON[st] and epm.is_metallic(st)
    assert epm.edge_status(None, None) == "unknown" and "non noti" in epm.EDGE_REASON["unknown"]
    assert epm.edge_status(8, {"gap": -0.4}) == "overlap"
    txt = kp_step2.compare_text("Tight-binding", {"gap": -0.4}, {"gap": 1.1})
    assert txt[0] == "nessuna (metallo)" and "-" not in txt[0]
    for name in ("Rame", "Ferro (alfa)", "Titanato di stronzio"):
        card = C.material_card(mat(name))
        assert card["n_valence_primitive"] is None and C.valence_missing(card["valence"])
    assert "Sr" not in C.valence_missing(C.material_card(mat("Titanato di stronzio"))["valence"])
    assert "bande d" in C.VALENCE_MISSING_WHY


def test_bug19_metal_no_kane_group():
    """Passo 3 con un modello metallico: niente «Cima della valenza» né «Valenza + conduzione»."""
    na, model = _na_model()
    av = KP.preset_availability(epm.edge_status(model.n_electrons, None))
    assert not av["top_v"][0] and not av["vc"][0] and av["custom"][0]
    assert "Scelgo io le bande" in av["vc"][1]
    assert all(ok for ok, _ in KP.preset_availability("gap").values())
    assert [KP.band_kind(j, 1) for j in range(3)] == ["semipiena", "vuota", "vuota"]
    assert [KP.band_kind(j, 8) for j in (3, 4)] == ["valenza", "conduzione"]


def test_bug20_single_source_vurgaftman():
    """kp_core legge i parametri di Kane da data/kane_vurgaftman_2001.json: stessi numeri, nessuna tabella nel codice."""
    import inspect
    import json
    data = json.load(open(os.path.join(os.path.dirname(os.path.abspath(K.__file__)), "data",
                                       "kane_vurgaftman_2001.json"), encoding="utf-8"))["materials"]
    assert set(K.MATERIALS) == set(data)
    for name, m in K.MATERIALS.items():
        for k, v in m.items():
            assert v == data[name][k], (name, k)
    src = inspect.getsource(K)
    assert "0.565325" not in src and "28.8" not in src and "dict(a=" not in src


if __name__ == "__main__":
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    for t in tests:
        t()
        print("ok  ", t.__name__)
    print(f"{len(tests)} test superati")
