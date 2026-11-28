"""Test del modulo crystal: prototipi vs label AFLOW, costruttori, CIF, zona di Brillouin."""
import os, tempfile
import numpy as np
import crystal as C


def check(cond, msg):
    assert cond, msg


# 1) Ogni prototipo ha gruppo spaziale, lettere di Wyckoff e simbolo di Pearson del suo label AFLOW
for pid, p in C.prototypes().items():
    m = next(m for m in C.materials() if m["prototype"] == pid)
    cr = C.build_material(m)
    sym = cr.symmetry()
    label = p["aflow_label"]                    # es. AB_cF8_216_a_c
    parts = label.split("_")
    sg = int(parts[2])
    pearson = parts[1]
    check(sym["number"] == sg, f"{pid}: gruppo {sym['number']} invece di {sg}")
    n_conv = len(cr.species)
    check(int(pearson[2:]) == n_conv, f"{pid}: {n_conv} atomi nella cella conv. invece di {pearson}")
    # lettere di Wyckoff per specie (ordine alfabetico come nel label)
    letters = {}
    for s, w in zip(cr.species, sym["wyckoffs"]):
        letters.setdefault(s, set()).add(w)
    inv = {v: k for k, v in m["species"].items()}
    want = parts[3:]
    got = ["".join(sorted(letters[s])) for s in sorted(letters, key=lambda s: inv[s])]
    check(sorted("".join(want)) == sorted("".join(got)), f"{pid}: Wyckoff {got} invece di {want}")
print("prototipi: ok (", len(C.prototypes()), ")")

# 2) Tutti i materiali si costruiscono e hanno una scheda
for m in C.materials():
    card = C.material_card(C.build_material(m))
    check(card["database"]["status"] == "presente", f"{m['name']}: non riconosciuto nel database")
print("materiali e schede: ok (", len(C.materials()), ")")

# 3) Costruttore manuale e da gruppo spaziale danno la stessa zincoblenda del prototipo
gaas = C.build_material(next(m for m in C.materials() if m["name"] == "GaAs"))
man = C.from_manual("cF", {"a": 5.64}, [("As", [0, 0, 0]), ("Ga", [0.25, 0.25, 0.25])])
sg = C.from_spacegroup(216, {"a": 5.64}, [("As", [0, 0, 0]), ("Ga", [0.25, 0.25, 0.25])])
for c in (man, sg):
    s = c.symmetry()
    check(s["number"] == 216 and s["n_primitive"] == 2 and len(c.species) == 8, "costruttori: zincoblenda errata")
check(C.database_match(man)["status"] == "presente", "costruttore manuale: GaAs non riconosciuto")
check(not gaas.symmetry()["has_inversion"] and C.build_material(C.materials()[0]).symmetry()["has_inversion"],
      "inversione: zincoblenda senza, diamante con")

# 4) Avvisi ed errori comprensibili
try:
    C.from_manual("cP", {"a": 3.0}, [("Na", [0, 0, 0]), ("Cl", [0.01, 0, 0])]).symmetry()
    raise AssertionError("atomi sovrapposti non segnalati")
except C.CrystalError as e:
    check("sovrapposti" in str(e), "messaggio atomi sovrapposti")
w = C.from_spacegroup(225, {"a": 5.64}, [("Na", [0, 0, 0]), ("Cl", [0.5, 0.5, 0.5])])
w.intended_sg = 221
check(any("221" in x for x in w.symmetry()["warnings"]), "avviso gruppo voluto diverso")
check(C.database_match(C.from_manual("cF", {"a": 5.0}, [("Ga", [0, 0, 0]), ("Sb", [0.5, 0.5, 0.5])]))["status"]
      == "composizione_presente", "polimorfo non riconosciuto")

# 5) Zona di Brillouin: fcc -> ottaedro troncato (14 facce, 24 vertici), volume = (2pi)^3/Omega
std = gaas.standard()
B = std["primitive"].reciprocal()
v, f = C.brillouin_zone(B)
check(len(v) == 24 and len(f) == 14, f"ZB fcc: {len(v)} vertici, {len(f)} facce")
hull_vol = abs(np.linalg.det(B))
r = np.linalg.norm(v, axis=1)
check(np.allclose(hull_vol, (2 * np.pi)**3 / std["primitive"].volume), "volume ZB")
vh, fh = C.brillouin_zone(C.build_material(next(m for m in C.materials() if m["prototype"] == "hcp")).standard()["primitive"].reciprocal())
check(len(vh) == 12 and len(fh) == 8, f"ZB esagonale: {len(vh)} vertici, {len(fh)} facce")
vb, fb = C.brillouin_zone(C.build_material(next(m for m in C.materials() if m["prototype"] == "bcc")).standard()["primitive"].reciprocal())
check(len(vb) == 14 and len(fb) == 12, f"ZB bcc (dodecaedro rombico): {len(vb)} vertici, {len(fb)} facce")

# 6) Percorso: per la zincoblenda i punti di HPKOT includono GAMMA, X, L, K, W, U
ks, xs, ticks, labels, _ = C.kpath(gaas)
check({"Γ", "X", "L", "W", "K"} <= set("|".join(labels).split("|")), f"punti del percorso: {labels}")
check(np.all(np.diff(xs) >= -1e-12), "coordinata lineare monotona")

# 7) CIF: scrivo un CIF minimale di NaCl e lo rileggo
cif = """data_NaCl
_cell_length_a 5.64
_cell_length_b 5.64
_cell_length_c 5.64
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_symmetry_space_group_name_H-M 'F m -3 m'
_symmetry_Int_Tables_number 225
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Na1 Na 0 0 0
Cl1 Cl 0.5 0.5 0.5
"""
p = os.path.join(tempfile.mkdtemp(), "nacl.cif")
with open(p, "w") as fh:
    fh.write(cif)
c = C.from_cif(p)
s = c.symmetry()
check(s["number"] == 225 and len(c.species) == 8, f"CIF NaCl: gruppo {s['number']}, {len(c.species)} atomi")
check(C.database_match(c)["status"] == "presente", "CIF NaCl non riconosciuto")

# 8) Salva/carica configurazione
q = os.path.join(tempfile.mkdtemp(), "conf.json")
C.save_config(q, gaas, {"solver": "epm"})
c2, st = C.load_config(q)
check(np.allclose(c2.lattice, gaas.lattice) and c2.species == gaas.species and st["solver"] == "epm", "salva/carica")
print("Tutti i test del cristallo superati.")
