"""
crystal.py - Il cristallo: reticolo + base atomica.

Contiene tutto quello che si puo' dire del cristallo SENZA calcolare energie:
simmetria (spglib), cella primitiva standardizzata e percorso nella zona di
Brillouin (seekpath, convenzione HPKOT), geometria della zona di Brillouin,
scheda descrittiva e confronto con il database dei materiali.

Unita': lunghezze in Angstrom, vettori d'onda in 1/Angstrom (con il 2pi).
Convenzione: i vettori di reticolo sono le RIGHE della matrice 3x3.
"""

from __future__ import annotations

import json
import math
import os
from dataclasses import dataclass, field

import numpy as np
import spglib
import seekpath

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")


def load_json(name):
    with open(os.path.join(DATA, name), encoding="utf-8") as f:
        return json.load(f)


# ---------------------------------------------------------------------------
# Tavola periodica minima: simbolo <-> numero atomico (serve a spglib)
# ---------------------------------------------------------------------------
_SYMBOLS = ("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
            "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce "
            "Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn "
            "Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr").split()
Z_OF = {s: i + 1 for i, s in enumerate(_SYMBOLS)}
SYMBOL_OF = {i + 1: s for i, s in enumerate(_SYMBOLS)}


def periodic_group(Z):
    """Gruppo della tavola periodica (1-18) dal numero atomico; None per lantanidi/attinidi."""
    for start, length in ((1, 2), (3, 8), (11, 8), (19, 18), (37, 18), (55, 32), (87, 32)):
        if start <= Z < start + length:
            i = Z - start
            if length == 2:
                return 1 if i == 0 else 18
            if length == 8:
                return [1, 2, 13, 14, 15, 16, 17, 18][i]
            if length == 18:
                return i + 1
            # periodi 6-7: 2 + 14 f + 16
            if i < 2:
                return i + 1
            if i < 16:
                return None
            return i - 13
    return None


VALENCE_MISSING_WHY = ("Elementi di transizione (o terre rare): la valenza s/d non è univoca e i modelli s-p "
                       "dell'app (pseudopotenziale empty-core, tight-binding sp3) non descrivono le bande d. "
                       "Per questo l'app non conta gli elettroni e non indica cima della valenza e gap; "
                       "nessun valore viene inventato.")


def valence_missing(val):
    """Elementi senza valenza s-p univoca (dizionario elemento -> valenza o None)."""
    return sorted((s for s, v in val.items() if v is None), key=lambda s: Z_OF[s])


def valence_electrons(symbol):
    """Elettroni di valenza s+p per gli elementi dei gruppi principali (regola del gruppo).
    Per i metalli di transizione la valenza non e' univoca: ritorna None."""
    g = periodic_group(Z_OF[symbol])
    if g is None:
        return None
    if g in (1, 2):
        return g
    if g == 12:
        return 2
    if g >= 13:
        return g - 10
    return None


# ---------------------------------------------------------------------------
# Errori comprensibili
# ---------------------------------------------------------------------------
SYM_FAIL = ("Non riesco a determinare la simmetria del cristallo (spglib). Di solito succede con atomi "
            "sovrapposti o quasi, con un cristallo disordinato (più elementi sullo stesso sito) o con una cella "
            "degenere: controlla cella e coordinate.")
PATH_FAIL = ("Non riesco a costruire la cella primitiva standard e il percorso nella zona di Brillouin "
             "(seekpath). Di solito succede con atomi sovrapposti o quasi, con un cristallo disordinato (più "
             "elementi sullo stesso sito) o con coordinate scritte con poche cifre che rompono la simmetria: "
             "controlla le posizioni, oppure scrivi le frazioni esatte (1/3 invece di 0.333).")


class CrystalError(ValueError):
    """Errore sul cristallo, con un messaggio pensato per l'utente."""


# ---------------------------------------------------------------------------
# Reticoli e centrature
# ---------------------------------------------------------------------------
CENTERING = {
    "P": [[0, 0, 0]],
    "I": [[0, 0, 0], [0.5, 0.5, 0.5]],
    "F": [[0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]],
    "C": [[0, 0, 0], [0.5, 0.5, 0]],
    "A": [[0, 0, 0], [0, 0.5, 0.5]],
    "B": [[0, 0, 0], [0.5, 0, 0.5]],
    "R": [[0, 0, 0], [2/3, 1/3, 1/3], [1/3, 2/3, 2/3]],   # esagonale, setting obverse
}

# Sistemi cristallini: quali parametri sono liberi (gli altri sono fissati dalla simmetria)
SYSTEMS = {
    "cubico":       dict(free=["a"], centerings=["P", "I", "F"]),
    "tetragonale":  dict(free=["a", "c"], centerings=["P", "I"]),
    "ortorombico":  dict(free=["a", "b", "c"], centerings=["P", "C", "I", "F"]),
    "esagonale":    dict(free=["a", "c"], centerings=["P"]),
    "trigonale":    dict(free=["a", "c"], centerings=["R"]),
    "monoclino":    dict(free=["a", "b", "c", "beta"], centerings=["P", "C"]),
    "triclino":     dict(free=["a", "b", "c", "alpha", "beta", "gamma"], centerings=["P"]),
}
# I 14 reticoli di Bravais (simbolo di Pearson senza numero di atomi)
BRAVAIS = {"cP": ("cubico", "P"), "cI": ("cubico", "I"), "cF": ("cubico", "F"),
           "tP": ("tetragonale", "P"), "tI": ("tetragonale", "I"),
           "oP": ("ortorombico", "P"), "oC": ("ortorombico", "C"), "oI": ("ortorombico", "I"),
           "oF": ("ortorombico", "F"), "hP": ("esagonale", "P"), "hR": ("trigonale", "R"),
           "mP": ("monoclino", "P"), "mC": ("monoclino", "C"), "aP": ("triclino", "P")}


# Tolleranza di simmetria unica per spglib e seekpath (Angstrom): con valori diversi un CIF con
# coordinate a 4-5 decimali (0.3333) e' esagonale per spglib e triclino/ortorombico per seekpath.
SYMPREC = 1e-3


def fixed_cell_params(system, p):
    """Completa (a,b,c,alpha,beta,gamma) con i valori fissati dal sistema cristallino."""
    a = p["a"]
    if system == "cubico":
        return a, a, a, 90.0, 90.0, 90.0
    if system == "tetragonale":
        return a, a, p["c"], 90.0, 90.0, 90.0
    if system == "ortorombico":
        return a, p["b"], p["c"], 90.0, 90.0, 90.0
    if system in ("esagonale", "trigonale"):
        return a, a, p["c"], 90.0, 90.0, 120.0
    if system == "monoclino":
        return a, p["b"], p["c"], 90.0, p["beta"], 90.0
    return a, p["b"], p["c"], p["alpha"], p["beta"], p["gamma"]


def lattice_from_params(a, b, c, alpha, beta, gamma):
    """Matrice dei vettori (righe) dai sei parametri, convenzione standard
    (a lungo x, b nel piano xy)."""
    al, be, ga = (math.radians(x) for x in (alpha, beta, gamma))
    if not (0 < al < math.pi and 0 < be < math.pi and 0 < ga < math.pi):
        raise CrystalError("Gli angoli devono essere compresi fra 0 e 180 gradi.")
    ax = np.array([a, 0, 0])
    bx = np.array([b * math.cos(ga), b * math.sin(ga), 0])
    cx = c * math.cos(be)
    cy = c * (math.cos(al) - math.cos(be) * math.cos(ga)) / math.sin(ga)
    cz2 = c**2 - cx**2 - cy**2
    if cz2 <= 1e-10:
        raise CrystalError("Questi angoli non formano una cella valida (volume nullo o negativo).")
    return np.array([ax, bx, [cx, cy, math.sqrt(cz2)]])


def cell_params(lattice):
    a, b, c = (np.linalg.norm(v) for v in lattice)
    ang = lambda u, v: math.degrees(math.acos(np.clip(u @ v / np.linalg.norm(u) / np.linalg.norm(v), -1, 1)))
    return a, b, c, ang(lattice[1], lattice[2]), ang(lattice[0], lattice[2]), ang(lattice[0], lattice[1])


# ---------------------------------------------------------------------------
# Il cristallo
# ---------------------------------------------------------------------------
@dataclass
class Crystal:
    lattice: np.ndarray                 # (3,3) righe = vettori, Angstrom
    species: list                       # simboli chimici, uno per atomo
    frac: np.ndarray                    # (N,3) coordinate frazionarie
    name: str = "Cristallo"
    origin: str = ""                    # come e' stato costruito
    intended_sg: int | None = None      # gruppo spaziale voluto (per gli avvisi)
    meta: dict = field(default_factory=dict)

    def __post_init__(self):
        self.lattice = np.asarray(self.lattice, float)
        self.frac = np.mod(np.asarray(self.frac, float).reshape(-1, 3), 1.0)
        self.species = list(self.species)
        if len(self.species) != len(self.frac):
            raise CrystalError("Il numero di elementi non corrisponde al numero di posizioni.")
        for s in self.species:
            if s not in Z_OF:
                raise CrystalError(f"Elemento sconosciuto: '{s}'. Usa il simbolo chimico (es. Ga, As).")
        if abs(np.linalg.det(self.lattice)) < 1e-6:
            raise CrystalError("I vettori di reticolo sono complanari: la cella ha volume nullo.")

    # --- grandezze semplici
    @property
    def volume(self):
        return abs(np.linalg.det(self.lattice))

    @property
    def cart(self):
        return self.frac @ self.lattice

    @property
    def numbers(self):
        return [Z_OF[s] for s in self.species]

    @property
    def spg_cell(self):
        return (self.lattice, self.frac, self.numbers)

    def reciprocal(self):
        """Vettori del reticolo reciproco (righe), con il 2pi: a_i . b_j = 2pi delta_ij."""
        return 2 * np.pi * np.linalg.inv(self.lattice).T

    def formula(self):
        from collections import Counter
        cnt = Counter(self.species)
        g = 0
        for v in cnt.values():
            g = math.gcd(g, v)
        order = sorted(cnt, key=lambda s: (valence_electrons(s) or 0, Z_OF[s]))
        return "".join(f"{s}{cnt[s] // g if cnt[s] // g > 1 else ''}" for s in order), cnt

    def min_distance(self):
        """Distanza minima fra atomi (considerando le immagini periodiche)."""
        cart = self.cart
        best = np.inf
        shifts = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)]) @ self.lattice
        for i in range(len(cart)):
            d = cart[None, :, :] + shifts[:, None, :] - cart[i]
            r = np.linalg.norm(d, axis=-1)
            r[r < 1e-8] = np.inf
            best = min(best, r.min())
        return best

    # --- simmetria
    def symmetry(self, symprec=SYMPREC):
        """Analisi di simmetria con spglib. Solleva CrystalError con messaggi chiari."""
        dmin = self.min_distance()
        if dmin < 0.5:
            raise CrystalError(f"Atomi sovrapposti (distanza minima {dmin:.2f} A): controlla le coordinate.")
        try:
            ds = spglib.get_symmetry_dataset(self.spg_cell, symprec=symprec)
            prim = spglib.find_primitive(self.spg_cell, symprec=symprec)
        except Exception:
            ds = None
        if ds is None:
            raise CrystalError(SYM_FAIL)
        has_inv = any(np.array_equal(R, -np.eye(3, dtype=int)) for R in ds.rotations)
        n_prim = len(prim[2]) if prim is not None else len(self.species)
        warnings = []
        if self.intended_sg and self.intended_sg != ds.number:
            warnings.append(f"Hai indicato il gruppo {self.intended_sg}, ma la struttura ha simmetria "
                            f"{ds.international} (n. {ds.number}). Controlla posizioni e parametri.")
        if dmin < 1.2:
            warnings.append(f"Distanza minima fra atomi molto piccola ({dmin:.2f} A): e' realistica?")
        return dict(number=ds.number, international=ds.international, hall=ds.hall,
                    pointgroup=ds.pointgroup, has_inversion=has_inv, n_primitive=n_prim,
                    wyckoffs=list(ds.wyckoffs), equivalent=list(ds.equivalent_atoms),
                    min_distance=dmin, warnings=warnings,
                    crystal_system=crystal_system_of(ds.number))

    # --- seekpath: cella primitiva standard e percorso
    def standard(self, with_time_reversal=True):
        """Cella primitiva standardizzata e percorso (seekpath, HPKOT).
        Attenzione: seekpath puo' ruotare/ridefinire la cella; la trasformazione viene riportata."""
        try:
            r = seekpath.get_path(self.spg_cell, with_time_reversal=with_time_reversal, symprec=SYMPREC)
        except Exception:  # seekpath segnala celle non standardizzabili: mai il testo grezzo della libreria
            raise CrystalError(PATH_FAIL) from None
        prim = Crystal(np.array(r["primitive_lattice"]), [SYMBOL_OF[z] for z in r["primitive_types"]],
                       np.array(r["primitive_positions"]), name=self.name + " (primitiva std.)",
                       origin="seekpath")
        return dict(primitive=prim, path=r["path"], point_coords=r["point_coords"],
                    bravais=r["bravais_lattice"], bravais_extended=r["bravais_lattice_extended"],
                    transformation=np.array(r["primitive_transformation_matrix"]),
                    conv_lattice=np.array(r["conv_lattice"]),
                    rotation=np.array(r.get("rotation_matrix", np.eye(3))))

    # --- salvataggio
    def to_dict(self):
        return dict(name=self.name, lattice=self.lattice.tolist(), species=self.species,
                    frac=self.frac.tolist(), origin=self.origin, intended_sg=self.intended_sg,
                    meta=self.meta)

    @staticmethod
    def from_dict(d):
        return Crystal(np.array(d["lattice"]), d["species"], np.array(d["frac"]), d.get("name", "Cristallo"),
                       d.get("origin", ""), d.get("intended_sg"), d.get("meta", {}))


def crystal_system_of(sg):
    for lim, name in ((2, "triclino"), (15, "monoclino"), (74, "ortorombico"), (142, "tetragonale"),
                      (167, "trigonale"), (194, "esagonale"), (230, "cubico")):
        if sg <= lim:
            return name
    return "?"


# ---------------------------------------------------------------------------
# Costruzione: da prototipo, manuale, da gruppo spaziale, da CIF
# ---------------------------------------------------------------------------
def _expand_positions(sites, centering, params):
    env = {k: float(v) for k, v in params.items()}
    species, frac = [], []
    for site in sites:
        for xyz in site["xyz"]:
            p = [eval(str(c), {"__builtins__": {}}, env) if isinstance(c, str) else float(c) for c in xyz]
            for t in CENTERING[centering]:
                species.append(site["s"])
                frac.append(np.add(p, t))
    return species, np.mod(np.array(frac), 1.0)


def _dedupe(species, frac, tol=1e-4):
    """Toglie le copie dello STESSO elemento nella stessa posizione (generate dalla simmetria o
    dalla centratura). Due elementi diversi nello stesso punto non sono un doppione: restano
    entrambi e il controllo sulle distanze segnala la sovrapposizione."""
    out_s, out_f = [], []
    for s, f in zip(species, frac):
        f = np.mod(f, 1.0)
        dup = False
        for s2, f2 in zip(out_s, out_f):
            if s2 != s:
                continue
            d = np.abs(f - f2)
            d = np.minimum(d, 1 - d)
            if np.all(d < tol):
                dup = True
                break
        if not dup:
            out_s.append(s)
            out_f.append(f)
    return out_s, np.array(out_f)


SYSTEM_OF_LATTICE = {"cubic": "cubico", "hexagonal": "esagonale", "tetragonal": "tetragonale"}


def from_prototype(proto, species_map, params, name=None):
    """Cella convenzionale di un prototipo con le specie e i parametri dati."""
    missing = [p for p in proto["params"] if p not in params]
    if missing:
        raise CrystalError(f"Mancano i parametri {missing} per il prototipo '{proto['name']}'.")
    system = SYSTEM_OF_LATTICE[proto["lattice"]]
    lat = lattice_from_params(*fixed_cell_params(system, params))
    sp, frac = _expand_positions(proto["sites"], proto["centering"], params)
    sp = [species_map.get(s, s) for s in sp]
    sp, frac = _dedupe(sp, frac)
    return Crystal(lat, sp, frac, name=name or proto["name"], origin=f"prototipo {proto['aflow_label']}",
                   meta={"prototype": proto["id"], "aflow_label": proto["aflow_label"], "params": dict(params)})


def from_manual(bravais, params, basis, name="Cristallo personalizzato"):
    """Costruttore manuale: reticolo di Bravais (es. 'cF'), parametri, base
    [(elemento, [u,v,w]), ...] in coordinate frazionarie della cella CONVENZIONALE.
    La base viene replicata con le traslazioni di centratura."""
    if bravais not in BRAVAIS:
        raise CrystalError(f"Reticolo di Bravais sconosciuto: {bravais}")
    system, cen = BRAVAIS[bravais]
    lat = lattice_from_params(*fixed_cell_params(system, params))
    if not basis:
        raise CrystalError("La base atomica e' vuota: aggiungi almeno un atomo.")
    sp, frac = [], []
    for el, uvw in basis:
        for t in CENTERING[cen]:
            sp.append(el)
            frac.append(np.add(uvw, t))
    sp, frac = _dedupe(sp, frac)
    return Crystal(lat, sp, frac, name=name, origin=f"manuale ({bravais})")


def from_spacegroup(sg, params, wyckoff_sites, name="Cristallo da gruppo spaziale"):
    """Gruppo spaziale (numero o simbolo H-M) + siti dell'unita' asimmetrica
    [(elemento, [x,y,z]), ...]: le posizioni equivalenti si generano con le
    operazioni di simmetria (gemmi)."""
    import gemmi
    g = gemmi.find_spacegroup_by_number(sg) if isinstance(sg, int) else gemmi.find_spacegroup_by_name(str(sg))
    if g is None:
        raise CrystalError(f"Gruppo spaziale non riconosciuto: {sg}")
    system = crystal_system_of(g.number)
    note = ""
    if g.xhm().endswith(":R"):
        # Assi romboedrici: i parametri dell'app sono quelli esagonali (a, c). Le coordinate date
        # nel setting :R si portano nel setting esagonale (obverse) e si usano le sue operazioni:
        # a_r1 = (2/3,1/3,1/3), a_r2 = (-1/3,1/3,1/3), a_r3 = (-1/3,-2/3,1/3) in assi esagonali.
        M = np.array([[2, 1, 1], [-1, 1, 1], [-1, -2, 1]]) / 3.0
        wyckoff_sites = [(el, list(np.asarray(xyz, float) @ M)) for el, xyz in
                         [(el, [float(eval(str(c), {"__builtins__": {}}, {})) for c in xyz]) for el, xyz in wyckoff_sites]]
        g = gemmi.find_spacegroup_by_name(g.xhm()[:-2] + ":H")
        note = " (coordinate romboedriche convertite in assi esagonali)"
    lat = lattice_from_params(*fixed_cell_params(system, params))
    sp, frac = [], []
    for el, xyz in wyckoff_sites:
        for op in g.operations():
            sp.append(el)
            frac.append(op.apply_to_xyz(list(map(float, xyz))))
    sp, frac = _dedupe(sp, frac)
    return Crystal(lat, sp, frac, name=name, origin=f"gruppo spaziale {g.xhm()} (n. {g.number}){note}",
                   intended_sg=g.number)


def from_cif(path):
    """Legge un file CIF con gemmi (tutti i siti della cella, occupazioni parziali segnalate)."""
    import gemmi
    try:
        st = gemmi.read_small_structure(path)
    except Exception as e:
        raise CrystalError(f"File CIF non leggibile: {e}")
    try:
        # ordine: operazioni di simmetria del CIF, poi simbolo di Hall, H-M, numero
        st.determine_and_set_spacegroup("S.H12N")       # N = solo il numero (_symmetry_Int_Tables_number)
    except Exception as e:
        raise CrystalError(f"Gruppo spaziale del CIF non interpretabile: {e}")
    sites = st.get_all_unit_cell_sites()
    if not sites:
        raise CrystalError("Il CIF non contiene posizioni atomiche.")
    lat = np.array(st.cell.orth.mat).T          # colonne di orth = vettori di reticolo
    species = [s.element.name for s in sites]
    isotopes = sorted({x for x in species if x in ("D", "T")})
    species = ["H" if x in ("D", "T") else x for x in species]      # deuterio e trizio: idrogeno
    frac = np.array([[s.fract.x, s.fract.y, s.fract.z] for s in sites])
    occ = np.array([s.occ for s in sites])
    _check_disorder(st, sites, species, frac, occ, lat)
    partial = [s.label for s in sites if s.occ < 0.999]
    sp, frac = _dedupe(species, frac)
    c = Crystal(lat, sp, frac, name=st.name or os.path.basename(path), origin=f"CIF {os.path.basename(path)}")
    warnings = []
    if isotopes:
        warnings.append(f"{'/'.join(isotopes)} trattato come idrogeno (stessi elettroni; la massa cambia).")
    sg = getattr(st, "spacegroup", None)
    if sg is not None:
        c.intended_sg = sg.number
    if partial:
        warnings.append("Siti con occupazione parziale trattati come pieni: " + ", ".join(partial[:6]) + ".")
    if warnings:
        c.meta["warning"] = " ".join(warnings)
    return c


def _check_disorder(st, sites, species, frac, occ, lat):
    """Un CIF con disordine non descrive un cristallo periodico con una base fissa: l'app lo
    rifiuta con il motivo, invece di scartare atomi in silenzio (stechiometria e simmetria sbagliate).
    - disordine chimico: elementi diversi sullo stesso sito (es. Sr/La in Sr0.6La0.4TiO3);
    - disordine di posizione: lo stesso atomo distribuito su posizioni alternative a meno di 1 A.
    Un sito isolato con occupazione < 1 (vacanze) resta, con un avviso.
    Il disordine chimico si riconosce dalle posizioni (elementi diversi a meno di 0.5 A), anche se il CIF
    non ha la colonna _atom_site_occupancy."""
    shifts = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)])
    chem, pos = set(), set()
    species = np.asarray(species)
    for a in range(len(sites)):
        d = frac - frac[a]
        d = d - np.round(d)
        r = np.min(np.linalg.norm((d[:, None, :] + shifts[None]) @ lat, axis=2), axis=1)
        r[a] = np.inf
        for b in np.where((r < 0.5) & (species != species[a]))[0]:
            chem.add(tuple(sorted((sites[a].label, sites[b].label))))
        if occ[a] < 0.999:
            for b in np.where((r < 1.0) & (species == species[a]))[0]:
                pos.add(tuple(sorted((sites[a].label, sites[b].label))))
    if chem:
        ex = ", ".join("/".join(p) for p in sorted(chem)[:4])
        raise CrystalError(f"Il CIF descrive un cristallo con disordine chimico (più elementi sullo stesso sito: "
                           f"{ex}). L'app lavora con cristalli ordinati, con una base atomica fissa: usa una "
                           "struttura ordinata (per esempio una supercella con gli atomi assegnati) o il composto "
                           "senza sostituzioni.")
    if pos:
        ex = ", ".join("/".join(p) for p in sorted(pos)[:4])
        raise CrystalError(f"Il CIF descrive un disordine di posizione (lo stesso atomo su posizioni alternative a "
                           f"meno di 1 Å: {ex}). Tenere tutte le posizioni metterebbe atomi sovrapposti: scegli "
                           "una sola posizione per sito nel CIF.")


# ---------------------------------------------------------------------------
# Zona di Brillouin: poliedro di Wigner-Seitz del reticolo reciproco
# ---------------------------------------------------------------------------
def brillouin_zone(recip):
    """Vertici e facce della prima zona di Brillouin (cella di Wigner-Seitz del
    reticolo reciproco), per intersezione dei piani bisettori. Senza scipy."""
    # Base ridotta (Niggli) del reticolo reciproco: con celle molto allungate o oblique i vettori
    # che definiscono le facce non sono combinazioni piccole della base originale.
    try:
        red = spglib.niggli_reduce(np.asarray(recip, float), eps=1e-8)
    except Exception:
        red = None
    if red is None:
        red = np.asarray(recip, float)
    G = np.array([i * red[0] + j * red[1] + k * red[2]
                  for i in range(-2, 3) for j in range(-2, 3) for k in range(-2, 3)
                  if (i, j, k) != (0, 0, 0)])
    G = G[np.argsort(np.linalg.norm(G, axis=1))][:60]
    n = G
    h = 0.5 * np.sum(G**2, axis=1)              # piano: G.k = |G|^2 / 2
    verts = []
    tol = 1e-7 * np.max(h)
    m = len(G)
    for i in range(m):
        for j in range(i + 1, m):
            for k in range(j + 1, m):
                A = np.array([n[i], n[j], n[k]])
                if abs(np.linalg.det(A)) < 1e-10:
                    continue
                x = np.linalg.solve(A, [h[i], h[j], h[k]])
                if np.all(n @ x <= h + tol):
                    if not any(np.linalg.norm(x - v) < 1e-6 for v in verts):
                        verts.append(x)
    verts = np.array(verts)
    faces = []
    for i in range(m):
        on = np.where(np.abs(verts @ n[i] - h[i]) < 1e-6 * max(1, h[i]))[0]
        if len(on) >= 3:
            c = verts[on].mean(0)
            # ordina i vertici della faccia attorno al centro
            u = verts[on[0]] - c
            u /= np.linalg.norm(u)
            w = np.cross(n[i] / np.linalg.norm(n[i]), u)
            ang = np.arctan2((verts[on] - c) @ w, (verts[on] - c) @ u)
            faces.append(list(on[np.argsort(ang)]))
    return verts, faces


# ---------------------------------------------------------------------------
# Percorso k esplicito (seekpath) per i solutori
# ---------------------------------------------------------------------------
def kpath(crystal, n_per_angstrom=60, std=None):
    """Punti k lungo il percorso HPKOT nella cella primitiva standardizzata.
    Ritorna k cartesiani (1/A, con 2pi), coordinata lineare, etichette."""
    std = std or crystal.standard()
    prim = std["primitive"]
    B = prim.reciprocal()
    pc = std["point_coords"]
    ks, xs, ticks, labels = [], [], [], []
    x0 = 0.0
    for (p1, p2) in std["path"]:
        k1, k2 = np.array(pc[p1]) @ B, np.array(pc[p2]) @ B
        L = np.linalg.norm(k2 - k1)
        n = max(int(L * n_per_angstrom), 2)
        t = np.linspace(0, 1, n)
        if ticks and abs(ticks[-1] - x0) < 1e-9 and labels[-1] != p1:
            labels[-1] = labels[-1] + "|" + p1        # discontinuita' nel percorso
        elif not ticks:
            ticks.append(x0)
            labels.append(p1)
        ks.append(k1 + t[:, None] * (k2 - k1))
        xs.append(x0 + t * L)
        x0 += L
        ticks.append(x0)
        labels.append(p2)
    pretty = [lab.replace("GAMMA", "Γ") for lab in labels]
    return np.vstack(ks), np.concatenate(xs), ticks, pretty, std


# ---------------------------------------------------------------------------
# Database dei materiali, scheda descrittiva, solutori applicabili
# ---------------------------------------------------------------------------
_PROTOS = None
_MATS = None


def prototypes():
    global _PROTOS
    if _PROTOS is None:
        _PROTOS = {p["id"]: p for p in load_json("prototypes.json")["prototypes"]}
    return _PROTOS


def materials():
    global _MATS
    if _MATS is None:
        _MATS = load_json("materials.json")["materials"]
    return _MATS


_NIST = None


def nist_levels():
    """Autovalori LDA di valenza (eV) dal NIST SRD 141, per elemento."""
    global _NIST
    if _NIST is None:
        _NIST = load_json("atomic_levels_nist_lda.json")["elements"]
    return _NIST


def build_material(m):
    c = from_prototype(prototypes()[m["prototype"]], m["species"], m["params"], name=m["name"])
    c.meta["material"] = m["name"]
    return c


def database_match(crystal, sym=None):
    """Confronta il cristallo con il database: stessa composizione, stesso
    gruppo spaziale e volume per atomo entro il 5%.
    Livelli: 'presente' / 'volume_diverso' / 'composizione_presente' / 'assente'."""
    sym = sym or crystal.symmetry()
    f, cnt = crystal.formula()
    vpa = crystal.volume / len(crystal.species)
    same_comp = []
    for m in materials():
        mc = build_material(m)
        f2, _ = mc.formula()
        if f2 != f:
            continue
        same_comp.append(m)
        msym = mc.symmetry()
        if msym["number"] == sym["number"]:
            vpa2 = mc.volume / len(mc.species)
            if abs(vpa / vpa2 - 1) < 0.05:
                return dict(status="presente", material=m,
                            text=f"Presente nel database: {m['name']} ({m['params_source']})")
            # stessa struttura ma cella molto diversa: i parametri empirici (form factor, Vogl, Kane,
            # fononi) sono fittati a quel volume e non valgono qui -> nessun livello A
            return dict(status="volume_diverso", material=None, similar=m,
                        text=f"Stessa struttura di {m['name']} nel database, ma volume per atomo diverso del "
                             f"{100*(vpa/vpa2-1):+.0f}%: i parametri di letteratura valgono solo vicino al volume "
                             "di equilibrio, quindi qui non vengono usati (niente modelli di livello A).")
    if same_comp:
        return dict(status="composizione_presente", material=None,
                    text=f"La composizione {f} e' nel database, ma con un'altra struttura "
                         f"({', '.join(m['name'] for m in same_comp)}). Questa forma non e' nel database: "
                         "non significa che non esista.")
    return dict(status="assente", material=None,
                text=f"{f} con questa struttura non e' nel database. Non significa che non esista: "
                     "il database contiene solo i materiali con dati verificati.")


LEVELS = {
    "A": "A - parametri empirici pubblicati",
    "B": "B - modello per atomo (solo qualitativo)",
    "C": "C - elettrone libero / quasi libero (didattico)",
}


def is_tetrahedral_fcc(crystal, sym=None):
    """Diamante (227) o zincoblenda (216) con 2 atomi nella cella primitiva."""
    sym = sym or crystal.symmetry()
    return sym["number"] in (216, 227) and sym["n_primitive"] == 2


def solvers_for(crystal, sym=None, match=None):
    """Quali solutori sono applicabili, con quale livello e perche'."""
    sym = sym or crystal.symmetry()
    match = match or database_match(crystal, sym)
    m = match.get("material") if match["status"] == "presente" else None
    data = (m or {}).get("data", {})
    tetra = is_tetrahedral_fcc(crystal, sym)
    etype = (m or {}).get("electronic_type")
    out = {}
    out["free"] = dict(ok=True, level="C", why="Sempre disponibile: solo reticolo (parabole ripiegate).")
    out["nfe"] = dict(ok=True, level="C",
                      why="Didattico: V(G) uniforme sulla prima stella di G, con il fattore di struttura reale.")
    if etype in ("insulator",) or (etype == "semiconductor" and not data):
        out["free"]["why"] += " Fisicamente poco adatto a un solido ionico/covalente."
    if "epm" in data and tetra:
        out["epm"] = dict(ok=True, level="A", why=f"Form factor di Cohen-Bergstresser per {data['epm']}.")
    else:
        out["epm"] = dict(ok=True, level="B",
                          why="Pseudopotenziale empty-core (Ashcroft) per atomo: servono r_c e la valenza; solo qualitativo.")
    if "tb" in data and tetra:
        ventry = load_json("tb_vogl_1983.json")["materials"].get(data["tb"], {})
        out["tb"] = dict(ok=True, level="A", why=f"Tight-binding sp3s* di Vogl et al. per {data['tb']}."
                         + (f" ⚠ {ventry['warning']}" if ventry.get("warning") else ""),
                         unverified=not ventry.get("verified", True))
    else:
        nist = nist_levels()
        missing = sorted({s for s in crystal.species if s not in nist or nist[s]["eps_p_eV"] is None},
                         key=lambda s: Z_OF[s])
        if missing:
            out["tb"] = dict(ok=False, level="B",
                             why="Coefficienti universali di Harrison: mancano e_s/e_p per " + ", ".join(missing) +
                                 " (il NIST riporta solo orbitali occupati). Puoi inserirli a mano.")
        else:
            out["tb"] = dict(ok=True, level="B",
                             why="Coefficienti universali di Harrison (1989) con energie atomiche LDA del NIST: "
                                 "variante qualitativa (Harrison usava valori Hartree-Fock), base sp3 minima.")
    if tetra:
        if "kane" in data:
            out["kane"] = dict(ok=True, level="A", why=f"Kane 8x8 con i parametri di Vurgaftman per {data['kane']}.")
        else:
            out["kane"] = dict(ok=True, level="B",
                               why="Kane 8x8: E_G ed E_P si possono ricavare dal pseudopotenziale (Delta = 0 senza spin-orbita).")
    else:
        out["kane"] = dict(ok=False, level="-",
                           why="Il Kane 8x8 vale solo per diamante/zincoblenda vicino a Gamma.")
    out["kp_general"] = dict(ok=True, level=out["epm"]["level"],
                             why="k.p in un k0 qualsiasi dalle autofunzioni del pseudopotenziale.")
    # predefinito: il piu' accurato fra quelli che funzionano senza dati da inserire
    order = ["kane", "tb", "epm", "nfe", "free"]
    default = next((s for s in order if out[s]["ok"] and out[s]["level"] == "A" and not out[s].get("unverified")),
                   "nfe")
    return out, default


def material_card(crystal):
    """Scheda descrittiva: tutto quello che serve sapere prima di calcolare."""
    sym = crystal.symmetry()
    std = crystal.standard()
    prim = std["primitive"]
    match = database_match(crystal, sym)
    solv, default = solvers_for(crystal, sym, match)
    f, cnt = crystal.formula()
    val = {s: valence_electrons(s) for s in cnt}
    n_val = None
    if all(v is not None for v in val.values()):
        n_val = sum(valence_electrons(s) for s in prim.species)
    m = match.get("material") if match["status"] == "presente" else None
    a, b, c, al, be, ga = cell_params(crystal.lattice)
    return dict(
        name=(m or {}).get("name", crystal.name), formula=f, origin=crystal.origin,
        database=match, electronic_type=(m or {}).get("electronic_type", "non nota"),
        verified=(m or {}).get("params_verified"), params_source=(m or {}).get("params_source"),
        conventional=dict(a=a, b=b, c=c, alpha=al, beta=be, gamma=ga, volume=crystal.volume,
                          n_atoms=len(crystal.species)),
        primitive=dict(volume=prim.volume, n_atoms=len(prim.species),
                       basis=[(s, list(np.round(fr, 4))) for s, fr in zip(prim.species, prim.frac)]),
        spacegroup=sym["international"], sg_number=sym["number"], pointgroup=sym["pointgroup"],
        crystal_system=sym["crystal_system"], has_inversion=sym["has_inversion"],
        bravais=std["bravais_extended"], valence=val, n_valence_primitive=n_val,
        transformation=std["transformation"].tolist(), warnings=sym["warnings"] + (
            [crystal.meta["warning"]] if "warning" in crystal.meta else []),
        solvers=solv, default_solver=default)


def save_config(path, crystal, extra=None):
    with open(path, "w", encoding="utf-8") as f:
        json.dump({"version": 1, "crystal": crystal.to_dict(), "settings": extra or {}}, f, indent=1)


def load_config(path):
    with open(path, encoding="utf-8") as f:
        d = json.load(f)
    return Crystal.from_dict(d["crystal"]), d.get("settings", {})
