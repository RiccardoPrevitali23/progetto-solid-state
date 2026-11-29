"""
epm.py - Bande con onde piane (pseudopotenziale empirico) per un cristallo qualsiasi.

    H_GG'(k) = hbar^2 |k+G|^2 / 2m0  delta_GG'  +  V(G - G')
    V(G)     = sum_j  u_j(|G|)  exp(-i G . tau_j)        (somma sugli atomi della cella primitiva)

u_j e' il form factor dell'atomo j (normalizzato al volume della cella).
Potenziali disponibili, dal piu' affidabile al piu' didattico:

  A  CohenBergstresser   form factor empirici (Phys. Rev. 141, 789 (1966)), solo
                         diamante/zincoblenda, valori discreti a |G|^2 = 3, 4, 8, 11 (2pi/a)^2
  B  EmptyCore           pseudopotenziale empty-core di Ashcroft schermato con
                         Thomas-Fermi: richiede valenza Z e raggio r_c per elemento
  C  NearlyFree          V uniforme sulla prima stella di G, con il fattore di struttura reale
  C  Free                V = 0: parabole ripiegate (reticolo vuoto)

Spin-orbita non incluso (estensione possibile: termine non locale sugli stati p).
Unita': eV, Angstrom, 1/Angstrom (con il 2pi).
"""

from __future__ import annotations

import time
import numpy as np

C0A = 3.80998212      # hbar^2/2m0 in eV A^2
RY = 13.605693        # 1 Ry in eV
E2 = 14.3996454       # e^2/(4 pi eps0) in eV A
A0 = 0.529177211      # raggio di Bohr in A


# ---------------------------------------------------------------------------
# Potenziali
# ---------------------------------------------------------------------------
class Free:
    level, name = "C", "Elettrone libero (reticolo vuoto)"

    def setup(self, prim):
        pass

    def V(self, dG, prim):
        return np.zeros(len(dG), complex)


class NearlyFree:
    """V(G) = V0 * S(G) sulla prima stella non nulla di G; S = fattore di struttura
    normalizzato della base reale. V0 in eV (V0 < 0 attrattivo)."""
    level, name = "C", "Elettrone quasi libero"

    def __init__(self, V0=-1.0):
        self.V0 = V0

    def setup(self, prim):
        B = prim.reciprocal()
        G = np.array([i * B[0] + j * B[1] + k * B[2] for i in (-1, 0, 1) for j in (-1, 0, 1)
                      for k in (-1, 0, 1) if (i, j, k) != (0, 0, 0)])
        self.g1 = np.min(np.linalg.norm(G, axis=1))

    def V(self, dG, prim):
        g = np.linalg.norm(dG, axis=1)
        S = np.exp(-1j * dG @ prim.cart.T).mean(axis=1)
        return np.where(np.abs(g - self.g1) < 1e-6 * self.g1, self.V0 * S, 0.0)


class CohenBergstresser:
    """Form factor di Cohen-Bergstresser. Il materiale va su un cristallo
    diamante/zincoblenda con 2 atomi nella cella primitiva. Per la zincoblenda
    l'anione e' assegnato al form factor (V_S + V_A)/2 e il catione a (V_S - V_A)/2:
    lo scambio equivale a un'inversione e non cambia le bande."""
    level = "A"

    def __init__(self, entry, name="", anion=None):
        self.e = entry
        self.name = f"Cohen-Bergstresser 1966 ({name})"
        self.anion = anion

    def setup(self, prim):
        if len(prim.species) != 2:
            raise ValueError("Cohen-Bergstresser richiede 2 atomi nella cella primitiva.")
        self.a = (4 * prim.volume)**(1 / 3)          # costante cubica della fcc
        self.units = (2 * np.pi / self.a)**2
        VS = {int(k): v for k, v in self.e["VS"].items()}
        VA = {int(k): v for k, v in self.e["VA"].items()}
        self.u = {}
        for idx, s in enumerate(prim.species):
            sign = 1 if (s == self.anion or (self.anion is None and idx == 0)) else -1
            tab = {}
            for g2 in (3, 4, 8, 11):
                vs, va = VS.get(g2, 0.0), VA.get(g2, 0.0)
                tab[g2] = 0.5 * (vs + sign * va) * RY
            self.u[idx] = tab

    def V(self, dG, prim):
        g2 = np.sum(dG**2, axis=1) / self.units
        n = np.rint(g2).astype(int)
        ok = np.abs(g2 - n) < 1e-6
        out = np.zeros(len(dG), complex)
        for idx, tau in enumerate(prim.cart):
            uj = np.array([self.u[idx].get(int(x), 0.0) for x in n])
            out += np.where(ok, uj, 0.0) * np.exp(-1j * dG @ tau)
        return out


class EmptyCore:
    """Pseudopotenziale empty-core di Ashcroft, schermato alla Thomas-Fermi:
        u_j(q) = -(4 pi Z_j e^2 / (Omega q^2)) cos(q r_c,j) / eps(q),  eps = 1 + k_TF^2 / q^2.
    params = {elemento: (Z, r_c in A)}. Solo qualitativo (livello B)."""
    level, name = "B", "Empty-core di Ashcroft + Thomas-Fermi"

    def __init__(self, params):
        self.params = params

    def setup(self, prim):
        missing = [s for s in set(prim.species) if s not in self.params]
        if missing:
            raise ValueError(f"Mancano valenza e r_c per: {', '.join(missing)}")
        nval = sum(self.params[s][0] for s in prim.species)
        n = nval / prim.volume
        kF = (3 * np.pi**2 * n)**(1 / 3)
        self.kTF2 = 4 * kF / (np.pi * A0)

    def V(self, dG, prim):
        q = np.linalg.norm(dG, axis=1)
        q2 = np.where(q > 1e-9, q**2, 1.0)
        out = np.zeros(len(dG), complex)
        for s, tau in zip(prim.species, prim.cart):
            Z, rc = self.params[s]
            u = -4 * np.pi * Z * E2 / (prim.volume * q2) * np.cos(q * rc) / (1 + self.kTF2 / q2)
            out += np.where(q > 1e-9, u, 0.0) * np.exp(-1j * dG @ tau)
        return out


# ---------------------------------------------------------------------------
# Modello a onde piane
# ---------------------------------------------------------------------------
MAX_PW = 1500        # oltre, ogni punto k richiede di diagonalizzare una matrice troppo grande


def npw_estimate(prim, ecut):
    """Numero di onde piane con |k+G|^2 C <= ecut: volume della sfera / volume della cella reciproca."""
    gmax = np.sqrt(ecut / C0A)
    return prim.volume * gmax**3 / (6 * np.pi**2)


def ecut_for_npw(prim, n):
    """E_cut [eV] che da' circa n onde piane in questa cella."""
    return C0A * (6 * np.pi**2 * n / prim.volume)**(2 / 3)


class PlaneWaves:
    def __init__(self, prim, potential, ecut=None, n_electrons=None):
        """prim: Crystal primitivo; ecut: energia cinetica massima delle onde piane [eV]."""
        self.prim = prim
        self.pot = potential
        self.B = prim.reciprocal()
        potential.setup(prim)
        if ecut is None:
            # default: 21 (2pi/a)^2 come Cohen-Bergstresser, con a = lato cubico equivalente
            a = (4 * prim.volume)**(1 / 3) if len(prim.species) <= 2 else prim.volume**(1 / 3)
            ecut = 21 * C0A * (2 * np.pi / a)**2
        self.ecut = ecut
        self.n_electrons = n_electrons
        self._build_G()

    def _build_G(self):
        gmax = np.sqrt(self.ecut / C0A)
        nmax = [int(np.ceil(gmax * np.linalg.norm(a) / (2 * np.pi))) + 1 for a in self.prim.lattice]
        idx = np.array([(i, j, k) for i in range(-nmax[0], nmax[0] + 1)
                        for j in range(-nmax[1], nmax[1] + 1) for k in range(-nmax[2], nmax[2] + 1)])
        G = idx @ self.B
        keep = np.sum(G**2, axis=1) <= gmax**2 + 1e-9
        n = int(keep.sum())
        if n > MAX_PW:
            raise ValueError(
                f"Con E_cut = {self.ecut:.0f} eV servirebbero {n} onde piane (limite {MAX_PW}: in ogni punto k "
                f"andrebbe diagonalizzata una matrice {n}×{n}). La cella primitiva ha {len(self.prim.species)} "
                f"atomi: abbassa E_cut a {ecut_for_npw(self.prim, MAX_PW):.0f} eV o meno. Con celle così grandi "
                "un pseudopotenziale per atomo resta comunque solo qualitativo.")
        self.G = G[keep]
        self.Gidx = idx[keep]
        # V dipende solo da G - G': lo si calcola sulle differenze DISTINTE (poche migliaia) e poi lo si
        # distribuisce sulla matrice, invece di costruire tensori n^2 x (atomi)
        D = (self.Gidx[:, None, :] - self.Gidx[None, :, :]).reshape(-1, 3)
        span = 2 * np.array(nmax) + 1
        key = ((D[:, 0] + span[0]) * (2 * span[1] + 1) + (D[:, 1] + span[1])) * (2 * span[2] + 1) + (D[:, 2] + span[2])
        uk, first, inv = np.unique(key, return_index=True, return_inverse=True)
        Vu = self.pot.V(D[first] @ self.B, self.prim)
        self.Vmat = Vu[inv].reshape(n, n)

    @property
    def n_pw(self):
        return len(self.G)

    def hamiltonian(self, k):
        kg = k + self.G
        H = self.Vmat.copy()
        H[np.diag_indices_from(H)] += C0A * np.sum(kg**2, axis=1)
        return H

    def solve(self, kpts, nbands=8, vectors=False):
        kpts = np.atleast_2d(kpts)
        E = np.empty((len(kpts), nbands))
        Cs = [] if vectors else None
        for i, k in enumerate(kpts):
            if vectors:
                w, v = np.linalg.eigh(self.hamiltonian(k))
                E[i] = w[:nbands]
                Cs.append(v)
            else:
                E[i] = np.linalg.eigvalsh(self.hamiltonian(k))[:nbands]
        return (E, Cs) if vectors else E

    def full(self, k):
        """Tutti gli autovalori e autovettori in k (serve al k.p)."""
        return np.linalg.eigh(self.hamiltonian(k))

    # --- riferimenti di energia
    def band_edges(self, E):
        """VBM, CBM e gap dalle bande E (nk, nb), se il numero di elettroni e' noto e pari."""
        if not self.n_electrons or self.n_electrons % 2:
            return None
        nv = self.n_electrons // 2
        if E.shape[1] <= nv:
            return None
        vbm, cbm = E[:, nv - 1].max(), E[:, nv].min()
        return dict(n_valence_bands=nv, vbm=vbm, cbm=cbm, gap=cbm - vbm,
                    k_vbm=int(E[:, nv - 1].argmax()), k_cbm=int(E[:, nv].argmin()))

    def convergence(self, kpts, nbands=8, factor=1.5):
        """Differenza massima sulle prime nbands bande aumentando il cutoff di 'factor'."""
        E1 = self.solve(kpts, nbands)
        big = PlaneWaves(self.prim, self.pot, self.ecut * factor, self.n_electrons)
        E2_ = big.solve(kpts, nbands)
        return float(np.max(np.abs(E2_ - E1))), big.n_pw


GAP_MIN = 0.02   # eV: sotto questa soglia valenza e conduzione si toccano (stessa soglia dei grafici)

EDGE_REASON = {
    "unknown": "elettroni di valenza non noti",
    "odd": "numero dispari di elettroni per cella: banda semipiena, è un metallo in questo modello",
    "few_bands": "servono più bande calcolate della metà degli elettroni",
    "overlap": "valenza e conduzione si sovrappongono: metallo o semimetallo in questo modello",
    "gap": "",
}


def edge_status(n_electrons, edges, nbands=None):
    """Classifica le bande di un modello per i riquadri del passo 2 e i preset del passo 3:
    'unknown' (valenza non nota), 'odd' (numero dispari: metallo), 'few_bands', 'overlap' (gap <= 0),
    'gap'. Non usa valori nuovi: solo il conteggio degli elettroni e i bordi gia' calcolati."""
    if not n_electrons:
        return "unknown"
    if n_electrons % 2:
        return "odd"
    if edges is None:
        return "few_bands"
    return "gap" if edges["gap"] > GAP_MIN else "overlap"


def is_metallic(status):
    return status in ("odd", "overlap")


def bands_along_path(model, ks, nbands=8, progress=None):
    """Bande lungo un percorso; progress(frazione) viene chiamata durante il calcolo."""
    t0 = time.time()
    E = np.empty((len(ks), nbands))
    for i, k in enumerate(ks):
        E[i] = np.linalg.eigvalsh(model.hamiltonian(k))[:nbands]
        if progress and i % 10 == 0:
            progress(i / len(ks))
    return E, time.time() - t0


def model_for(crystal_prim, solver, card, data_epm=None, emptycore_params=None, V0=-1.0, ecut=None):
    """Costruisce il modello a onde piane giusto per il solutore scelto."""
    nel = card.get("n_valence_primitive")
    if solver == "free":
        pot = Free()
    elif solver == "nfe":
        pot = NearlyFree(V0)
    elif solver == "epm" and data_epm is not None:
        m = card["database"]["material"]
        anion = m["species"].get("A") if m and m["prototype"] == "zincblende" else None
        pot = CohenBergstresser(data_epm, m["formula"] if m else "", anion=anion)
    else:
        pot = EmptyCore(emptycore_params or {})
    return PlaneWaves(crystal_prim, pot, ecut, nel)
