"""
tb.py - Tight-binding di Slater-Koster con orbitali s, p (e s*) sui primi vicini,
per un cristallo qualsiasi (i vicini si trovano dalla geometria).

    H_{i a, j b}(k) = sum_R exp(i k.(tau_j + R - tau_i)) E_ab(l, m, n; d)

con E_ab dalla tabella di Slater-Koster (coseni direttori l, m, n da i a j).

Parametri disponibili:
  A  Vogl, Hjalmarson, Dow (1983), modello sp3s* per diamante/zincoblenda:
     i loro V(s,s), V(x,x), V(x,y), V(sa,pc), ... vengono convertiti in integrali
     a due centri (V(s,s)=4Vss_sigma, V(x,x)=4/3 Vpp_sigma + 8/3 Vpp_pi,
     V(x,y)=4/3 (Vpp_sigma - Vpp_pi), V(sa,pc)=4/sqrt3 Vsp_sigma).
  B  Coefficienti universali di Harrison (Pure Appl. Chem. 61, 2161 (1989)):
     V_ll'm = eta_ll'm hbar^2/(m d^2), eta = -1.32 (ss sigma), 1.42 (sp sigma),
     2.22 (pp sigma), -0.63 (pp pi). Le energie atomiche e_s, e_p vanno fornite.
Energie in eV, distanze in Angstrom.
"""

from __future__ import annotations

import numpy as np

ORB = ["s", "px", "py", "pz", "s*"]
HBAR2_M = 7.61996424          # hbar^2/m0 in eV A^2
HARRISON_1989 = {"ss": -1.32, "sp": 1.42, "pps": 2.22, "ppp": -0.63}


def sk_block(l, m, n, V):
    """Matrice 5x5 di Slater-Koster fra l'atomo i (righe) e j (colonne), coseni (l,m,n) da i a j.
    V: dict con ss, s*s*, ss* (s su i, s* su j), s*s, sp (s su i, p su j), ps (s su j, p su i),
       s*p, ps*, pps, ppp."""
    c = np.array([l, m, n])
    E = np.zeros((5, 5))
    E[0, 0] = V.get("ss", 0.0)
    E[4, 4] = V.get("s*s*", 0.0)
    E[0, 4] = V.get("ss*", 0.0)
    E[4, 0] = V.get("s*s", 0.0)
    for a in range(3):
        E[0, 1 + a] = c[a] * V.get("sp", 0.0)
        E[1 + a, 0] = -c[a] * V.get("ps", 0.0)
        E[4, 1 + a] = c[a] * V.get("s*p", 0.0)
        E[1 + a, 4] = -c[a] * V.get("ps*", 0.0)
        for b in range(3):
            if a == b:
                E[1 + a, 1 + b] = c[a]**2 * V["pps"] + (1 - c[a]**2) * V["ppp"]
            else:
                E[1 + a, 1 + b] = c[a] * c[b] * (V["pps"] - V["ppp"])
    return E


def neighbors(prim, shell_tol=0.05):
    """Coppie di primi vicini (i, j, vettore d da i a j) nella cella primitiva.
    Ogni atomo ha la sua distanza di primo vicino d_i: la coppia (i, j) entra se e' fra i primi
    vicini di almeno uno dei due, cioe' r <= (1 + tol) max(d_i, d_j). Con una sola distanza minima
    globale gli atomi con legami piu' lunghi (Sr in SrTiO3: Sr-O 2.76 A contro Ti-O 1.95 A)
    restavano senza vicini."""
    cart = prim.cart
    L = prim.lattice
    R = np.array([[a, b, c] for a in range(-2, 3) for b in range(-2, 3) for c in range(-2, 3)]) @ L
    n = len(cart)
    dmin_at = np.full(n, np.inf)
    for i in range(n):
        for j in range(n):
            r = np.linalg.norm(cart[j] + R - cart[i], axis=1)
            r[r < 1e-8] = np.inf
            dmin_at[i] = min(dmin_at[i], r.min())
    pairs = []
    for i in range(n):
        for j in range(n):
            d = cart[j] + R - cart[i]
            r = np.linalg.norm(d, axis=1)
            cut = (1 + shell_tol) * max(dmin_at[i], dmin_at[j])
            for v, rr in zip(d, r):
                if 1e-8 < rr <= cut:
                    pairs.append((i, j, v))
    return pairs, float(dmin_at.min())


class TightBinding:
    def __init__(self, prim, onsite, hopping, n_electrons=None):
        """onsite[i] = {'s':, 'p':, 's*':} per l'atomo i (s* facoltativo); hopping(i, j, d) -> dict V.
        La base ha 5 orbitali per atomo (s, p, s*) solo se il modello ha davvero l'orbitale s*
        (Vogl); altrimenti 4 (s, p): niente stati fittizi ad alta energia nei grafici."""
        self.prim = prim
        self.pairs, self.dmin = neighbors(prim)
        self.n_atoms = len(prim.species)
        self.onsite = onsite
        self.n_electrons = n_electrons
        self.norb = 5 if all("s*" in o for o in onsite) else 4
        self.blocks = []
        for i, j, d in self.pairs:
            r = np.linalg.norm(d)
            self.blocks.append((i, j, d, sk_block(*(d / r), hopping(i, j, d))[:self.norb, :self.norb]))

    @property
    def size(self):
        return self.norb * self.n_atoms

    def hamiltonian(self, k):
        H = np.zeros((self.size, self.size), complex)
        no = self.norb
        for i, os_ in enumerate(self.onsite):
            sl = slice(no * i, no * i + no)
            H[sl, sl] += np.diag([os_["s"], os_["p"], os_["p"], os_["p"], os_.get("s*", 0.0)][:no])
        for i, j, d, blk in self.blocks:
            H[no * i:no * i + no, no * j:no * j + no] += np.exp(1j * k @ d) * blk
        return 0.5 * (H + H.conj().T)

    def solve(self, kpts, nbands=None):
        kpts = np.atleast_2d(kpts)
        E = np.array([np.linalg.eigvalsh(self.hamiltonian(k)) for k in kpts])
        return E[:, :nbands] if nbands else E

    def band_edges(self, E):
        if not self.n_electrons or self.n_electrons % 2:
            return None
        nv = self.n_electrons // 2
        if E.shape[1] <= nv:
            return None
        vbm, cbm = E[:, nv - 1].max(), E[:, nv].min()
        return dict(n_valence_bands=nv, vbm=vbm, cbm=cbm, gap=cbm - vbm,
                    k_vbm=int(E[:, nv - 1].argmax()), k_cbm=int(E[:, nv].argmin()))


def vogl_model(prim, entry, anion_species, n_electrons=8):
    """Modello sp3s* di Vogl et al. su un cristallo diamante/zincoblenda.
    anion_species: simbolo dell'anione (per il diamante qualunque dei due atomi)."""
    o, h = entry["onsite"], entry["hopping"]
    k = np.sqrt(3) / 4
    is_anion = [s == anion_species for s in prim.species]
    if sum(is_anion) != 1:                 # diamante: il primo atomo fa da 'anione'
        is_anion = [True] + [False] * (len(prim.species) - 1)
    onsite = [dict(s=o["Esa"], p=o["Epa"], **{"s*": o["Es*a"]}) if a else
              dict(s=o["Esc"], p=o["Epc"], **{"s*": o["Es*c"]}) for a in is_anion]
    Vss, Vxx, Vxy = h["Vss"] / 4, h["Vxx"], h["Vxy"]
    pps, ppp = (Vxx + 2 * Vxy) / 4, (Vxx - Vxy) / 4
    sp_ac = k * h["Vsapc"]         # s sull'anione, p sul catione
    sp_ca = k * h["Vscpa"]         # s sul catione, p sull'anione
    s_ac = k * h["Vs*apc"]         # s* sull'anione, p sul catione
    s_ca = k * h["Vpas*c"]         # s* sul catione, p sull'anione

    def hopping(i, j, d):
        if is_anion[i] and not is_anion[j]:          # i = anione, j = catione
            return dict(ss=Vss, pps=pps, ppp=ppp, sp=sp_ac, ps=sp_ca, **{"s*p": s_ac, "ps*": s_ca})
        if is_anion[j] and not is_anion[i]:          # i = catione, j = anione
            return dict(ss=Vss, pps=pps, ppp=ppp, sp=sp_ca, ps=sp_ac, **{"s*p": s_ca, "ps*": s_ac})
        raise ValueError("Vogl sp3s*: i primi vicini devono essere anione-catione.")

    return TightBinding(prim, onsite, hopping, n_electrons)


def harrison_model(prim, term_values, n_electrons=None):
    """Coefficienti universali di Harrison (1989), solo s e p, d^-2.
    term_values = {elemento: (e_s, e_p)} in eV, da fornire (es. Harrison 1980)."""
    missing = [s for s in set(prim.species) if s not in term_values]
    if missing:
        raise ValueError(f"Servono e_s ed e_p (eV) per: {', '.join(missing)}")
    onsite = [dict(s=term_values[s][0], p=term_values[s][1]) for s in prim.species]

    def hopping(i, j, d):
        f = HBAR2_M / np.dot(d, d)
        sp = HARRISON_1989["sp"] * f
        return dict(ss=HARRISON_1989["ss"] * f, sp=sp, ps=sp,
                    pps=HARRISON_1989["pps"] * f, ppp=HARRISON_1989["ppp"] * f)

    return TightBinding(prim, onsite, hopping, n_electrons)
