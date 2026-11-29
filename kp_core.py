"""
kp_core.py - Fisica del metodo k·p per semiconduttori zinc-blende a gap diretta.

Tre modelli, dal piu' semplice al piu' completo:

1. "slide"  - formule chiuse delle slide (Lecture 05d, p. 41): teoria delle
              perturbazioni al 2° ordine, solo le bande in Gamma, bande paraboliche.
2. "kane"   - stesso modello fisico (Kane: banda s di conduzione + 3 bande p di
              valenza + spin-orbita), ma l'hamiltoniana 8x8 viene diagonalizzata
              ESATTAMENTE invece che sviluppata al 2° ordine -> non-parabolicita'.
3. "remote" - Kane 8x8 + effetto delle bande remote (lontane in energia),
              incluso tramite i parametri di Luttinger e il parametro F
              (Vurgaftman, Meyer, Ram-Mohan, J. Appl. Phys. 89, 5815 (2001)).
              Corregge la massa della heavy hole e introduce l'anisotropia (warping).

Unita': energie in eV, k in nm^-1, masse in unita' di m0.
Zero delle energie = cima della banda di valenza (heavy/light hole in Gamma).
"""

import numpy as np

C0 = 0.0380998  # hbar^2 / (2 m0)  in eV nm^2

# --------------------------------------------------------------------------
# Parametri dei materiali (Vurgaftman et al. 2001, T = 0 K)
#   a [nm], Eg0 [eV], Delta [eV], me [m0], gamma1..3, Ep [eV], F,
#   Varshni alpha [eV/K], beta [K]
# --------------------------------------------------------------------------
MATERIALS = {
    "GaAs": dict(a=0.565325, Eg0=1.519, Delta=0.341, me=0.067,
                 g1=6.98, g2=2.06, g3=2.93, Ep=28.8, F=-1.94,
                 alpha=5.405e-4, beta=204.0),
    "InAs": dict(a=0.60583, Eg0=0.417, Delta=0.39, me=0.026,
                 g1=20.0, g2=8.5, g3=9.2, Ep=21.5, F=-2.90,
                 alpha=2.76e-4, beta=93.0),
    "InSb": dict(a=0.64794, Eg0=0.235, Delta=0.81, me=0.0135,
                 g1=34.8, g2=15.5, g3=16.5, Ep=23.3, F=-0.23,
                 alpha=3.2e-4, beta=170.0),
    "InP":  dict(a=0.58697, Eg0=1.4236, Delta=0.108, me=0.0795,
                 g1=5.08, g2=1.60, g3=2.10, Ep=20.7, F=-1.31,
                 alpha=3.63e-4, beta=162.0),
    "GaSb": dict(a=0.60959, Eg0=0.812, Delta=0.76, me=0.039,
                 g1=13.4, g2=4.7, g3=6.0, Ep=27.0, F=-1.63,
                 alpha=4.17e-4, beta=140.0),
}

DIRECTIONS = {
    "[100]": np.array([1.0, 0.0, 0.0]),
    "[110]": np.array([1.0, 1.0, 0.0]) / np.sqrt(2),
    "[111]": np.array([1.0, 1.0, 1.0]) / np.sqrt(3),
}
# punto del bordo zona verso cui punta ciascuna direzione (fcc)
DIRECTION_POINT = {"[100]": "X", "[110]": "K", "[111]": "L"}

BANDS = ["e", "hh", "lh", "so"]
BAND_NAMES = {"e": "Conduzione (e)", "hh": "Heavy hole", "lh": "Light hole",
              "so": "Split-off"}


def varshni(Eg0, alpha, beta, T):
    """Gap in funzione della temperatura (legge di Varshni)."""
    return Eg0 - alpha * T**2 / (T + beta) if T > 0 else Eg0


# --------------------------------------------------------------------------
# Spin-orbita: H_so = (2Delta/3) L·S - Delta/3   sugli stati p
# Base (8 stati) = spin (up, down)  x  orbitale (S, X, Y, Z)
# --------------------------------------------------------------------------
def _build_LS():
    eps = np.zeros((3, 3, 3))
    for i, j, k in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
        eps[i, j, k], eps[i, k, j] = 1, -1
    L = []
    for k in range(3):
        Lk = np.zeros((4, 4), complex)
        Lk[1:, 1:] = -1j * eps[k]          # (L_k)_ij = -i eps_kij  sugli stati X,Y,Z
        L.append(Lk)
    sx = np.array([[0, 1], [1, 0]], complex) / 2
    sy = np.array([[0, -1j], [1j, 0]], complex) / 2
    sz = np.array([[1, 0], [0, -1]], complex) / 2
    return sum(np.kron(s, Lk) for s, Lk in zip((sx, sy, sz), L))


LS = _build_LS()
P_ORB = np.kron(np.eye(2), np.diag([0, 1, 1, 1]).astype(complex))  # proiettore sugli stati p


def h_so(Delta):
    return (2 * Delta / 3) * LS - (Delta / 3) * P_ORB


# --------------------------------------------------------------------------
# Parametri effettivi dei due modelli 8x8
# --------------------------------------------------------------------------
def kane_params(Eg, Delta, Ep):
    """Kane 'puro': solo le bande in Gamma + termine di elettrone libero."""
    return dict(Eg=Eg, Delta=Delta, Ep=Ep, Ac=1.0, g1p=-1.0, g2p=0.0, g3p=0.0)


def remote_params(Eg, Delta, Ep, F, g1, g2, g3, me=None, renormalize=False):
    """Kane 8x8 + bande remote.

    I parametri di Luttinger g1..g3 contengono gia' l'effetto della banda di
    conduzione: nell'8x8 la si tratta esplicitamente, quindi va sottratta
    (parametri 'modificati' g'):  g1' = g1 - Ep/(3Eg),  g2,3' = g2,3 - Ep/(6Eg).

    renormalize=True: si sceglie Ep in modo che il termine diagonale della
    conduzione (1+2F) sia nullo e la massa dell'elettrone sia comunque quella
    sperimentale (prescrizione di Foreman, 1997). Elimina le soluzioni spurie
    che compaiono a k grandi con i parametri originali.
    """
    if renormalize and me is not None:
        Ep = (1.0 / me) * Eg * (Eg + Delta) / (Eg + 2 * Delta / 3)
        Ac = 0.0
    else:
        Ac = 1 + 2 * F
    return dict(Eg=Eg, Delta=Delta, Ep=Ep, Ac=Ac,
                g1p=g1 - Ep / (3 * Eg),
                g2p=g2 - Ep / (6 * Eg),
                g3p=g3 - Ep / (6 * Eg))


def remote_terms(mat, renormalize):
    """Contributo delle bande remote di un materiale (Ac, g1', g2', g3') e
    l'Ep 'di riferimento' usato per ricavarlo. Questi termini descrivono bande
    lontane in energia: si assumono indipendenti dalla gap, cosi' quando la gap
    cambia (slider o temperatura) le masse cambiano in modo fisico."""
    p = remote_params(mat["Eg0"], mat["Delta"], mat["Ep"], mat["F"],
                      mat["g1"], mat["g2"], mat["g3"], me=mat["me"],
                      renormalize=renormalize)
    return {k: p[k] for k in ("Ac", "g1p", "g2p", "g3p")}, p["Ep"]


def remote_params_at(mat, Eg, Delta, Ep, renormalize, literature=True):
    """Parametri 8x8+remote per gap/Delta/Ep correnti, con i termini remoti
    del materiale mat. Se si usa la rinormalizzazione, la differenza fra Ep
    rinormalizzato e Ep di letteratura viene mantenuta come offset.

    literature=False: E_P corrente non viene dalla stessa fonte dei termini remoti (pseudopotenziale o
    valori a mano). Lo scarto di Foreman ha senso solo con l'E_P di letteratura, quindi non si applica:
    si usano E_P corrente e Ac = 1 + 2F."""
    _check_gap(Eg)
    if not literature:
        renormalize = False
    terms, Ep_ref = remote_terms(mat, renormalize)
    return dict(Eg=Eg, Delta=Delta, Ep=Ep + (Ep_ref - mat["Ep"]), **terms)


def hybrid_remote_note(source_is_literature, Ep_ref, Ep):
    """Avviso per il passo 4 quando l'8x8 + remote mescola E_P di una fonte con i termini remoti di
    Vurgaftman ricavati con un'altra E_P. None se la fonte e' Vurgaftman."""
    if source_is_literature:
        return None
    return (f"8×8 + remote usa i termini remoti di Vurgaftman (ricavati con E_P = {Ep_ref:.1f} eV) con "
            f"E_P = {Ep:.1f} eV dalla fonte attuale: è un \"cosa succede se\", non un confronto con "
            "l'esperimento (colonna di livello B).")


def hamiltonian(kvec, p):
    """Hamiltoniana 8x8 per un array di vettori k (N,3). Ritorna (N,8,8)."""
    kvec = np.atleast_2d(kvec)
    kx, ky, kz = kvec.T
    k2 = kx**2 + ky**2 + kz**2
    N = len(kvec)
    P = np.sqrt(C0 * p["Ep"])
    L = -(p["g1p"] + 4 * p["g2p"])
    M = -(p["g1p"] - 2 * p["g2p"])
    Nn = -6 * p["g3p"]

    h = np.zeros((N, 4, 4), complex)
    h[:, 0, 0] = p["Eg"] + C0 * p["Ac"] * k2
    for i, ki in enumerate((kx, ky, kz), start=1):
        h[:, 0, i] = P * ki
        h[:, i, 0] = P * ki
    comps = (kx, ky, kz)
    for i in range(3):
        others = sum(comps[j]**2 for j in range(3) if j != i)
        h[:, i + 1, i + 1] = C0 * (L * comps[i]**2 + M * others)
        for j in range(i + 1, 3):
            h[:, i + 1, j + 1] = h[:, j + 1, i + 1] = C0 * Nn * comps[i] * comps[j]

    H = np.zeros((N, 8, 8), complex)
    H[:, :4, :4] = h
    H[:, 4:, 4:] = h
    H += h_so(p["Delta"])[None]
    return H


def bands_8x8(kvec, p):
    """Autovalori ordinati (N,8): [so,so, lh,lh, hh,hh, e,e] vicino a Gamma."""
    return np.linalg.eigvalsh(hamiltonian(kvec, p))


def bands_by_name(E):
    """Dagli 8 autovalori ordinati alle 4 bande (ognuna doppiamente degenere)."""
    return {"so": E[:, 0], "lh": E[:, 2], "hh": E[:, 4], "e": E[:, 6]}


# --------------------------------------------------------------------------
# Modello delle slide (Lecture 05d, p. 41) - isotropo e parabolico
# --------------------------------------------------------------------------
def _check_gap(Eg):
    if Eg <= 0:
        raise ValueError("E_G deve essere > 0: le formule delle slide hanno E_G al denominatore.")


def bands_slide(k, Eg, Delta, Ep):
    """Formule di p. 41 al 2° ordine, nella convenzione degli elettroni: energia libera +hbar^2k^2/2m0 per
    tutte le bande (anche per la valenza), come nella diagonale dell'hamiltoniana 8x8. Cosi' le masse
    coincidono con quelle del Kane 8x8 puro (kane_params) al 2° ordine."""
    _check_gap(Eg)
    k2 = np.asarray(k)**2
    P2 = C0 * Ep  # P^2 = hbar^2 Ep / (2 m0)
    return {
        "e":  Eg + C0 * k2 + (P2 * k2 / 3) * (2 / Eg + 1 / (Eg + Delta)),
        "hh": C0 * k2,
        "lh": C0 * k2 - 2 * P2 * k2 / (3 * Eg),
        "so": -Delta + C0 * k2 - P2 * k2 / (3 * (Eg + Delta)),
    }


# --------------------------------------------------------------------------
# Masse efficaci
# --------------------------------------------------------------------------
KM = 2e-3  # nm^-1, k piccolo per la derivata numerica


def masses_8x8(p, direction):
    """Massa efficace in Gamma lungo 'direction'. Elettroni: m>0 se la banda
    curva verso l'alto. Lacune: m>0 se la banda curva verso il basso (massa
    della lacuna). Un valore negativo = curvatura 'sbagliata'."""
    d = DIRECTIONS[direction]
    E0 = bands_by_name(bands_8x8(np.zeros((1, 3)), p))
    E1 = bands_by_name(bands_8x8((KM * d)[None], p))
    out = {}
    for b in BANDS:
        curv = (E1[b][0] - E0[b][0]) / KM**2   # = C0 / m*
        out[b] = C0 / curv if b == "e" else -C0 / curv
    return out


def masses_slide(Eg, Delta, Ep):
    E = bands_slide(np.array([KM]), Eg, Delta, Ep)
    E0 = bands_slide(np.array([0.0]), Eg, Delta, Ep)
    return {b: (C0 if b == "e" else -C0) * KM**2 / (E[b][0] - E0[b][0])
            for b in BANDS}


def masses_experimental(mat, direction):
    """Masse 'sperimentali' (dai parametri di letteratura): elettrone da me,
    lacune dai parametri di Luttinger lungo la direzione scelta."""
    g1, g2, g3 = mat["g1"], mat["g2"], mat["g3"]
    d = DIRECTIONS[direction]
    ang = d[0]**2 * d[1]**2 + d[1]**2 * d[2]**2 + d[2]**2 * d[0]**2
    root = np.sqrt(4 * g2**2 + 12 * (g3**2 - g2**2) * ang)
    Eg, D, Ep = mat["Eg0"], mat["Delta"], mat["Ep"]
    return {
        "e": mat["me"],
        "hh": 1 / (g1 - root),
        "lh": 1 / (g1 + root),
        "so": 1 / (g1 - Ep * D / (3 * Eg * (Eg + D))),
    }


def me_vs_gap(Eg, Delta, Ep):
    """Massa dell'elettrone dalla formula delle slide, al variare della gap."""
    Eg = np.asarray(Eg)
    return 1 / (1 + Ep / 3 * (2 / Eg + 1 / (Eg + Delta)))


# --------------------------------------------------------------------------
# Superfici a energia costante e densita' degli stati (modello 8x8)
# --------------------------------------------------------------------------
HBAR_EVS = 6.582119569e-16  # hbar in eV s
BAND_INDEX = {"so": 0, "lh": 2, "hh": 4, "e": 6}


def band_edge(band, p):
    return {"e": p["Eg"], "hh": 0.0, "lh": 0.0, "so": -p["Delta"]}[band]


def sphere_grid(n_theta=24, n_phi=48):
    """Griglia (theta, phi) che chiude la sfera (poli e phi=2pi inclusi) con i
    pesi dell'angolo solido (trapezi in theta, colonna phi=2pi a peso zero)."""
    th = np.linspace(0, np.pi, n_theta + 1)
    ph = np.linspace(0, 2 * np.pi, n_phi + 1)
    TH, PH = np.meshgrid(th, ph, indexing="ij")
    dirs = np.stack([np.sin(TH) * np.cos(PH), np.sin(TH) * np.sin(PH), np.cos(TH)], -1)
    wt = np.full(n_theta + 1, th[1] - th[0]); wt[[0, -1]] *= 0.5
    wp = np.full(n_phi + 1, ph[1] - ph[0]); wp[-1] = 0.0
    W = (np.sin(th) * wt)[:, None] * wp[None, :]
    return dirs, W


class RayTable:
    """Energie di una banda lungo molti raggi uscenti da Gamma.
    Si calcola una volta (lenta: ~10^5 diagonalizzazioni) e poi si
    interroga velocemente per qualunque energia."""

    def __init__(self, p, band, kmax, nk=100, n_theta=24, n_phi=48):
        self.dirs, self.W = sphere_grid(n_theta, n_phi)
        self.k = kmax * np.linspace(0, 1, nk)**1.5   # piu' fitta vicino a Gamma
        d = self.dirs.reshape(-1, 3)
        kv = (self.k[None, :, None] * d[:, None, :]).reshape(-1, 3)
        E = np.linalg.eigvalsh(hamiltonian(kv, p))[:, BAND_INDEX[band]]
        E = E.reshape(len(d), nk)
        edge = band_edge(band, p)
        eps = (E - edge) if band == "e" else (edge - E)   # energia dal bordo di banda
        self.eps = np.maximum.accumulate(np.maximum(eps, 0), axis=1)  # monotona lungo il raggio
        self.eps_max = float(self.eps[:, -1].min())       # oltre, la superficie esce dalla sfera k<kmax

    def k_at(self, eps):
        """|k| sulla superficie eps = cost., per ogni raggio (forma della griglia)."""
        # interpolazione in k^2: vicino a Gamma eps e' lineare in k^2
        k2 = self.k**2
        out = np.array([np.interp(eps, row, k2, right=np.nan) for row in self.eps])
        return np.sqrt(out).reshape(self.dirs.shape[:2])

    def dos(self, eps_grid):
        """Numero di stati N(eps) [nm^-3] e DOS g(eps) [eV^-1 nm^-3], spin incluso:
        N = 2/(2pi)^3 * (1/3) * integrale dOmega k^3."""
        N = np.array([2 / (2 * np.pi)**3 / 3 * np.sum(self.W * self.k_at(e)**3)
                      for e in eps_grid])
        return N, np.gradient(N, eps_grid)


def dos_mass(N, eps):
    """Massa efficace di densita' degli stati da N(eps) = (1/3pi^2)(m eps/C0)^{3/2}."""
    return C0 * (3 * np.pi**2 * N)**(2 / 3) / eps


def local_props(E_of_k, k, dk=1e-3):
    """Velocita' di gruppo [m/s], massa di curvatura e di velocita' [m0] da E(k) (funzione
    di |k| lungo una direzione), per derivate numeriche centrate."""
    Ep, E0, Em = E_of_k(k + dk), E_of_k(k), E_of_k(max(k - dk, 0) if k > dk else -dk)
    d1 = (Ep - Em) / (2 * dk)                 # eV nm
    d2 = (Ep - 2 * E0 + Em) / dk**2           # eV nm^2
    v = d1 * 1e-9 / HBAR_EVS
    m = 2 * C0 / d2 if abs(d2) > 1e-12 else np.inf           # massa di curvatura
    mv = 2 * C0 * k / d1 if k > dk and abs(d1) > 1e-12 else m  # massa di velocita' hbar k / v
    return v, m, mv
