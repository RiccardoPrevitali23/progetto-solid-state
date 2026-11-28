"""
phonons.py - Dinamica reticolare armonica per il passo 5 di k·p Explorer.

Idea unica per tutti i modelli: l'energia armonica e' una somma di "molle
generalizzate"
        U = 1/2 sum_t k_t s_t^2 ,    s_t = sum_e c_e . u(a_e, R_e)
dove s_t e' una combinazione lineare degli spostamenti (allungamento di un legame,
variazione di un angolo, ...). Con u(a,R) = e_a exp(i q.(R+tau_a)) / sqrt(M_a)
la matrice dinamica e'
        D(q) = sum_t k_t  w_t(q)^*  w_t(q)^T ,
        w_t(q)_{a,alpha} = sum_{e: a_e = a} c_{e,alpha} exp(i q.(R_e+tau_a)) / sqrt(M_a)
Hermitiana e semidefinita positiva per costruzione; la regola di somma acustica
(omega = 0 in Gamma per i 3 rami acustici) vale se sum_e c_e = 0 per ogni molla.

Modelli:
  - Keating (valence force field) per diamante/zincoblenda, parametri di Martin (1970)
  - molle centrali sui primi due gusci di vicini (qualsiasi cristallo)
  - correzione non analitica (splitting LO-TO) nei cristalli polari cubici biatomici
Inoltre: velocita' di gruppo (Hellmann-Feynman), velocita' del suono, temperatura di
Debye del modello, PHDOS, calore specifico del modello, Debye ed Einstein.
"""

from __future__ import annotations

import math

import numpy as np

import crystal as C

# Costanti CODATA 2018 (e, h, k_B, N_A esatte per definizione del SI)
AMU = 1.66053906660e-27        # kg
HBAR = 1.054571817e-34         # J s
KB = 1.380649e-23              # J/K
QE = 1.602176634e-19           # C
EPS0 = 8.8541878128e-12        # F/m
NA = 6.02214076e23             # 1/mol
R_GAS = NA * KB                # J/(mol K)
MEV = 1e-3 * QE                # J

PHONON_DATA = C.load_json("phonons_literature.json")


def atomic_mass(symbol):
    """Massa atomica standard (IUPAC) in u, dalla tabella di gemmi."""
    import gemmi
    w = gemmi.Element(symbol).weight
    if not w:
        raise ValueError(f"Massa atomica non disponibile per {symbol}.")
    return float(w)


# ---------------------------------------------------------------------------
# Vicini
# ---------------------------------------------------------------------------
def neighbors(prim, rmax):
    """Per ogni atomo a: lista di (b, R_cart, r_vec, dist) con 0 < dist <= rmax,
    dove r_vec = tau_b + R - tau_a."""
    L = prim.lattice
    tau = prim.cart
    B = prim.reciprocal()
    n = [int(math.ceil(rmax * np.linalg.norm(B[i]) / (2 * np.pi))) + 1 for i in range(3)]
    grid = np.array([[i, j, k] for i in range(-n[0], n[0] + 1) for j in range(-n[1], n[1] + 1)
                     for k in range(-n[2], n[2] + 1)], float) @ L
    out = []
    for a in range(len(tau)):
        lst = []
        for b in range(len(tau)):
            r = tau[b] + grid - tau[a]
            d = np.linalg.norm(r, axis=1)
            for idx in np.where((d > 1e-6) & (d <= rmax + 1e-6))[0]:
                lst.append((b, grid[idx], r[idx], d[idx]))
        lst.sort(key=lambda t: t[3])
        out.append(lst)
    return out


def shells(prim, n_shells=2, tol=0.03):
    """Distanze dei primi gusci di vicini (distanze entro il 3% sono lo stesso guscio)."""
    dmin = prim.min_distance()
    nb = neighbors(prim, dmin * (2.2 if n_shells <= 2 else 2.8))
    dist = sorted({round(t[3], 4) for lst in nb for t in lst})
    sh = []
    for d in dist:
        if not sh or d > sh[-1][1] * (1 + tol):
            sh.append([d, d])
        else:
            sh[-1][1] = d
    return [tuple(s) for s in sh[:n_shells]], nb


# ---------------------------------------------------------------------------
# Modello armonico generale
# ---------------------------------------------------------------------------
class HarmonicModel:
    """terms: lista di (k [N/m], [(a, R_cart, c), ...]); masses in u."""

    def __init__(self, prim, terms, masses, name="", level="C", reduced=False, info=None):
        self.prim = prim
        self.N = len(prim.species)
        self.masses = np.asarray(masses, float)
        self.name, self.level, self.reduced = name, level, reduced
        self.info = info or {}
        tau = prim.cart
        tid, a_idx, pos, cv = [], [], [], []
        for t, (_, ents) in enumerate(terms):
            for a, R, c in ents:
                tid.append(t)
                a_idx.append(a)
                pos.append(np.asarray(R, float) + tau[a])
                cv.append(np.asarray(c, float))
        self.k = np.array([t[0] for t in terms], float)
        self._r = np.array(pos)
        nent, n3 = len(tid), 3 * self.N
        isqm = 1 / np.sqrt(self.masses)
        self._cw = np.array(cv) * isqm[np.array(a_idx)][:, None]          # (nent, 3)
        assign = np.zeros((nent * 3, len(terms) * n3))
        for e, (t, a) in enumerate(zip(tid, a_idx)):
            for al in range(3):
                assign[3 * e + al, t * n3 + 3 * a + al] = 1.0
        self._assign = assign
        self.nac = None
        self.qc = 0.25 * min(np.linalg.norm(prim.reciprocal(), axis=1))

    # --- correzione non analitica (LO-TO)
    def set_nac(self, charges):
        """charges: Z*_a / sqrt(eps_inf) per atomo (scalari, somma nulla), o None."""
        if charges is None:
            self.nac = None
            return
        z = np.asarray(charges, float)
        omega = self.prim.volume * 1e-30
        pref = QE**2 / (EPS0 * omega)                           # N/m
        self.nac = pref * np.outer(z, z) / np.sqrt(np.outer(self.masses, self.masses))

    def _nac_block(self, q, qdir):
        nq = len(q)
        n3 = 3 * self.N
        out = np.zeros((nq, n3, n3))
        qn = np.linalg.norm(q, axis=1)
        d = np.where(qn[:, None] > 1e-9, q / np.maximum(qn, 1e-30)[:, None],
                     qdir if qdir is not None else 0.0)
        dn = np.linalg.norm(d, axis=1)
        ok = dn > 1e-9
        d[ok] /= dn[ok][:, None]
        damp = np.exp(-(qn / self.qc)**2) * ok
        qq = np.einsum("qi,qj->qij", d, d) * damp[:, None, None]
        return np.einsum("ab,qij->qaibj", self.nac, qq).reshape(nq, n3, n3) + out

    # --- matrice dinamica [ (N/m) / u ]
    def dynmat(self, qs, qdir=None):
        qs = np.atleast_2d(np.asarray(qs, float))
        nq = len(qs)
        ph = np.exp(1j * qs @ self._r.T)                               # (nq, nent)
        vals = (ph[:, :, None] * self._cw[None]).reshape(nq, -1)
        W = (vals @ self._assign).reshape(nq, len(self.k), 3 * self.N)
        D = np.einsum("qti,t,qtj->qij", W.conj(), self.k, W)
        if self.nac is not None:
            if qdir is not None:
                qdir = np.broadcast_to(np.atleast_2d(qdir), qs.shape).astype(float)
            D = D + self._nac_block(qs, qdir)
        return D

    def solve(self, qs, qdir=None, vectors=False):
        """omega [rad/s] (negativo = frequenza immaginaria, modello instabile)."""
        D = self.dynmat(qs, qdir)
        if vectors:
            lam, V = np.linalg.eigh(D)
        else:
            lam, V = np.linalg.eigvalsh(D), None
        w = np.sign(lam) * np.sqrt(np.abs(lam) / AMU)
        return (w, V) if vectors else w

    # --- velocita' di gruppo
    def group_velocity(self, q, direction=None, h=1e-4):
        """v_g di ogni modo in q [m/s, vettore cartesiano]. In Gamma (o vicino) si usa
        q + 1e-3 * direction. Nei sottospazi degeneri gli autovettori sono scelti
        diagonalizzando la derivata lungo 'direction' (teoria delle perturbazioni degenere)."""
        q = np.asarray(q, float)
        t = np.asarray(direction if direction is not None else [1.0, 0, 0], float)
        t = t / (np.linalg.norm(t) or 1.0)
        if np.linalg.norm(q) < 2e-3:
            q = q + 2e-3 * t
        w, V = self.solve(q[None], t[None], vectors=True)
        w, V = w[0], V[0]
        dD = []
        for j in range(3):
            e = np.zeros(3)
            e[j] = h
            Dp = self.dynmat((q + e)[None], t[None])[0]
            Dm = self.dynmat((q - e)[None], t[None])[0]
            dD.append((Dp - Dm) / (2 * h))
        dDt = sum(t[j] * dD[j] for j in range(3))
        lam = np.sign(w) * w**2 * AMU
        scale = max(abs(lam).max(), 1e-30)
        i = 0
        n = len(w)
        while i < n:                                   # sottospazi degeneri
            j = i + 1
            while j < n and abs(lam[j] - lam[i]) < 1e-7 * scale:
                j += 1
            if j - i > 1:
                P = V[:, i:j]
                _, U = np.linalg.eigh(P.conj().T @ dDt @ P)
                V[:, i:j] = P @ U
            i = j
        v = np.zeros((n, 3))
        for j in range(3):
            dl = np.real(np.einsum("im,ij,jm->m", V.conj(), dD[j], V))     # d lambda / dq  [(N/m)/u * A]
            with np.errstate(divide="ignore", invalid="ignore"):
                v[:, j] = np.where(np.abs(w) > 1e-3, dl / AMU / (2 * w), 0.0) * 1e-10
        return w, v, V

    # --- acustica
    def sound_velocities(self, n_hat, dq=2e-3):
        """Velocita' dei 3 rami acustici lungo n_hat [m/s], ordinate (T1, T2, L) con
        l'indice del ramo longitudinale scelto dalla polarizzazione."""
        n_hat = np.asarray(n_hat, float)
        n_hat = n_hat / np.linalg.norm(n_hat)
        saved, self.nac = self.nac, None
        try:
            w, V = self.solve((dq * n_hat)[None], vectors=True)
        finally:
            self.nac = saved
        w, V = w[0][:3], V[0][:, :3]
        v = w / (dq * 1e10)
        ev = V.reshape(self.N, 3, 3)
        fl = np.sum(np.abs(np.einsum("aim,i->am", ev, n_hat))**2, axis=0)
        iL = int(np.argmax(fl))
        vt = sorted(v[i] for i in range(3) if i != iL)
        return dict(T1=vt[0], T2=vt[1], L=v[iL], all=v)

    def debye_temperature(self, n_dirs=150):
        """Temperatura di Debye di bassa temperatura dalle velocita' del suono mediate
        sulle direzioni: v_m^-3 = <sum_b v_b^-3>/3,  Theta_D = hbar v_m (6 pi^2 n)^(1/3) / k_B."""
        dirs = fibonacci_sphere(n_dirs)
        inv3 = []
        for d in dirs:
            v = self.sound_velocities(d)["all"]
            if np.any(v <= 0):
                return None, None
            inv3.append(np.sum(v**-3.0) / 3)
        vm = float(np.mean(inv3))**(-1 / 3)
        n = self.N / (self.prim.volume * 1e-30)
        return HBAR * vm * (6 * np.pi**2 * n)**(1 / 3) / KB, vm

    # --- integrazione sulla zona di Brillouin
    def mesh_frequencies(self, n=12, progress=None):
        """Frequenze [rad/s] su una griglia di Monkhorst-Pack n x n x n (senza Gamma per n pari)."""
        B = self.prim.reciprocal()
        f = (np.arange(n) + 0.5) / n - 0.5
        frac = np.array(np.meshgrid(f, f, f, indexing="ij")).reshape(3, -1).T
        qs = frac @ B
        out = []
        chunk = 512
        for i in range(0, len(qs), chunk):
            out.append(self.solve(qs[i:i + chunk], qs[i:i + chunk]))
            if progress:
                progress(min(1.0, (i + chunk) / len(qs)))
        return np.vstack(out)


def fibonacci_sphere(n):
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    th = np.pi * (1 + 5**0.5) * i
    return np.stack([np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)], axis=1)


# ---------------------------------------------------------------------------
# Costruttori dei modelli
# ---------------------------------------------------------------------------
def keating_model(prim, alpha, beta, name="Keating", level="A", info=None):
    """Valence force field di Keating (1966) con la convenzione di Martin (1970):
    U = 3/16 sum_i sum_j alpha/d^2 (r_ij^2-d^2)^2 + 3/8 sum_i sum_{j<k} beta/d^2 (r_ij.r_ik + d^2/3)^2
    (j, k primi vicini di i). E' la normalizzazione per cui C11 = (alpha+3beta)/a, C12 = (alpha-beta)/a,
    C44 = 4 alpha beta / [a (alpha+beta)] (verificato in test_phonons.py dalle velocita' del suono).
    Linearizzando, ogni coppia ordinata (i,j) e' una molla k = 3 alpha/2 sull'allungamento
    r^.(u_j-u_i) e ogni angolo e' una molla k = 3 beta/4 su s = [r_ik.(u_j-u_i) + r_ij.(u_k-u_i)]/d."""
    dmin = prim.min_distance()
    nb = neighbors(prim, dmin * 1.1)
    terms = []
    zero = np.zeros(3)
    for i, lst in enumerate(nb):
        if len(lst) != 4:
            raise ValueError("Il modello di Keating richiede 4 primi vicini tetraedrici per atomo.")
        for (j, R, r, d) in lst:
            rh = r / d
            terms.append((1.5 * alpha, [(i, zero, -rh), (j, R, rh)]))
        for x in range(4):
            for y in range(x + 1, 4):
                (j, Rj, r1, d1), (k, Rk, r2, d2) = lst[x], lst[y]
                d = 0.5 * (d1 + d2)
                terms.append((3 * beta / 4, [(i, zero, -(r1 + r2) / d), (j, Rj, r2 / d), (k, Rk, r1 / d)]))
    masses = [atomic_mass(s) for s in prim.species]
    return HarmonicModel(prim, terms, masses, name=name, level=level, info=info)


def spring_model_n(prim, ks, name="Molle centrali", level="C", reduced=False, info=None):
    """Molle centrali fra tutte le coppie dei primi len(ks) gusci di vicini: ks[s] [N/m] per il guscio s.
    Molle nulle non vengono aggiunte."""
    sh, nb = shells(prim, len(ks))
    terms = []
    zero = np.zeros(3)
    for a, lst in enumerate(nb):
        for (b, R, r, d) in lst:
            for s, (lo, hi) in enumerate(sh):
                if lo - 1e-4 <= d <= hi + 1e-4 and ks[s]:
                    e = r / d
                    terms.append((0.5 * ks[s], [(a, zero, -e), (b, R, e)]))    # ogni coppia appare due volte
    masses = [atomic_mass(s) for s in prim.species]
    m = HarmonicModel(prim, terms, masses, name=name, level=level, reduced=reduced, info=info)
    m.shells = sh
    return m


def spring_model(prim, k1, k2, **kw):
    return spring_model_n(prim, [k1, k2], **kw)


def nac_charges_from_splitting(prim, nu_TO, nu_LO):
    """Z*/sqrt(eps_inf) dal salto sperimentale LO-TO di un cristallo biatomico cubico:
    w_LO^2 - w_TO^2 = (Z*^2/eps_inf) e^2 / (eps0 Omega mu)."""
    if len(prim.species) != 2:
        raise ValueError("Lo splitting LO-TO da due frequenze vale per due atomi nella cella.")
    m = [atomic_mass(s) * AMU for s in prim.species]
    mu = m[0] * m[1] / (m[0] + m[1])
    dw2 = (2 * np.pi * 1e12)**2 * (nu_LO**2 - nu_TO**2)
    if dw2 <= 0:
        raise ValueError("Serve ν_LO > ν_TO.")
    z = math.sqrt(dw2 * EPS0 * prim.volume * 1e-30 * mu / QE**2)
    return [z, -z]


# ---------------------------------------------------------------------------
# Bande lungo il percorso, identificazione dei rami
# ---------------------------------------------------------------------------
def path_directions(ks, xs):
    """Direzione di avanzamento lungo il percorso in ogni punto (per i punti doppi
    all'inizio/fine di un tratto si usa la direzione del proprio tratto)."""
    n = len(ks)
    d = np.zeros_like(ks)
    for i in range(n):
        last = i == n - 1 or abs(xs[i + 1] - xs[i]) < 1e-12
        v = ks[i] - ks[i - 1] if last and i > 0 else ks[min(i + 1, n - 1)] - ks[i]
        nv = np.linalg.norm(v)
        d[i] = v / nv if nv > 0 else (d[i - 1] if i else [1, 0, 0])
    return d


def track_branches(W, V, ks):
    """Riordina i modi per continuita' degli autovettori (sovrapposizione massima, scelta
    golosa); dove il percorso salta (es. "X|K") riparte dall'ordine per energia."""
    n, m = W.shape
    perm = np.zeros((n, m), int)
    perm[0] = np.arange(m)
    step = np.median(np.linalg.norm(np.diff(ks, axis=0), axis=1)) if n > 1 else 0
    for i in range(1, n):
        if np.linalg.norm(ks[i] - ks[i - 1]) > 5 * step + 1e-9:
            perm[i] = np.arange(m)
            continue
        prev = V[i - 1][:, perm[i - 1]]
        O = np.abs(prev.conj().T @ V[i])**2                  # (ramo, modo nuovo)
        p = -np.ones(m, int)
        for _ in range(m):
            r, c = np.unravel_index(np.argmax(O), O.shape)
            p[r] = c
            O[r, :] = -1
            O[:, c] = -1
        perm[i] = p
    return np.take_along_axis(W, perm, axis=1), perm


def longitudinal_fraction(V, qdir, N):
    """Frazione longitudinale di ogni modo: sum_a |q^.e_a|^2 (autovettori normalizzati)."""
    ev = V.reshape(N, 3, -1)
    return np.sum(np.abs(np.einsum("aim,i->am", ev, qdir))**2, axis=0)


def phonon_path(model, ks, xs, progress=None):
    dirs = path_directions(ks, xs)
    W = np.empty((len(ks), 3 * model.N))
    V = np.empty((len(ks), 3 * model.N, 3 * model.N), complex)
    chunk = 64
    for i in range(0, len(ks), chunk):
        w, v = model.solve(ks[i:i + chunk], dirs[i:i + chunk], vectors=True)
        W[i:i + chunk], V[i:i + chunk] = w, v
        if progress:
            progress(min(1.0, (i + chunk) / len(ks)))
    V[0], weight = align_translations(W[0], V[0], model.masses)
    Wt, perm = track_branches(W, V, ks)
    # i 3 rami acustici: nel primo punto, i modi piu' vicini a una traslazione rigida (e_a ∝ sqrt(M_a));
    # se il percorso non parte da Gamma il criterio resta sensato (e' il limite q -> 0 dei rami acustici)
    acoustic = np.zeros(3 * model.N, bool)
    acoustic[np.argsort(-weight)[:3]] = True
    return dict(W=W, V=V, Wt=Wt, perm=perm, dirs=dirs, acoustic=acoustic)


def translation_basis(masses):
    """Le 3 traslazioni rigide in coordinate pesate con la massa, normalizzate: e_a ∝ sqrt(M_a)."""
    N = len(masses)
    T = np.zeros((3 * N, 3))
    for a, M in enumerate(masses):
        for al in range(3):
            T[3 * a + al, al] = math.sqrt(M)
    return T / np.linalg.norm(T, axis=0)


def align_translations(w, V, masses):
    """Dentro ogni gruppo di modi degeneri ruota gli autovettori in modo che le traslazioni
    rigide cadano su pochi modi; ritorna (V ruotata, peso di traslazione di ogni modo)."""
    T = translation_basis(masses)
    V = V.copy()
    scale = max(np.abs(w).max(), 1.0)
    n = len(w)
    i = 0
    while i < n:
        j = i + 1
        while j < n and abs(w[j] - w[i]) < 1e-6 * scale:
            j += 1
        if j - i > 1:
            P = V[:, i:j]
            U, _, _ = np.linalg.svd(P.conj().T @ T)
            V[:, i:j] = P @ U
        i = j
    weight = np.sum(np.abs(T.T @ V)**2, axis=0)
    return V, weight


def mode_labels(model, V, qdir, w):
    """Etichette LA/TA/LO/TO in un punto (energia crescente)."""
    fl = longitudinal_fraction(V, qdir, model.N)
    n = len(w)
    lab = []
    ac = list(np.argsort(np.abs(w))[:3])
    iL = max(ac, key=lambda i: fl[i])
    for i in range(n):
        if i in ac:
            lab.append("LA" if i == iL else "TA")
        else:
            lab.append(("LO" if fl[i] > 0.5 else "TO") if model.N == 2 else ("ottico L" if fl[i] > 0.5 else "ottico T"))
    return lab, fl


def reduce_to_bz(q, prim):
    """Porta q (cartesiano, 1/A) nella prima zona di Brillouin (immagine di norma minima)."""
    B = prim.reciprocal()
    f = q @ np.linalg.inv(B)
    f = f - np.round(f)
    best = None
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            for k in (-1, 0, 1):
                v = (f + [i, j, k]) @ B
                if best is None or np.linalg.norm(v) < np.linalg.norm(best):
                    best = v
    return best


# ---------------------------------------------------------------------------
# Densita' degli stati e termodinamica
# ---------------------------------------------------------------------------
def phdos(W_mesh, n_bins=300, sigma_frac=0.012):
    """PHDOS per atomo (3 stati per atomo in totale) in funzione di nu [THz]."""
    nu = W_mesh.ravel() / (2 * np.pi * 1e12)
    nu = nu[nu > 0]
    top = nu.max() * 1.08 if len(nu) else 1.0
    grid = np.linspace(0, top, n_bins)
    sig = sigma_frac * top
    g = np.zeros_like(grid)
    for c in np.array_split(nu, max(1, len(nu) // 4000)):
        g += np.exp(-0.5 * ((grid[:, None] - c[None]) / sig)**2).sum(axis=1)
    g /= sig * math.sqrt(2 * np.pi)
    area = float(np.sum(0.5 * (g[1:] + g[:-1]) * np.diff(grid)))
    g *= 3 / (area or 1.0)
    return grid, g


def _bose_cv(x):
    """x^2 e^x/(e^x-1)^2 scritta in modo stabile."""
    x = np.asarray(x, float)
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        em = np.exp(-x)
        out = x**2 * em / (-np.expm1(-x))**2
    return np.where(x > 1e-8, out, 1.0)


def cv_einstein(T, theta):
    """C_V / (3 N k_B) del modello di Einstein."""
    T = np.maximum(np.asarray(T, float), 1e-9)
    return _bose_cv(theta / T)


_GL_X, _GL_W = np.polynomial.legendre.leggauss(400)


def cv_debye(T, theta):
    """C_V / (3 N k_B) del modello di Debye: 3 (T/Θ)^3 ∫_0^{Θ/T} x^4 e^x/(e^x-1)^2 dx."""
    T = np.atleast_1d(np.maximum(np.asarray(T, float), 1e-9))
    xD = theta / T
    xm = np.minimum(xD, 60.0)                     # oltre x = 60 l'integrando e' trascurabile
    x = 0.5 * xm[:, None] * (_GL_X[None] + 1)
    I = 0.5 * xm * np.sum(_GL_W[None] * x**2 * _bose_cv(x), axis=1)
    out = 3 * I / xD**3
    return out if out.size > 1 else float(out[0])


def cv_debye_einstein(T, theta_D, theta_E, N):
    """Debye per i 3 rami acustici (sfera con il volume della zona di Brillouin, Θ_ac = Θ_D N^(-1/3))
    + Einstein per i 3N-3 rami ottici. Stesso limite T^3 del Debye completo."""
    return cv_debye(T, theta_D * N**(-1 / 3)) / N + (N - 1) / N * cv_einstein(T, theta_E)


def cv_model(T, W_mesh):
    """C_V / (3 N k_B) del modello armonico, sommando sui modi della griglia."""
    w = W_mesh.ravel()
    w = w[w > 0]
    T = np.atleast_1d(np.asarray(T, float))
    out = np.array([np.mean(_bose_cv(HBAR * w / (KB * max(t, 1e-9)))) for t in T])
    return out


def theta_einstein_from(W_mesh, optical_only=False, N=1):
    """Θ_E che riproduce il primo termine dello sviluppo di alta T: Θ_E = ħ sqrt(<ω²>)/k_B."""
    w = np.sort(W_mesh, axis=1)
    if optical_only and N > 1:
        w = w[:, 3:]
    w = w[w > 0]
    return HBAR * math.sqrt(np.mean(w**2)) / KB if len(w) else None


def occupation(E_J, T):
    """Numero di occupazione di Bose-Einstein."""
    if T <= 0:
        return 0.0
    x = E_J / (KB * T)
    return 1 / math.expm1(x) if x < 700 else 0.0
