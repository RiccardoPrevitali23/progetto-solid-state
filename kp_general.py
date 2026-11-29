"""
kp_general.py - Metodo k.p in un punto k0 qualsiasi, costruito dalle autofunzioni
del pseudopotenziale (slide 05d pp. 33-40, generalizzate).

Con psi_nk0 = sum_G c_nG e^{i(k0+G).r}, gli elementi di matrice dell'impulso sono
    p_nm(k0) = sum_G c*_nG c_mG hbar (k0 + G)                                 [slide p. 36]
e in k = k0 + q l'hamiltoniana per le u_nk0 e'
    H(q) = E_n(k0) delta_nm + (hbar/m0) q . p_nm + hbar^2 q^2/2m0 delta_nm   [slide p. 37, 40]

Banda non degenere, 2° ordine (slide p. 48):
    (m0/m*)_ij = delta_ij + (2/m0) sum_{m != n} Re(p^i_nm p^j_mn) / (E_n - E_m)

Bande degeneri (es. cima della valenza): partizione di Lowdin su un blocco A di
bande scelto dall'utente; le altre bande entrano al 2° ordine:
    H^A_nn'(q) = [E_n + C q^2] delta_nn' + 2C q.p_nn'
                 + sum_{m not in A} (2C)^2 (q.p_nm)(q.p_mn') / ( (E_n+E_n')/2 - E_m )
Con A = {s, p_x, p_y, p_z} in Gamma per diamante/zincoblenda si ritrova il Kane
(senza spin-orbita, perche' il pseudopotenziale non lo include).

Unita': p e' dato come p/hbar in 1/A; C = hbar^2/2m0 in eV A^2; energie in eV.
"""

from __future__ import annotations

import numpy as np

import epm
from epm import C0A


def momentum_matrix(model, k0):
    """Autovalori (tutti) e p/hbar fra tutte le coppie di autostati in k0.
    Ritorna E (n,), P (3, n, n) in 1/A."""
    E, Cv = model.full(k0)
    kg = k0 + model.G                                  # (nG, 3)
    P = np.einsum("gn,gi,gm->inm", Cv.conj(), kg, Cv)  # sum_G c*_nG (k0+G)_i c_mG
    return E, P


def degenerate_set(E, n, tol=1e-4):
    return [m for m in range(len(E)) if abs(E[m] - E[n]) < tol]


def inverse_mass_tensor(E, P, n, tol=1e-4):
    """(m0/m*)_ij al 2° ordine per la banda n (non degenere). Somma su TUTTE le
    altre bande del modello a onde piane."""
    deg = degenerate_set(E, n, tol)
    if len(deg) > 1:
        raise ValueError(f"La banda {n} e' degenere ({len(deg)} stati): serve la partizione di Lowdin.")
    dE = E[n] - E
    dE[n] = np.inf
    w = 1.0 / dE                                        # (n_all,)
    T = np.einsum("im,jm,m->ij", P[:, n, :], P[:, :, n], w).real
    return np.eye(3) + 4 * C0A * T


def effective_masses(E, P, n):
    """Masse principali (autovalori del tensore di massa) e direzioni."""
    inv = inverse_mass_tensor(E, P, n)
    w, v = np.linalg.eigh(inv)
    return 1.0 / w, v, inv


def lowdin(E, P, block, qs, remote=True):
    """Energie del blocco A in k0 + q per ogni q in qs (nq, 3), con le bande fuori dal
    blocco trattate al 2° ordine (remote=False: solo il blocco, come il Kane 'puro').
    Ritorna (nq, len(block))."""
    A = list(block)
    rest = np.array([m for m in range(len(E)) if m not in A])
    EA = E[A]
    PAA = P[:, A][:, :, A]                              # (3, nA, nA)
    PAR = P[:, A][:, :, rest]                           # (3, nA, nR)
    ER = E[rest]
    out = np.empty((len(qs), len(A)))
    for i, q in enumerate(qs):
        qp_AA = np.einsum("i,inm->nm", q, PAA)
        qp_AR = np.einsum("i,inm->nm", q, PAR)
        Ebar = 0.5 * (EA[:, None] + EA[None, :])        # (nA, nA)
        # sum_m (q.p_nm)(q.p_mn') / (Ebar_nn' - E_m)
        denom = Ebar[:, :, None] - ER[None, None, :]
        if remote and np.min(np.abs(denom)) < 1e-4:
            raise ValueError("Una banda fuori dal gruppo è quasi degenere con il gruppo in k0 (|E_n − E_m| < 0.1 meV): "
                             "la partizione di Löwdin non vale. Includi quella banda nel gruppo.")
        second = np.einsum("nm,km,nkm->nk", qp_AR, qp_AR.conj(), 1.0 / denom)
        H = np.diag(EA + C0A * (q @ q)) + 2 * C0A * qp_AA + (2 * C0A)**2 * second * remote
        H = 0.5 * (H + H.conj().T)
        out[i] = np.linalg.eigvalsh(H)
    return out


def second_order_bands(E, P, n, qs):
    """Banda n non degenere al 2° ordine: E_n + C q.(m0/m*).q (parabola con il tensore)."""
    inv = inverse_mass_tensor(E, P, n)
    return E[n] + C0A * np.einsum("qi,ij,qj->q", qs, inv, qs)


def compare_along(model, k0, direction, qmax, block=None, band=None, nq=41, threshold=0.010):
    """Confronto k.p vs bande complete lungo k0 + t*direction, t in [-qmax, qmax].
    Ritorna q (lineare), bande esatte, bande k.p e il primo |q| dove l'errore supera
    'threshold' eV (10 meV di default)."""
    d = np.asarray(direction, float)
    d = d / np.linalg.norm(d)
    t = np.linspace(-qmax, qmax, nq)
    qs = t[:, None] * d[None, :]
    E, P = momentum_matrix(model, k0)
    if block is not None:
        kp = lowdin(E, P, block, qs)
        idx = list(block)
    else:
        kp = second_order_bands(E, P, band, qs)[:, None]
        idx = [band]
    exact = np.array([np.linalg.eigvalsh(model.hamiltonian(k0 + q))[min(idx):max(idx) + 1] for q in qs])
    exact = exact[:, [i - min(idx) for i in idx]]
    err = np.max(np.abs(kp - exact), axis=1)
    bad = np.abs(t)[err > threshold]
    q_break = float(bad.min()) if len(bad) else None
    return dict(t=t, exact=exact, kp=kp, err=err, q_break=q_break, E0=E, P=P)


def gamma_kane_params(model, n_valence_bands):
    """E_G ed E_P dal pseudopotenziale in Gamma (diamante/zincoblenda):
    E_P = 2|<S|p_x|X>|^2/m0 = 4C sum_v |p^x_cv|^2 sulla tripletta di valenza.
    S = stato di conduzione non degenere piu' basso (Gamma_1 o Gamma_2')."""
    E, P = momentum_matrix(model, np.zeros(3))
    v_top = n_valence_bands - 1
    trip = degenerate_set(E, v_top, 1e-3)
    if len(trip) != 3:
        raise ValueError("In Gamma la cima della valenza non e' una tripletta p: struttura non adatta al Kane.")
    # Stato s: il primo stato NON degenere sopra la tripletta che si accoppia con essa (p_x != 0).
    # Si scorre gruppo per gruppo (ogni gruppo degenere si salta per intero).
    def coupling(c):
        return 4 * C0A * sum(abs(P[0, c, v])**2 for v in trip)

    c = max(trip) + 1
    while c < len(E):
        g = degenerate_set(E, c, 1e-3)
        if len(g) == 1 and coupling(c) > 1e-3:
            break
        c = max(g) + 1
    else:
        c = None
    # gap invertita (alfa-Sn, HgTe): lo stato s accoppiato sta SOTTO la tripletta p
    below = [i for i in range(min(trip) - 1, -1, -1)
             if len(degenerate_set(E, i, 1e-3)) == 1 and coupling(i) > 1e-3]
    if below and (c is None or E[min(trip)] - E[below[0]] < E[c] - E[max(trip)]):
        raise ValueError(f"Gap invertita: lo stato s accoppiato alla tripletta p sta {E[max(trip)] - E[below[0]]:.2f} eV "
                         "SOTTO la cima della valenza (come nell'α-Sn, un semimetallo). Il modello di Kane delle "
                         "slide assume E_G > 0, quindi qui E_G ed E_P non hanno il significato del passo 4.")
    if c is None:
        raise ValueError("Nessuno stato s non degenere accoppiato alla tripletta p in conduzione.")
    Ep = coupling(c)
    return dict(Eg=E[c] - E[v_top], Ep=Ep, s_index=c, p_indices=trip,
                s_is_lowest=(c == n_valence_bands), E=E)


_ETYPE_IT = {"insulator": "un isolante", "semiconductor": "un semiconduttore"}


def model_reliability_note(level, name, electronic_type=None, gap=None, where=""):
    """Avviso per il passo 3 quando le autofunzioni vengono da un modello non di livello A.

    level: livello del potenziale (A/B/C); gap: gap del modello in eV (None se non nota);
    where: dove e' stata misurata la gap (es. "lungo il percorso del passo 2").
    Restituisce None per il livello A."""
    if level == "A":
        return None
    if level == "B":
        text = (f"Livello B ({name}): modello approssimato, non fittato su questo materiale. Masse efficaci, "
                "validità del k·p e parametri di Kane di questo passo sono solo qualitativi e didattici: "
                "mostrano come funziona il metodo delle slide 05d, non sono valori da confrontare con "
                "l'esperimento.")
    else:
        text = (f"Livello C ({name}): modello didattico, non un pseudopotenziale del materiale. I numeri di "
                "questo passo illustrano il metodo delle slide 05d ma non descrivono il materiale.")
    kind = _ETYPE_IT.get(electronic_type)
    if kind and gap is not None and gap <= 0.02:
        text += (f" In questo modello valenza e conduzione non sono separate da una gap{(' ' + where) if where else ''}"
                 f" (E_c − E_v = {gap:+.3f} eV), anche se il materiale reale è {kind}: è un limite del modello, "
                 "non del metodo k·p.")
    return text


METAL_PRESET_REASON = ("Il modello delle bande è metallico ({why}): non c'è una cima della valenza separata dal "
                       "fondo della conduzione, quindi i gruppi «cima della valenza» e «valenza + conduzione» del "
                       "Kane non hanno senso. Usa «Scelgo io le bande».")


def preset_availability(status):
    """Scelte rapide del passo 3 (gruppi di bande per Löwdin) in base allo stato dei bordi di banda
    (epm.edge_status). Ritorna {preset: (abilitato, motivo)}."""
    out = {"top_v": (True, ""), "vc": (True, ""), "custom": (True, "")}
    if epm.is_metallic(status) or status == "unknown":
        why = epm.EDGE_REASON[status]
        for k in ("top_v", "vc"):
            out[k] = (False, METAL_PRESET_REASON.format(why=why))
    return out


def band_kind(j, n_electrons):
    """Etichetta di una banda (indice da 0): valenza/conduzione con un numero pari di elettroni,
    piena/semipiena/vuota con un numero dispari (metallo), vuota se la valenza non e' nota."""
    if not n_electrons:
        return ""
    h = n_electrons // 2
    if n_electrons % 2:
        return "piena" if j < h else ("semipiena" if j == h else "vuota")
    return "valenza" if j < h else "conduzione"
