"""Controlli di coerenza della fisica.  Avvio:  python test_kp.py"""
import numpy as np
import kp_core as K


def close(a, b, tol=1e-3):
    assert abs(a - b) < tol * max(1, abs(b)), (a, b)


# 1) Spin-orbita: J=3/2 (4 stati) in 0, J=1/2 (2 stati) in -Delta
w = np.sort(np.linalg.eigvalsh(K.h_so(0.34)))
assert np.allclose(w, [-0.34, -0.34, 0, 0, 0, 0, 0, 0], atol=1e-12)

for name, m in K.MATERIALS.items():
    Eg, D, Ep = m["Eg0"], m["Delta"], m["Ep"]

    # 2) Kane 8x8 esatto = formule delle slide al 2° ordine. Convenzione degli elettroni: energia
    #    libera +hbar^2k^2/2m0 per tutte le bande, quindi la heavy hole ha massa -1 in entrambi.
    mk = K.masses_8x8(K.kane_params(Eg, D, Ep), "[100]")
    close(1 / mk["e"], 1 + Ep / 3 * (2 / Eg + 1 / (Eg + D)))
    close(1 / mk["lh"], 2 * Ep / (3 * Eg) - 1)
    close(1 / mk["so"], Ep / (3 * (Eg + D)) - 1)
    close(mk["hh"], -1.0)
    ms = K.masses_slide(Eg, D, Ep)
    for b in K.BANDS:
        close(ms[b], mk[b])

    # 3) 8x8 + bande remote riproduce le masse sperimentali in tutte le direzioni
    for rn in (False, True):
        p = K.remote_params_at(m, Eg, D, Ep, rn)
        for d in K.DIRECTIONS:
            mr, me = K.masses_8x8(p, d), K.masses_experimental(m, d)
            for b in ("e", "hh", "lh"):
                close(mr[b], me[b])
    print(f"{name}: ok")

print("Tutti i test superati.")
