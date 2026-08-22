#!/usr/bin/env python3
"""
Computes the isotropic Eshelby analytical stress profile for a spherical
precipitate with a dilatational eigenstrain, directly from a solver
input_params.txt file - so it works for any run, not just a hand-written
case, using exactly the elastic constants the solver was given.

Isotropic moduli (K, G) for each phase are the Voigt-Reuss-Hill average of
its cubic constants (C11, C12, C44): exact if the material is truly
isotropic (Zener ratio 1, as in this repo's Ni/Al example), and the
standard approximation otherwise.

Usage:
    python3 analytical_eshelby.py <input_params.txt> <out_ana_stress.txt>

Writes columns -i  i  Sigma11  Sigma22 (tangential, radial), matching the
grid indexing plot_stress.py expects.
"""
import sys


def read_input_params(path):
    """Parse the fixed-order 'label value...' file src/read_input.c reads."""
    with open(path) as f:
        tok = iter(f.read().split())

    def skip_take(n=1):
        next(tok)  # label
        vals = [next(tok) for _ in range(n)]
        return vals[0] if n == 1 else vals

    p = {}
    p['nx'] = int(skip_take())
    p['ny'] = int(skip_take())
    p['nz'] = int(skip_take())
    p['dx'] = float(skip_take())
    p['dy'] = float(skip_take())
    p['dz'] = float(skip_take())
    p['ppt_size'] = float(skip_take())
    next(tok); p['C11m'] = float(next(tok)); next(tok); p['C12m'] = float(next(tok)); next(tok); p['C44m'] = float(next(tok))
    next(tok); p['C11p'] = float(next(tok)); next(tok); p['C12p'] = float(next(tok)); next(tok); p['C44p'] = float(next(tok))
    p['epszero'] = float(skip_take())
    return p


def voigt_reuss_hill(C11, C12, C44):
    K = (C11 + 2 * C12) / 3.0
    Gv = (C11 - C12 + 3 * C44) / 5.0
    Gr = 5.0 / (4.0 / (C11 - C12) + 3.0 / C44)
    G = 0.5 * (Gv + Gr)
    return K, G


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        sys.exit(1)

    p = read_input_params(sys.argv[1])
    out_path = sys.argv[2]

    K_m, G_m = voigt_reuss_hill(p['C11m'], p['C12m'], p['C44m'])
    K_p, G_p = voigt_reuss_hill(p['C11p'], p['C12p'], p['C44p'])

    R0 = p['ppt_size']
    et = p['epszero']
    NL1 = p['dy']
    MN = p['ny'] // 2

    A = (-12.0 * G_m * K_p * et) / (3.0 * K_p + 4.0 * G_m)

    with open(out_path, 'w') as f:
        for i in range(MN):
            x = i * NL1
            if x <= R0:
                s11 = A
                s22 = A
            else:
                s11 = (-A / 2.0) * (R0 / x) ** 3
                s22 = (-12.0 * G_m * K_p * et * R0 ** 3) / ((3.0 * K_p + 4.0 * G_m) * x ** 3)
            f.write(f"{-i}\t{i}\t{s11:.6e}\t{s22:.6e}\n")

    print(f"wrote {out_path}  (K_m={K_m:.4e} G_m={G_m:.4e} K_p={K_p:.4e} G_p={G_p:.4e} A={A:.4e} Pa)")


if __name__ == '__main__':
    main()
