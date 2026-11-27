#!/usr/bin/env python3
"""Generate coefficients.json of the bicrystal test for any number of grains.

coefficients.json holds the thermodynamics of the test as sympy expressions.
All of those expressions depend on how many order parameters there are. The multi-well
and cross terms of the free energy are sums over the order parameters, and the switching
functions divide by the sum of their squares.

The order parameters follow the block order of the "OrderParameters" problem of main.cpp,

    eta1 .. etaN      one per grain,
    eta(N+1)          the single order parameter of the bubble phase,

and the switching functions are

    h_m = (eta1^2 + ... + etaN^2) / (sum_i eta_i^2 + eps),
    h_b = eta(N+1)^2 / (sum_i eta_i^2 + eps).

The seven classes are:

    FgFreeEnergy      Eq. 1 of the CMS paper without the gradient term, fully implicit
    FgFreeEnergySI    the same with the products of distinct order parameters split
                      semi-implicitly. The explicit variables en1 .. en(N+1) hold eta^n, and
                      gamma eta_i^2 eta_j^2 becomes
                      gamma (eta_i^2 en_j^2 + eta_j^2 en_i^2 - en_i^2 en_j^2).
                      The interpolation is expanded around eta^n, so the derivative with respect
                      to each block reduces to the fully implicit one at eta^{n+1} = eta^n.
    FgGradEnergy      (kappa / 2) sum_i |grad eta_i|^2
    FgSusceptibility  chi = h_m / (Va^2 k^m) + h_b / (Va^2 k^b)
    FgDensityVac      rho_v = chi mu + (h_m c_v^{m,eq} + h_b c_v^{b,eq}) / Va
    FgDensityGas      rho_g, idem
    FgMatrixFraction  h_m

The model parameters default to the non-dimensionalised values of Table 1 of L.K. Aagesen et al.,
Comput. Mater. Sci. 161 (2019) 35-45. The Kim cases override the interface width (via m and kappa),
the matrix curvatures, and the matrix equilibrium concentrations. The vacancy and gas curvatures
must agree within each phase because one FgSusceptibility class covers both species.

Usage: generate_coefficients.py [-ng N] [-o coefficients.json] [--<parameter> value ...]

The number of grains must match the case's order-parameter blocks.
"""

import argparse
import json
import sys

# Non-dimensionalised model parameters, Table 1 of the reference. They stay strings so that
# json.dumps writes them to the file exactly as typed.
DEFAULT_PARAMETERS = [
    # name, default, help
    ("mbar", "0.0046875", "well height m of the multi-well potential"),
    ("gmm", "1.5", "gamma between two grains (symmetric interface)"),
    ("gmb", "0.922", "gamma between a grain and the bubble phase (sets the dihedral angle)"),
    ("kappa", "0.52734375", "gradient energy coefficient kappa (the class carries kappa / 2)"),
    ("Va", "0.0409", "atomic volume, nm3"),
    ("kvm", "7.515625", "curvature of the vacancy free energy in the matrix"),
    ("kgm", "7.515625", "curvature of the gas free energy in the matrix"),
    ("kvb", "1.40625", "curvature of the vacancy free energy in the bubble"),
    ("kgb", "1.40625", "curvature of the gas free energy in the bubble"),
    ("cvmeq", "2.515095825857946e-13", "equilibrium vacancy concentration in the matrix"),
    ("cgmeq", "2.515095825857946e-13", "equilibrium gas concentration in the matrix"),
    ("cvbeq", "0.546", "equilibrium vacancy concentration in the bubble"),
    ("cgbeq", "0.454", "equilibrium gas concentration in the bubble"),
    ("eps", "1.0e-12", "regularisation of the denominator of the switching functions to avoid zero division"),
]

output_file = "FissionGasCoefficients"


def sq(v):
    return f"{v}*{v}"


def constants(names, values):
    return ",".join(f"({n}:{values[n]})" for n in names)


def omega(kv, kg, cveq, cgeq):
    """Grand potential density of one phase, -1/2 mu^2 / (Va^2 k) - mu c^eq / Va per species."""
    return (f"-0.5*muv*muv/(Va*Va*{kv}) - muv*{cveq}/Va"
            f" - 0.5*mug*mug/(Va*Va*{kg}) - mug*{cgeq}/Va")


def build(nb_grains, prm):
    if nb_grains < 1:
        raise ValueError("at least one grain is needed")
    if prm["kvm"] != prm["kgm"] or prm["kvb"] != prm["kgb"]:
        raise ValueError("kvm must equal kgm and kvb must equal kgb: one FgSusceptibility class "
                         "serves both species")

    nb_ops = nb_grains + 1
    N, B = nb_grains, nb_ops
    # The bubble order parameter is eta[B]; inside Sum(...) terms a literal index eta[B] is
    # fine (the Sum machinery turns eta[k] into etak after expansion).
    bubble = f"eta[{B}]"
    en_bubble = f"en[{B}]"

    # Compact Sum(...) expressions (expanded by sympy at generation time), so that the json does
    # not grow with the number of grains, cf. tests/Studies/multigrains. s2(a, n) is
    # Sum(a[i]^2, (i, 1, n)).
    def s2(a, n):
        return f"Sum({a}[i]*{a}[i], (i, 1, {n}))"

    def s4(a, n):
        return f"Sum({a}[i]*{a}[i]*{a}[i]*{a}[i], (i, 1, {n}))"

    def ss(a, b, n):
        return f"Sum(({a}[i]*{a}[i])*({b}[j]*{b}[j]), (i, 1, {n}), (j, 1, {n}))"

    # Multi-well term, sum_i (eta_i^4 / 4 - eta_i^2 / 2) over all order parameters. The 0.25 added
    # below lifts the minima to zero.
    wells = f"Sum(eta[i]*eta[i]*eta[i]*eta[i]/4.0 - eta[i]*eta[i]/2.0, (i, 1, {B}))"
    # Cross terms, gamma_ij eta_i^2 eta_j^2 over unordered pairs. Eq. 1 writes gamma/2 over
    # ordered pairs, which is the same sum: sum_{i<j} = (sum_{i,j} - sum_i eta_i^4) / 2.
    cross_mm = (f"0.5*gmm*( {ss('eta', 'eta', N)} - {s4('eta', N)} )" if nb_grains > 1 else "")
    cross_mb = f"gmb*{bubble}*{bubble}*{s2('eta', N)}"
    cross = " + ".join(p for p in (cross_mm, cross_mb) if p)

    den = f"({s2('eta', B)}+eps)"
    h_m = f"({s2('eta', N)})/{den}"
    h_b = f"({bubble}*{bubble})/{den}"
    omega_m = omega("kvm", "kgm", "cvmeq", "cgmeq")
    omega_b = omega("kvb", "kgb", "cvbeq", "cgbeq")

    fi = (f"mbar * ( {wells} + {cross} + 0.25 )"
          f" + {h_m} * ( {omega_m} )"
          f" + {h_b} * ( {omega_b} )")

    # Semi-implicit form. Each product of two distinct order parameters keeps one factor at the new
    # time and the other at the old one, summed over both orderings. Subtracting the all-explicit
    # term makes the energy come out right, since at eta^{n+1} = eta^n the three pieces add up to
    # the physical eta_i^2 eta_j^2. The interpolated grand potential is expanded to first order
    # around eta^n. Only the numerators of the switching functions see the new time; the
    # derivatives are evaluated at eta^n, including the epsilon in the normalization.
    #   split(eta_i, eta_j) over i<j =
    #       Sum_{i,j} eta_i^2 en_j^2 - Sum_i eta_i^2 en_i^2   (the i != j part of the double sum)
    #     - 0.5*(Sum_{i,j} en_i^2 en_j^2 - Sum_i en_i^4)     (the unordered explicit pairs)
    si_mm = (f"{ss('eta', 'en', N)} - Sum(eta[i]*eta[i]*en[i]*en[i], (i, 1, {N}))"
             f" - 0.5*( {ss('en', 'en', N)} - {s4('en', N)} )") if nb_grains > 1 else ""
    si_mb = (f"{en_bubble}*{en_bubble}*{s2('eta', N)} + {bubble}*{bubble}*{s2('en', N)}"
             f" - {en_bubble}*{en_bubble}*{s2('en', N)}")
    si_cross = " + ".join(p for p in ((f"gmm*({si_mm})" if si_mm else ""), f"gmb*({si_mb})") if p)
    s_en = f"({s2('en', B)}+eps)"
    weighted_old = f"(({s2('en', N)})*({omega_m}) + {en_bubble}*{en_bubble}*({omega_b}))"
    delta_weighted = (f"(({s2('eta', N)} - {s2('en', N)})*({omega_m})"
                      f" + ({bubble}*{bubble} - {en_bubble}*{en_bubble})*({omega_b}))")
    delta_squares = f"({s2('eta', B)} - {s2('en', B)})"
    si = (f"mbar * ( {wells} + 0.25 )"
          f" + mbar * ( {si_cross} )"
          f" + {weighted_old}/{s_en} + {delta_weighted}/{s_en}"
          f" - {weighted_old}*{delta_squares}/({s_en}*{s_en})")

    chi = f"{h_m}/(Va*Va*km) + {h_b}/(Va*Va*kb)"

    def density(cmeq, cbeq):
        return f"( {chi} )*mu + ( {h_m}*{cmeq} + {h_b}*{cbeq} )/Va"

    thermo = ["mbar", "gmm", "gmb", "Va", "kvm", "kgm", "kvb", "kgb", "cvmeq", "cgmeq", "cvbeq",
              "cgbeq", "eps"]
    # FgSusceptibility and both densities read km and kb. The check at the top of build() makes
    # sure the vacancy and gas curvatures agree, so take the vacancy ones.
    mu_prm = dict(prm, km=prm["kvm"], kb=prm["kvb"])
    eta_range = f"eta(1..{nb_ops})"
    en_range = f"en(1..{nb_ops})"
    kappa_half = repr(float(prm["kappa"]) / 2.)

    return [
        {
            "expression": fi,
            "constants": constants(thermo, prm),
            "variables": eta_range,
            "auxiliary_variables": "muv,mug",
            "class_name": "FgFreeEnergy",
            "outputfile": output_file,
        },
        {
            "expression": si,
            "constants": constants(thermo, prm),
            "variables": eta_range,
            "explicit_variables": en_range,
            "auxiliary_variables": "muv,mug",
            "class_name": "FgFreeEnergySI",
            "outputfile": output_file,
        },
        {
            "expression": f"{kappa_half}*sdot({eta_range})",
            "variables": eta_range,
            "class_name": "FgGradEnergy",
            "outputfile": output_file,
            "gradient": True,
        },
        {
            "expression": chi,
            "constants": constants(["Va", "km", "kb", "eps"], mu_prm),
            "variables": "mu",
            "auxiliary_variables": eta_range,
            "class_name": "FgSusceptibility",
            "outputfile": output_file,
        },
        {
            "expression": density("cmeq", "cbeq"),
            "constants": constants(["Va", "km", "kb", "cmeq", "cbeq", "eps"],
                                   dict(mu_prm, cmeq=prm["cvmeq"], cbeq=prm["cvbeq"])),
            "variables": "mu",
            "auxiliary_variables": eta_range,
            "class_name": "FgDensityVac",
            "outputfile": output_file,
        },
        {
            "expression": density("cmeq", "cbeq"),
            "constants": constants(["Va", "km", "kb", "cmeq", "cbeq", "eps"],
                                   dict(mu_prm, cmeq=prm["cgmeq"], cbeq=prm["cgbeq"])),
            "variables": "mu",
            "auxiliary_variables": eta_range,
            "class_name": "FgDensityGas",
            "outputfile": output_file,
        },
        {
            "expression": h_m,
            "constants": constants(["eps"], prm),
            "variables": "mu",
            "auxiliary_variables": eta_range,
            "class_name": "FgMatrixFraction",
            "outputfile": output_file,
        },
        {
            "expression": h_b,
            "constants": constants(["eps"], prm),
            "variables": "mu",
            "auxiliary_variables": eta_range,
            "class_name": "SwitchingFunctionBubble",
            "outputfile": output_file,
        },
    ]


def parse_args(argv):
    parser = argparse.ArgumentParser(
        description="Generate coefficients.json of the bicrystal test for N grains.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("-ng", "--nb-grains", type=int, default=2,
                        help="number of grain order parameters (the bubble adds one)")
    parser.add_argument("-o", "--output", default=None,
                        help="output file (default: standard output)")
    group = parser.add_argument_group("model parameters (non-dimensionalised)")
    for name, default, doc in DEFAULT_PARAMETERS:
        group.add_argument(f"--{name}", default=default, help=doc)
    args = parser.parse_args(argv)
    for name, _, _ in DEFAULT_PARAMETERS:
        try:
            float(getattr(args, name))
        except ValueError:
            parser.error(f"--{name} expects a number, got {getattr(args, name)!r}")
    return args


def main(argv=None):
    args = parse_args(argv)
    prm = {name: getattr(args, name) for name, _, _ in DEFAULT_PARAMETERS}
    entries = build(args.nb_grains, prm)
    text = json.dumps(entries, indent=4) + "\n"
    if args.output is None:
        sys.stdout.write(text)
    else:
        with open(args.output, "w") as f:
            f.write(text)
        print(f"{args.output}: {args.nb_grains} grain(s), {args.nb_grains + 1} order parameters, "
              f"{len(entries)} coefficient classes", file=sys.stderr)


if __name__ == "__main__":
    main()
