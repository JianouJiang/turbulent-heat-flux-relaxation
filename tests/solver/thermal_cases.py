"""Thermal configurations for the multiscalar verification case."""
import numpy as np

from channel_dns import ScalarSpec


def build_specs(yc, hc, re, kdev=1.0, kappa_c=15.0, e_width_plus=30.0,
                f_amp=2.0, with_developing=True):
    """Build the seven thermal members used by the designed-members test."""
    ny = yc.shape[0]
    ones = np.ones(ny)
    # E: heating concentrated within e_width_plus wall units of BOTH walls,
    # normalised to the same total wall heat flux as A and B
    bump = np.exp(-(1.0 - np.abs(yc)) * re / e_width_plus)
    bump = bump / (0.5 * float(np.sum(bump * np.asarray(hc))))
    specs = [
        ScalarSpec(name="F1", members=("A", "B"), wall="dirichlet",
                   wall_lo=0.0, wall_hi=0.0, src_u=1.0, src_u_gamma=True,
                   src_y=(1j * ones).astype(np.complex128),
                   note="real part A: uniform wall heat flux (gamma u, walls 0). "
                        "imag part B: uniform volumetric heating, walls 0."),
        ScalarSpec(name="F2", members=("C", "E"), wall="dirichlet",
                   wall_lo=complex(-kappa_c, 0.0), wall_hi=complex(kappa_c, 0.0),
                   src_y=(1j * bump).astype(np.complex128),
                   note="real part C: walls held at -kappa and +kappa, no source. "
                        "imag part E: buffer-layer heating, walls 0."),
        ScalarSpec(name="F3", members=("D", "F"), wall="neumann",
                   src_u=1.0, src_u_gamma=True, src_u_minus_mean=True,
                   src_y=(1j * (-f_amp * yc)).astype(np.complex128),
                   note="real part D: uniform axial mean gradient, adiabatic walls. "
                        "imag part F: antisymmetric heating, adiabatic walls."),
    ]
    if with_developing:
        specs.append(ScalarSpec(name="G1", members=("G",), kf=float(kdev),
                                wall="dirichlet", wall_lo=1.0, wall_hi=1.0,
                                note="developing member: wall temperature "
                                     "modulated as Re{e^{i k x}}, held out"))
    return specs
