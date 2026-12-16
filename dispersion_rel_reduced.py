"""
"Old theory" dispersion relations:

    D = k^2 lambda_D^2 (1 + chi_e + chi_i)

    chi_i  kinetic ions, Eq. (73) with the i k.a_i0 terms removed from
           den1 and den2 (shared by both versions below)
    chi_e  fluid electrons, in one of two versions:

    dispersion_rel_reduced          isothermal fluid electrons with constant
                                    collision rate nu_e = <nu_en>, the same as
                                    in dispersion_rel.py (this repo's default)
    dispersion_rel_reduced_thermal  inertia-less fluid electrons with an energy
                                    equation (Evans; Dimant & Sudan 1997), as in
                                    old_vs_new2.pdf, Sec. 1.3, Eqs. (3)-(6):
                                    collision rate nubar = 5 nu_0 = (5/3) <nu_en>,
                                    nu_en proportional to T_e (beta = 1),
                                    frictional heating and inelastic cooling

The field still enters the ions through the drift U_0 and the ion heating;
only the explicit i k.a_i0 terms are dropped.

Same inputs and outputs as dispersion_rel.dispersion_rel, so root.find_roots
and main.run work with them unchanged.
"""

from root import *


def _reduced_ion_term(omega, k_x, k_y, run):
    """k^2 lambda_D^2 chi_i: Eq. (73) without the i k.a_i0 terms."""
    # Ion Pedersen drift U_0, along E_0 (+y)
    U0_mag_curr = (e * E_0) / (m_i * nu_i[run])
    U0_x_curr = 0
    U0_y_curr = U0_mag_curr

    # Ion temperatures heated by friction (see constants.py)
    T_eff_i_curr = T_n + (m_i * U0_mag_curr**2) / 3.0

    T_y_curr = (3.0 * T_eff_i_curr) / (1.0 + 2.0 * anisotropy_ratio)
    T_x_curr = anisotropy_ratio * T_y_curr

    V_Tx_curr = np.sqrt(T_x_curr / m_i)
    V_Ty_curr = np.sqrt(T_y_curr / m_i)

    lambda_D_sq = (eps_0 * T_e) / (n_0 * e**2)
    beta_T = T_n / T_e

    # Keep k^2 above 0 to avoid dividing by zero
    k_sq = np.maximum(k_x**2 + k_y**2, 1e-12)

    # Same as dispersion_rel.py, but den1 and den2 have no i k.a_i0 term.
    k_dot_U0 = k_x * U0_x_curr + k_y * U0_y_curr
    omega_i = omega + 1j * nu_i[run]

    den1 = k_sq * V_Tn**2
    sqrt_den1 = np.sqrt(2 * den1)
    z1 = omega_i / sqrt_den1

    den2 = k_x**2 * V_Tx_curr**2 + k_y**2 * V_Ty_curr**2
    sqrt_den2 = np.sqrt(2 * den2)
    z2 = (omega_i - k_dot_U0) / sqrt_den2

    # Prefactor uses den2, as in Eq. (15); see dispersion_rel.py.
    chi_i_part1 = V_Tn**2 / (lambda_D_sq * beta_T * den2)
    Z1 = Z_tilde(z1, omega_i)
    Z2 = Z_tilde(z2, omega_i)

    part2 = 1.0 / (
        1.0 + (1j * nu_i[run] / sqrt_den1) * Z1
    )

    part3 = 1.0 + z2 * Z2

    chi_i = chi_i_part1 * part2 * part3

    return k_sq * lambda_D_sq * chi_i


def dispersion_rel_reduced(omega, k_x, k_y, run):
    """Old theory with isothermal fluid electrons, nu_e = <nu_en> (this repo's default)."""
    # Electron drift: E x B along x plus the Pedersen drift along -E_0 (-y)
    V_de_x = (E_0 / B_0) * kappa_e[run]**2 / (1 + kappa_e[run]**2)
    V_de_y = -(E_0 / B_0) * kappa_e[run] / (1 + kappa_e[run]**2)

    lambda_D_sq = (eps_0 * T_e) / (n_0 * e**2)

    # Keep k^2 above 0 to avoid dividing by zero
    k_sq = np.maximum(k_x**2 + k_y**2, 1e-12)

    # --- ELECTRON TERM (chi_e) ---
    # Same fluid electrons as dispersion_rel.py: isothermal, constant nu_e.
    k_dot_V_de = k_x * V_de_x + k_y * V_de_y
    term1_den = (-1j * omega * nu_e[run] * (1 + kappa_e[run]**2)
                 + (gamma * T_e / m_e) * k_sq
                 + 1j * nu_e[run] * (1 + kappa_e[run]**2) * k_dot_V_de)

    chi_e = omega_pe_squared / term1_den

    # --- MULTIPLY BY k^2 lambda_D^2 ---
    # Brings D to order 1 for the root finder (see dispersion_rel.py).
    scaling_factor = k_sq * lambda_D_sq

    return scaling_factor * (1.0 + chi_e) + _reduced_ion_term(omega, k_x, k_y, run)


def thermal_electron_term(omega, k_x, k_y, run, nu_factor=5.0 / 3.0, beta=1.0):
    """
    k^2 lambda_D^2 chi_e for inertia-less fluid electrons with an energy
    equation, old_vs_new2.pdf Sec. 1.3, Eqs. (3)-(6).

    nu_factor   nubar = nu_factor * <nu_en>; 5/3 gives nubar = 5 nu_0, which
                matches the kinetic Pedersen mobility for nu_en ~ V^2
    beta        nu_en ~ T_e^beta (1 = the Dimant & Sudan 1997 thermal term)

    Linearised continuity (4), momentum (5) and energy (6) for the density
    eta = n1/n0, temperature theta = T1/T_e and velocity u1 = (ux, uy),
    with the potential scaled so that e phi / T_e = 1. Then the electron
    term is eta itself.
    """
    nubar = nu_factor * nu_e[run]
    kappa_bar = Omega_e / nubar
    # Background electron drift with this collision rate (E x B + Pedersen)
    u0_x = V_d * kappa_bar**2 / (1.0 + kappa_bar**2)
    u0_y = -V_d * kappa_bar / (1.0 + kappa_bar**2)
    omega_s = omega - (k_x * u0_x + k_y * u0_y)      # frequency seen by the electrons
    c = T_e / m_e                                     # V_Te^2
    heat = (4.0 / 3.0) * nubar / c                    # (4/3) nubar m_e / T_e

    # Unknowns (eta, theta, ux, uy); rows: (4), (5)x, (5)y, (6)
    M = np.array([
        [-1j * omega_s, 0.0, 1j * k_x, 1j * k_y],
        [-1j * k_x * c, -1j * k_x * c - beta * nubar * u0_x, -nubar, -Omega_e],
        [-1j * k_y * c, -1j * k_y * c - beta * nubar * u0_y, Omega_e, -nubar],
        [0.0, -1j * omega_s + nubar * delta_en,
         (2.0 / 3.0) * 1j * k_x - heat * u0_x, (2.0 / 3.0) * 1j * k_y - heat * u0_y],
    ], dtype=complex)
    rhs = np.array([0.0, -1j * k_x * c, -1j * k_y * c, 0.0], dtype=complex)
    return np.linalg.solve(M, rhs)[0]


def dispersion_rel_reduced_thermal(omega, k_x, k_y, run):
    """Old theory with the thermal fluid electrons of old_vs_new2.pdf (nubar = 5 nu_0, beta = 1)."""
    lambda_D_sq = (eps_0 * T_e) / (n_0 * e**2)
    k_sq = np.maximum(k_x**2 + k_y**2, 1e-12)
    return (k_sq * lambda_D_sq
            + thermal_electron_term(omega, k_x, k_y, run)
            + _reduced_ion_term(omega, k_x, k_y, run))


if __name__ == "__main__":
    # Quick test: solve and plot one grid. See main.py for the full options.
    import main

    main.run(dispersion_rel_reduced, "growth_contour",
             "growth_contour_reduced_110km.png", run=4)
