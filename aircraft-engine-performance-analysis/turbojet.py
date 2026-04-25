import numpy as np

# --- Constants and Givens ---
GAMMA = 1.4
R = 288.4   # J/(kg.K)
CP = 1010   # J/(kg.K)
QR = 45000e3  # J/kg

def analyze_turbojet(m_inf, p_inf, t_inf, pi_c, t_o4, eta_c=0.83, eta_t=0.9, use_afterburner=False, t_o_ab=3000.0, calculations=False):
    """
    Performs a full thermodynamic analysis of a turbojet engine.
    Returns: dictionary containing results
    """

    # Freestream Conditions
    u_inf = m_inf * np.sqrt(GAMMA * R * t_inf)
    t_o_inf = t_inf * (1 + (GAMMA - 1) / 2 * m_inf**2)
    p_o_inf = p_inf * (1 + (GAMMA - 1) / 2 * m_inf**2)**(GAMMA / (GAMMA - 1))

    # Diffuser (ideal)
    t_o2 = t_o_inf
    p_o2 = p_o_inf

    # Compressor
    p_o3 = pi_c * p_o2
    t_o3s = t_o2 * pi_c**((GAMMA - 1) / GAMMA)
    t_o3 = t_o2 + (t_o3s - t_o2) / eta_c

    # Burner
    p_o4 = p_o3
    f = (CP * (t_o4 - t_o3)) / (QR - CP * t_o4)

    # Turbine
    t_o5 = t_o4 - (t_o3 - t_o2)
    t_o5s = t_o4 - (t_o4 - t_o5) / eta_t
    p_o5 = p_o4 * (t_o5s / t_o4)**(GAMMA / (GAMMA - 1))

    # Afterburner (if used)
    t_o6 = t_o5
    p_o6 = p_o5
    f_total = f

    if use_afterburner:
        t_o6 = t_o_ab
        f_ab = (CP * (t_o6 - t_o5)) / (QR - CP * t_o6)
        f_total += f_ab

    # Nozzle (perfect expansion)
    u_e_squared = 2 * CP * t_o6 * (1 - (p_inf / p_o6)**((GAMMA - 1) / GAMMA))
    u_e = np.sqrt(u_e_squared)

    # Performance
    spec_thrust = (1 + f_total) * u_e - u_inf 
    tsfc = (f_total * 1e3) / spec_thrust      

    ke_added = 0.5 * (((1 + f_total) * u_e**2) - u_inf**2)
    q_in = f_total * QR
    eta_th = ke_added / q_in if q_in > 0 else 0.0
    eta_p = (spec_thrust * u_inf) / ke_added if ke_added > 0 else 0.0
    eta_o = eta_th * eta_p

    if calculations:
        print(f"\n--- Turbojet Analysis Report for M_inf = {m_inf}, pi_c={pi_c}, t_o4 = {t_o4} ---")
        print(f"Freestream: u_inf={u_inf:.2f}, T0_inf={t_o_inf:.2f}, P0_inf={p_o_inf:.2f}")
        print(f"Diffuser:   T0_2={t_o2:.2f}, P0_2={p_o2:.2f}")
        print(f"Compressor: T0_3s={t_o3s:.2f}, T0_3={t_o3:.2f}, P0_3={p_o3:.2f}")
        print(f"Burner:     f={f:.6f}, T0_4={t_o4:.2f}, P0_4={p_o4:.2f}")
        print(f"Turbine:    T0_5={t_o5:.2f}, P0_5={p_o5:.2f}")
        if use_afterburner : print(f"Afterburner: T0_6={t_o6:.2f}, P0_6={p_o6:.2f}, f_total={f_total:.6f}")
        print(f"Nozzle:     u_e={u_e:.2f}")
        print(f"Performance: ST={spec_thrust:.2f}, TSFC={tsfc:.5f}, "
              f"eta_th={eta_th:.3f}, eta_p={eta_p:.3f}, eta_o={eta_o:.3f}")
        print("-------------------------------\n")

    # Return results as a dictionary
    return {
        "u_e": u_e,
        "f_total": f_total,
        "spec_thrust": spec_thrust,
        "tsfc": tsfc,
        "eta_th": eta_th,
        "eta_p": eta_p,
        "eta_o": eta_o
    }


if __name__ == '__main__':
    res = analyze_turbojet(m_inf=0.85, p_inf=26500, p_inf=220, pi_c=12, t_o4=1500, print_calculations=True)
