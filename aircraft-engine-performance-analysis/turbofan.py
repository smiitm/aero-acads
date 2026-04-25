import numpy as np

# Constants
GAMMA = 1.4
R = 288.4   # J/(kg.K)
CP = 1010   # J/(kg.K)
QR = 45000e3  # J/kg


def analyze_turbofan(m_inf, p_inf, t_inf, pi_f, pi_c, bypass, t_o4=1500.0, eta_f=0.85, eta_c=0.83, eta_t=0.9, print_calculations=False):
    """
    Performs a full thermodynamic analysis of a turbofan engine.
    Returns: a dictionary containing the performance metrics.
    """

    # Freestream
    u_inf = m_inf * np.sqrt(GAMMA * R * t_inf)
    t_o_inf = t_inf * (1 + (GAMMA - 1) / 2 * m_inf**2)
    p_o_inf = p_inf * (1 + (GAMMA - 1) / 2 * m_inf**2)**(GAMMA / (GAMMA - 1))

    t_o2 = t_o_inf
    p_o2 = p_o_inf

    # Fan
    p_o8 = pi_f * p_o_inf
    t_o8s = t_o2 *((p_o8/p_o2)**((GAMMA - 1) / GAMMA))
    t_o8 = t_o2 + (t_o8s - t_o2) / eta_f

    # Compressor
    p_o3 = pi_c * p_o8
    t_o3s = t_o8 *(pi_c**((GAMMA - 1) / GAMMA))
    t_o3 = t_o8 + (t_o3s - t_o8) / eta_c

    # Burner
    p_o4 = p_o3
    f = (CP * (t_o4 - t_o3)) / (QR - CP * t_o4)

    # HP Turbine
    t_o5 = t_o4 - (t_o3 - t_o8)/(1+f)
    p_o5 = p_o4 * (t_o5 / t_o4)**(GAMMA / ((GAMMA - 1) * eta_t))


    # LP Turbine
    t_o6 = t_o5 - ((1+bypass)/(1+f))*(t_o8 - t_o2)
    p_o6 = p_o5 * (t_o6 / t_o5)**(GAMMA / ((GAMMA - 1) * eta_t))


    # Hot Nozzle
    p_o7 = p_o6
    t_o7 = t_o6
    m_h = np.sqrt(2/(GAMMA-1)*((p_o7/p_inf)**((GAMMA-1)/GAMMA) -1))
    t_7 = t_o7/(1 + ((GAMMA - 1) / 2) * m_h**2)
    u_h = m_h * np.sqrt(GAMMA * R * t_7)

    # Cold Nozzle
    t_o9 = t_o8
    p_o9 = p_o8
    m_c = np.sqrt(2/(GAMMA-1)*((p_o9/p_inf)**((GAMMA-1)/GAMMA) -1))
    t_c = t_o9/(1 + ((GAMMA - 1) / 2) * m_c**2)
    u_c = m_c * np.sqrt(GAMMA * R * t_c)


    # Performance
    spec_thrust_h = (1 + f)*u_h - u_inf + bypass*(u_c - u_inf)
    spec_thrust_t = spec_thrust_h/(1 + bypass)

    tsfc = (f * 1e3) / spec_thrust_h

    ke_added = 0.5 * (((1 + f) * u_h**2) + (bypass * u_c**2) - (1+bypass)*u_inf**2)
    q_in = f * QR
    eta_th = ke_added / q_in
    eta_p = (spec_thrust_h * u_inf) / ke_added
    eta_o = eta_th * eta_p

    results = {
        "u_c": u_c,
        "u_h": u_h,
        "f": f,
        "spec_thrust_h": spec_thrust_h,
        "spec_thrust_t": spec_thrust_t,
        "tsfc": tsfc,
        "eta_th": eta_th,
        "eta_p": eta_p,
        "eta_o": eta_o
    }

    if print_calculations:
        print(f"\n--- TurboFan Analysis Report for M_inf = {m_inf}, B={bypass}, pi_f={pi_f} pi_c={pi_c}, t_o4 = {t_o4} ---")
        print(f"Freestream: u_inf={u_inf:.2f}, T0_inf={t_o_inf:.2f}, P0_inf={p_o_inf:.2f}")
        print(f"Fan:        T0_8={t_o8:.2f}, P0_8={p_o8:.2f}")
        print(f"Compressor: T0_3s={t_o3s:.2f}, T0_3={t_o3:.2f}, P0_3={p_o3:.2f}")
        print(f"Burner:     f={f:.6f}, T0_4={t_o4:.2f}, P0_4={p_o4:.2f}")
        print(f"HP Turbine: T0_5={t_o5:.2f}, P0_5={p_o5:.2f}")
        print(f"LP Turbine: T0_6={t_o6:.2f}, P0_6={p_o6:.2f}")
        print(f"Nozzle:     u_h={u_h:.2f}, u_c={u_c:.2f}")
        print(f"Performance: ST_h={spec_thrust_h:.2f}, TSFC={tsfc:.5f}, "
              f"eta_th={eta_th:.3f}, eta_p={eta_p:.3f}, eta_o={eta_o:.3f}")
        print("-------------------------------\n")

    return results


if __name__ == '__main__':
    res = analyze_turbofan(m_inf=0.85, p_inf=26500, t_inf=220, pi_f=1.5, pi_c=12, t_o4=1500, bypass=5.0, print_calculations=True)
          

  
