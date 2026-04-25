import numpy as np

# Constants
GAMMA = 1.4
R = 288.4   # J/(kg.K)
CP = 1010   # J/(kg.K)

def analyze_ramjet(mach_inf, t_inf, p_inf, t_o4=3000, qr=45000e3):
    """
    Performs a full thermodynamic analysis of a ramjet engine.
    inputs: mach_inf, t_inf (K), p_inf (Pa), t_o4, qr (J/Kg)
    Returns: dictionary containing results
    """
    
    # Freestream conditions
    u_inf = mach_inf * np.sqrt(GAMMA * R * t_inf)
    t_o_inf = t_inf * (1 + (GAMMA - 1) / 2 * mach_inf**2)
    p_o_inf = p_inf * (1 + (GAMMA - 1) / 2 * mach_inf**2)**(GAMMA / (GAMMA - 1))

    # Diffuser output
    t_o3 = t_o_inf

    # Fuel-air ratio
    f = (CP * (t_o4 - t_o3)) / (qr - CP * t_o4)

    # Nozzle section
    t_o6 = t_o4
    m_6 = mach_inf
    t_6 = t_o6 / (1 + (GAMMA - 1) / 2 * m_6**2)
    u_6 = m_6 * np.sqrt(GAMMA * R * t_6)

    # Performance metrics
    spec_thrust = (1 + f) * u_6 - u_inf   # N/(kg/s)
    tsfc = (f * 1e3) / spec_thrust        # (kg/s)/kN

    ke_added = 0.5 * (((1 + f) * u_6**2) - u_inf**2)
    q_in = f * qr
    eta_th = ke_added / q_in if q_in > 0 else 0.0
    eta_p = (spec_thrust * u_inf) / ke_added if ke_added > 0 else 0.0
    eta_o = eta_th * eta_p

    # Return dictionary instead of tuple
    return {
        "u_6": u_6,
        "f": f,
        "spec_thrust": spec_thrust,
        "tsfc": tsfc,
        "eta_th": eta_th,
        "eta_p": eta_p,
        "eta_o": eta_o
    }


if __name__ == '__main__':
    t_o4 = 3000.0
    qr = 45000e3
    mach = 2.5
    p_inf = 26500.0
    t_inf = 220.0
    res = analyze_ramjet(mach, t_inf, p_inf, t_o4=t_o4, qr=qr)
    print(res)
