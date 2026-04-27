import numpy as np

def nonlinear_eom(t, state, p, control, trimcheck=False):

    u, w, q, theta, xE, h = state
    delta_e = control(t)

    g = p["g"]
    rho = p["rho"]
    S = p["S"]
    c = p["cbar"]
    m = p["m"]
    Iyy = p["Iyy"]
    CL0 = p["CL0"]
    CD0 = p["CD0"]
    k = p["k"]
    CL_alpha = p["CL_alpha"]
    CL_q = p["CL_q"]
    CL_de = p["CL_de"]
    Cm_alpha = p["Cm_alpha"]
    Cm_q = p["Cm_q"]
    Cm_de = p["Cm_de"]
    
    V = np.sqrt(u**2 + w**2)
    alpha = np.arctan2(w, u)
    Q = 0.5 * rho * V**2
    q_hat = q * c / (2 * V)

    CL = CL0 + (CL_alpha * alpha) + (CL_q * q_hat) + (CL_de * delta_e)
    CD = CD0 + k * CL**2
    Cm = (Cm_alpha * alpha) + (Cm_q * q_hat) + (Cm_de * delta_e)

    L = Q * S * CL
    D = Q * S * CD
    M = Q * S * c * Cm

    Xaero = -D * np.cos(alpha) + L * np.sin(alpha)
    Zaero = -D * np.sin(alpha) - L * np.cos(alpha)
    Xgrav = -m * g * np.sin(theta)
    Zgrav = m * g * np.cos(theta)

    Q0 = 0.5 * rho * p["V0"]**2
    CL_trim = CL0
    CD_trim = CD0 + k * CL_trim**2
    T_trim = Q0 * S * CD_trim

    fx = (Xaero + Xgrav + T_trim) / m
    fz = (Zaero + Zgrav) / m

    if trimcheck:
        print(f"Trim check: fx = {fx:.4f}, fz = {fz:.4f}")

    u_dot = fx - q * w
    w_dot = fz + q * u
    q_dot = M / Iyy
    theta_dot = q
    xE_dot = u * np.cos(theta) + w * np.sin(theta)
    h_dot = u * np.sin(theta) - w * np.cos(theta)

    return [u_dot, w_dot, q_dot, theta_dot, xE_dot, h_dot]