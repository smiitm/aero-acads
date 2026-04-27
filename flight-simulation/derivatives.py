import numpy as np

def compute_derivatives(p):
    rho = p["rho"]
    V0 = p["V0"]
    S = p["S"]
    m = p["m"]
    c = p["cbar"]
    Iyy = p["Iyy"]
    Q0 = 0.5 * rho * V0**2

    Xu = -(2 * Q0 * S * p["CD_trim"]) / (m * V0)
    Xw = (Q0 * S * (p["CL0"] - p["CD_alpha"])) / (m * V0)
    Zu = -(2 * Q0 * S * p["CL0"]) / (m * V0)
    Zw = -(Q0 * S * (p["CL_alpha"] + p["CD_trim"])) / (m * V0)
    Mw = (Q0 * S * c * p["Cm_alpha"]) / (Iyy * V0)
    Mq = (Q0 * S * c**2 * p["Cm_q"]) / (2 * Iyy * V0)
    Zde = -(Q0 * S * p["CL_de"]) / m
    Mde = (Q0 * S * c * p["Cm_de"]) / Iyy

    return Xu, Xw, Zu, Zw, Mw, Mq, Zde, Mde


