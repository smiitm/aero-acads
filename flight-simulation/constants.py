import numpy as np

def aircraft_parameters():
    params = {}

    params["g"] = 9.81
    params["rho"] = 1.225
    params["m"] = 3371
    params["Iyy"] = 6000
    params["S"] = 18.0
    params["cbar"] = 2.5

    params["V0"] = 100
    params["CL0"] = 0.30
    params["k"] = 0.08
    params["CD0"] = 0.020 # Zero lift drag
    params["CD_trim"] = params["CD0"] + params["k"] * params["CL0"]**2 #trim drag

    params["CL_alpha"] = 3.5
    params["CD_alpha"] = 0.15
    params["CL_q"] = 5.0
    params["Cm_alpha"] = -0.8
    params["Cm_q"] = -8.0
    params["CL_de"] = 0.4
    params["Cm_de"] = -1.2

    return params