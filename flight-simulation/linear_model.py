import numpy as np

def linear_eom(t, x, A, B, control):
    delta_e = control(t)
    xdot = A @ x + B.flatten() * delta_e
    return xdot