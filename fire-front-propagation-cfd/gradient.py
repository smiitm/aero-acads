import numpy as np

def limiter_func(r, limiter):
    if limiter == 'minmod':
        return np.maximum(0.0, np.minimum(1.0, r))
    elif limiter == 'superbee':
        return np.maximum(0.0, np.maximum(np.minimum(2.0 * r, 1.0), np.minimum(r, 2.0)))
    else:  # first-order upwinding
        return np.zeros_like(r)
    
def limited_gradient_x(phi, Ux, dx, limiter):
    Ny, Nx = phi.shape

    # Forward diff (used as local diff for Ux>=0, upwind diff for Ux<0)
    D_fwd = np.zeros((Ny, Nx))
    D_fwd[:, :-1] = phi[:, 1:] - phi[:, :-1]

    # Backward diff (used as upwind diff for Ux>=0, local diff for Ux<0)
    D_bwd = np.zeros((Ny, Nx))
    D_bwd[:, 1:] = phi[:, 1:] - phi[:, :-1]

    pos = Ux >= 0
    # delta_loc: difference in the downwind direction (denomintor of r)
    # delta_up:  difference in the upwind direction   (numerator of r)
    delta_loc = np.where(pos, D_fwd,  -D_bwd)   # Ux>=0: forward; Ux<0: -backward
    delta_up  = np.where(pos, D_bwd,  -D_fwd)   # Ux>=0: backward; Ux<0: -forward

    r = np.zeros((Ny, Nx))
    mask = np.abs(delta_loc) > 1e-12
    r[mask] = delta_up[mask] / delta_loc[mask]

    B = limiter_func(r, limiter)

    phi_face = phi + 0.5 * B * delta_loc  

    phi_east = np.zeros((Ny, Nx))
    phi_west = np.zeros((Ny, Nx))

    # Ux >= 0
    phi_east_pos = phi_face                     # east face of cell i
    phi_west_pos = np.zeros((Ny, Nx))
    phi_west_pos[:, 1:] = phi_east_pos[:, :-1] # west face of i = east face of i-1

    # Ux < 0
    phi_west_neg = phi_face                     # west face of cell i
    phi_east_neg = np.zeros((Ny, Nx))
    phi_east_neg[:, :-1] = phi_west_neg[:, 1:] # east face of i = west face of i+1

    phi_east = np.where(pos, phi_east_pos, phi_east_neg)
    phi_west = np.where(pos, phi_west_pos, phi_west_neg)

    return (phi_east - phi_west) / dx

def limited_gradient_y(phi, Uy, dy, limiter):
    Ny, Nx = phi.shape

    D_fwd = np.zeros((Ny, Nx))
    D_fwd[:-1, :] = phi[1:, :] - phi[:-1, :]

    D_bwd = np.zeros((Ny, Nx))
    D_bwd[1:, :] = phi[1:, :] - phi[:-1, :]

    pos = Uy >= 0
    delta_loc = np.where(pos, D_fwd,  -D_bwd)
    delta_up  = np.where(pos, D_bwd,  -D_fwd)

    r = np.zeros((Ny, Nx))
    mask = np.abs(delta_loc) > 1e-12
    r[mask] = delta_up[mask] / delta_loc[mask]

    B = limiter_func(r, limiter)

    phi_face = phi + 0.5 * B * delta_loc

    phi_north_pos = phi_face
    phi_south_pos = np.zeros((Ny, Nx))
    phi_south_pos[1:, :] = phi_north_pos[:-1, :]

    phi_south_neg = phi_face
    phi_north_neg = np.zeros((Ny, Nx))
    phi_north_neg[:-1, :] = phi_south_neg[1:, :]

    phi_north = np.where(pos, phi_north_pos, phi_north_neg)
    phi_south = np.where(pos, phi_south_pos, phi_south_neg)

    return (phi_north - phi_south) / dy


def compute_dphi_dt(phi, dx, dy, Vx=0.0, Vy=3.0, limiter='superbee'):
    Ny, Nx = phi.shape
    Vmag = np.sqrt(Vx**2 + Vy**2)

    # fire parameters
    r0 = 0.165
    cf = 3.245
    n_exp = 1.5
    alpha = 0.5

    # Central difference gradients
    phix_c = np.zeros((Ny, Nx))
    phiy_c = np.zeros((Ny, Nx))
    phix_c[:, 1:-1] = (phi[:, 2:] - phi[:, :-2]) / (2.0 * dx)
    phiy_c[1:-1, :] = (phi[2:, :] - phi[:-2, :]) / (2.0 * dy)

    # Normal vector
    grad_mag = np.sqrt(phix_c**2 + phiy_c**2 + 1e-10)
    nx = phix_c / grad_mag
    ny = phiy_c / grad_mag

    # cos(theta)
    cos_theta = np.clip((Vx*nx + Vy*ny) / (Vmag + 1e-10), -1.0, 1.0)
    theta = np.arccos(cos_theta)

    # Speed function
    Un = np.zeros((Ny, Nx))
    m1 = np.abs(theta) <= np.pi/2 # |theta| <= pi/2
    m2 = np.abs(theta) > np.pi/2 # pi/2 < |theta| <= pi
    Un[m1] = r0 * (1.0 + cf * np.sqrt(Vmag) * np.cos(theta[m1])**n_exp)
    Un[m2] = r0 * (alpha + (1.0 - alpha) * np.sin(theta[m2]))

    # Velocity components
    Ux = Un * nx
    Uy = Un * ny

    # Limited gradients
    phix_lim = limited_gradient_x(phi, Ux, dx, limiter)
    phiy_lim = limited_gradient_y(phi, Uy, dy, limiter)

    # Level set gradient
    dphi_dt  = -(Ux * phix_lim + Uy * phiy_lim)
    max_speed = np.max(np.sqrt(Ux**2 + Uy**2))

    return dphi_dt, max_speed