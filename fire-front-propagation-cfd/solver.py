import numpy as np
from gradient import compute_dphi_dt

def solve_fire_front(initial_phi_func, plot_times, limiter='superbee'):
    # =========================================================
    # DOMAIN
    Lx = 100.0
    Ly = 100.0
    Nx = 30
    Ny = 30

    dx = Lx / (Nx - 1)
    dy = Ly / (Ny - 1)

    x = np.linspace(-Lx/2, Lx/2, Nx)
    y = np.linspace(0, Ly, Ny)

    X, Y = np.meshgrid(x, y)

    # Initial Front
    phi = initial_phi_func(X, Y)

    # =========================================================
    # TIME SETTINGS
    CFL = 0.2

    t = 0.0
    t_end = max(plot_times) if plot_times else 0

    # =========================================================
    # STORE SOLUTIONS
    saved_phis = [phi.copy()]
    saved_times = [plot_times[0]]

    plot_index = 1

    # =========================================================
    # TIME INTEGRATION
    while t < t_end:
        dphi_dt, max_speed = compute_dphi_dt(phi, dx, dy, limiter=limiter)

        dt = CFL * min(dx, dy) / (max_speed + 1e-10)

        # Prevent overshooting final time
        if t + dt > t_end:
            dt = t_end - t

        if dt <= 0:
            break

        # RK2 STEP
        phi_temp = phi + dt * dphi_dt
        dphi_dt2, _ = compute_dphi_dt(phi_temp, dx, dy, limiter=limiter)

        phi = 0.5 * (phi + phi_temp + dt * dphi_dt2)
        t += dt

        # Save contours at specified times
        if plot_index < len(plot_times):
            if t >= plot_times[plot_index]:
                saved_phis.append(phi.copy())
                saved_times.append(plot_times[plot_index])
                plot_index += 1

    # Ensure all plots are captured cleanly at end
    while plot_index < len(plot_times):
        saved_phis.append(phi.copy())
        saved_times.append(plot_times[plot_index])
        plot_index += 1

    return X, Y, saved_phis