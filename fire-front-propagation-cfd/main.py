import numpy as np
import matplotlib.pyplot as plt
import os
from solver import solve_fire_front

# ========================================================= CASE 1

def initial_phi(X, Y):
    xc = 0.0
    yc = 50.0
    R0 = 10.0
    return np.sqrt((X - xc)**2 + (Y - yc)**2) - R0

plot_times = [0, 6, 12, 18, 24, 30]
X, Y, saved_phis = solve_fire_front(initial_phi, plot_times)

Lx, Ly = 100.0, 100.0

# PLOTTING

plt.figure(figsize=(7,7))

for phi in saved_phis:
    plt.contour(X, Y, phi, levels=[0], linewidths=2)

plt.xlim(-Lx/2, Lx/2)
plt.ylim(0, Ly)

plt.xlabel('x')
plt.ylabel('y')

plt.title('Circular Fire Front Propagation')
plt.grid(True)
plt.gca().set_aspect(Ly/Lx) # keep aspect ratio

# 6 PLOTS COMPARING EULERIAN AND LAGRANGIAN

fig, axes = plt.subplots(3, 2, figsize=(10, 15), sharex=True, sharey=True)
axes = axes.flatten()

for i, (t, phi) in enumerate(zip(plot_times, saved_phis)):
    ax = axes[i]
    
    # Plot Eulerian
    ax.contour(X, Y, phi, levels=[0], colors='blue', linewidths=2)
    
    # Plot Lagrangian
    csv_file = f'lagrangian-results/t{t}.csv'
    if os.path.exists(csv_file):
        data = np.loadtxt(csv_file, delimiter=',')
        if data.ndim == 1:
            data = data.reshape(1, -1)
        ax.plot(data[:, 0], data[:, 1], 'r.', markersize=4, label='Lagrangian')
    
    ax.set_xlim(-Lx/2, Lx/2)
    ax.set_ylim(0, Ly)
    # ax.set_xlabel('x')
    # ax.set_ylabel('y')
    ax.set_title(f'Time = {t}', fontsize='small')
    ax.grid(True)
    ax.set_aspect(Ly/Lx)
    
    # Custom legend elements
    from matplotlib.lines import Line2D
    custom_lines = [Line2D([0], [0], color='blue', lw=2), Line2D([0], [0], color='red', marker='.', linestyle='None', markersize=8)]
    ax.legend(custom_lines, ['Eulerian (LS)', 'Lagrangian'], loc='lower left', fontsize='small')

plt.tight_layout()
plt.show()

# ========================================================= CASE 2
# INITIAL FRONT
def initial_phi(X, Y):
    R0 = 10
    phi_circle = np.sqrt((X)**2 + (Y - 50)**2) - R0
    phi_line = Y - 20
    return np.minimum(phi_circle, phi_line)

plot_times = [0, 6, 12, 18]

X, Y, saved_phis = solve_fire_front(initial_phi, plot_times, limiter='superbee')

# PLOTTING

Lx, Ly = 100.0, 100.0
fig, axes = plt.subplots(2, 2, figsize=(12, 12))

axes = axes.flatten()

for i, ax in enumerate(axes):
    ax.contour( X, Y, saved_phis[i], levels=[0], linewidths=2)

    ax.set_xlim(-Lx/2, Lx/2)
    ax.set_ylim(0, Ly)
    ax.set_xlabel('x')
    ax.set_ylabel('y')

    ax.set_title(f't = {plot_times[i]}')
    ax.grid(True)
    ax.set_aspect(Ly / Lx)

plt.show()

# ========================================================= CASE 3
# INITIAL FRONT
def initial_phi(X, Y):
    R = 15
    phi1 = np.sqrt((X + 15)**2 + (Y - 50)**2) - R
    phi2 = np.sqrt((X - 15)**2 + (Y - 50)**2) - R
    phi3 = Y - 20
    return np.minimum(np.minimum(phi1, phi2), phi3)

plot_times = [0, 6, 12, 18]

X, Y, saved_phis = solve_fire_front(initial_phi, plot_times)

# PLOTTING
Lx, Ly = 100.0, 100.0
fig, axes = plt.subplots(2, 2, figsize=(12, 12))

axes = axes.flatten()

for i, ax in enumerate(axes):
    ax.contour( X, Y, saved_phis[i], levels=[0], linewidths=2)

    ax.set_xlim(-Lx/2, Lx/2)
    ax.set_ylim(0, Ly)
    ax.set_xlabel('x')
    ax.set_ylabel('y')

    ax.set_title(f't = {plot_times[i]}')
    ax.grid(True)
    ax.set_aspect(Ly / Lx)

plt.show()

# ========================================================= CASE 4
# INITIAL FRONT
def initial_phi(X, Y):
    R = 10
    phi1 = np.sqrt((X + 25)**2 + (Y - 0)**2) - R
    phi2 = np.sqrt((X - 0 )**2 + (Y - 4)**2) - R
    phi3 = np.sqrt((X - 25)**2 + (Y - 0)**2) - R
    return np.minimum(np.minimum(phi1, phi2), phi3)

plot_times = [0, 10, 20, 30, 40]
X, Y, saved_phis = solve_fire_front(initial_phi, plot_times)

# PLOTTING

plt.figure(figsize=(7,7))

for phi in saved_phis:
    plt.contour(X, Y, phi, levels=[0], linewidths=2)
    
Lx, Ly = 100.0, 100.0
plt.xlim(-Lx/2, Lx/2)
plt.ylim(0, Ly)

plt.xlabel('x')
plt.ylabel('y')
plt.grid(True)
plt.gca().set_aspect(Ly/Lx) # keep aspect ratio

plt.show()