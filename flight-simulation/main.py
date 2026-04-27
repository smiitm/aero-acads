import numpy as np

from constants import aircraft_parameters
from derivatives import compute_derivatives
from linear_model import linear_eom
from elevator import elevator_pulse
from nonlinear_model import nonlinear_eom
from simulation import run_simulation
from plotting import compare_states, plot_linear_states, plot_trajectory
from eigen_analysis import analyze_modes


p = aircraft_parameters() # parameters


#################### Task 1 : Stability derivatives
Xu, Xw, Zu, Zw, Mw, Mq, Zde, Mde = compute_derivatives(p)
print("Task 1: Computed Stability Derivatives:\n")
print(f"Xu   = {Xu:.4f}  1/s")
print(f"Xw   = {Xw:.4f}  1/s")
print(f"Zu   = {Zu:.4f}  1/s")
print(f"Zw   = {Zw:.4f}  1/s")
print(f"Mw   = {Mw:.4f}  1/(m s)")
print(f"Mq   = {Mq:.4f}  1/s")
print(f"Zde  = {Zde:.4f}  m/s^2 per rad")
print(f"Mde  = {Mde:.4f}  1/s^2 per rad")


#################### Task 2 : State matrix and control matrix
g = p["g"]
V0 = p["V0"]

A = np.array([
    [Xu, Xw, 0, -g],
    [Zu, Zw, V0, 0],
    [0, Mw, Mq, 0],
    [0, 0, 1, 0]
])
B = np.array([[0], [Zde], [Mde], [0]])

print("\n\nTask 2: State Matrix and Control Matrix\n")
print(np.array2string(A, formatter={'float_kind':lambda x: f"{x:.4f}"}))
print(np.array2string(B, formatter={'float_kind':lambda x: f"{x:.4f}"}))


#################### Task 3 : Eigenvalues and modes
print("\n\nTask 3: Eigenvalues and modes:\n")
eigvals, eigvecs = analyze_modes(A)


#################### Task 4 : Linear simulation
x0_lin = [0, 0, 0, 0]
tspan = (0, 250)
control = elevator_pulse(1)
linear_sol = run_simulation(linear_eom, tspan, x0_lin, (A, B, control))
plot_linear_states(linear_sol.t, linear_sol.y, "Task 4 : Linear Simulation Response")


#################### Task 4 : Separate modes
def longitudinal_free(t, x, A):
    return A @ x

x0_sp = np.real(eigvecs[:,0])
x0_ph = np.real(eigvecs[:,2])

ph_sol = run_simulation(longitudinal_free, (0,250), x0_ph, (A,))
sp_sol = run_simulation(longitudinal_free, (0,2.5), x0_sp,(A,))

plot_linear_states(ph_sol.t, ph_sol.y, "Isolated Phugoid Mode")
plot_linear_states(sp_sol.t, sp_sol.y, "Isolated Short-Period Mode")


#################### Task 5 : Trim check, flight trajactory, and comparison of linear vs nonlinear for 1s elevator input
trim_state = np.array([V0, 0, 0, 0, 0, 0])
nonlinear_eom(0, trim_state, p, lambda t: 0, trimcheck=True)


control1 = elevator_pulse(1)
x0_lin = [0,0,0,0]
x0_non = [V0,0,0,0,0,0]
tspan = (0,250)

lin1 = run_simulation(linear_eom, tspan, x0_lin, (A,B,control1))
non1 = run_simulation(nonlinear_eom, tspan, x0_non, (p,control1))
# nonlinear model gives absolute velocities, 
# so we need to convert to deltas for comparison with linear model
non1_delta = non1.y.copy()
non1_delta[0] = non1_delta[0] - V0
compare_states(lin1.t, lin1.y, non1.t, non1_delta[:4], "Linear vs Nonlinear Response (1 s Elevator Input)")

plot_trajectory(non1.t, non1.y[4], non1.y[5], "Flight Trajectory (h vs xE) for 1s Elevator Input")


#################### Task 5 : Nonlinear simulation for 30s and 50s elevator inputs and comparison
control30 = elevator_pulse(30)
control50 = elevator_pulse(50)

lin30 = run_simulation(linear_eom, tspan, x0_lin, (A,B,control30))
non30 = run_simulation(nonlinear_eom, tspan, x0_non, (p,control30))

lin50 = run_simulation(linear_eom, tspan, x0_lin, (A,B,control50))
non50 = run_simulation(nonlinear_eom, tspan, x0_non, (p,control50))

non30_delta = non30.y.copy()
non30_delta[0] = non30_delta[0] - V0
non50_delta = non50.y.copy()
non50_delta[0] = non50_delta[0] - V0

compare_states(lin30.t, lin30.y, non30.t, non30_delta[:4], "Linear vs Nonlinear Response (30 s Elevator Input)")
compare_states(lin50.t, lin50.y, non50.t, non50_delta[:4], "Linear vs Nonlinear Response (50 s Elevator Input)")