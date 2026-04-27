from scipy.integrate import solve_ivp

def run_simulation(model, tspan, x0, args):

    sol = solve_ivp(
        model,
        tspan,
        x0,
        args=args,
        max_step=0.05,
        dense_output=True
    )

    return sol