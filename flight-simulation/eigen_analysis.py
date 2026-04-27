import numpy as np
import matplotlib.pyplot as plt


def modal_parameters(lamb):

    sigma = np.real(lamb)
    omega_d = abs(np.imag(lamb))

    omega_n = np.sqrt(sigma**2 + omega_d**2)
    zeta = -sigma / omega_n
    T = 2*np.pi / omega_d

    return omega_n, zeta, T


def analyze_modes(A):

    eigvals, eigvecs = np.linalg.eig(A)

    print("Eigenvalues:")
    for ev in eigvals:
        print(f"{ev:.4f}")

    # sort by imaginary magnitude
    eigvals = sorted(eigvals, key=lambda x: abs(np.imag(x)), reverse=True)
    # first two (large negative imaginary part) are short period, last two are phugoid
    short_period = eigvals[:2]
    phugoid = eigvals[2:]

    wn_sp, zeta_sp, T_sp = modal_parameters(short_period[0])
    wn_ph, zeta_ph, T_ph = modal_parameters(phugoid[0])

    print("\nShort-Period Mode:")
    print(f"omega_n = {wn_sp:.4f} rad/s")
    print(f"zeta = {zeta_sp:.4f}")
    print(f"T = {T_sp:.4f} s")

    print("\nPhugoid Mode:")
    print(f"omega_n = {wn_ph:.4f} rad/s")
    print(f"zeta = {zeta_ph:.4f}")
    print(f"T = {T_ph:.4f} s")

    # eigenvalue plot
    plt.figure()
    plt.scatter(np.real(short_period), np.imag(short_period), label="Short Period")
    plt.scatter(np.real(phugoid), np.imag(phugoid), label="Phugoid")
    plt.axhline(0)
    plt.axvline(0)
    plt.xlabel("Real Axis")
    plt.ylabel("Imag Axis")
    plt.title("Longitudinal Eigenvalues")
    plt.legend()
    plt.grid()

    plt.show()

    return eigvals, eigvecs