import matplotlib.pyplot as plt

def plot_linear_states(t, x, title):

    labels = [r'$\Delta u$', r'$\Delta w$', r'$\Delta q$', r'$\Delta \theta$']
    plt.figure(figsize=(10,8))

    for i in range(4):
        plt.subplot(4,1,i+1)
        plt.plot(t, x[i])
        plt.ylabel(labels[i])
        plt.grid()

        if i == 3:
            plt.xlabel("Time (s)")

    plt.suptitle(title)
    plt.tight_layout()
    plt.show()


def plot_trajectory(t, xE, h, title):
    plt.figure(figsize=(10,6))
    plt.plot(xE, h)
    plt.xlabel("$x_E$ (m)")
    plt.ylabel("$h$ (m)")
    plt.title(title)
    plt.grid()
    plt.tight_layout()
    plt.show()



def compare_states(t_lin, x_lin, t_non, x_non, title):

    labels = [r'$\Delta u$', r'$\Delta w$', r'$\Delta q$', r'$\Delta \theta$']
    plt.figure(figsize=(10,8))

    for i in range(4):

        plt.subplot(4,1,i+1)
        plt.plot(t_lin, x_lin[i], label="Linear")
        plt.plot(t_non, x_non[i], label="Nonlinear")
        plt.ylabel(labels[i])
        plt.grid()
        plt.legend()

        if i == 3:
            plt.xlabel("Time (s)")

    plt.suptitle(title)
    plt.tight_layout()
    plt.show()


