import numpy as np
import matplotlib.pyplot as plt
# Parameters
k = 1.0  # spring constant
x = np.linspace(-5, 5, 400)  # range of x values
# Harmonic potential
V = 0.5 * k * x**2

ys = []
yl = []

xnums = [0]
xlabs = ['$\phi_{0}$']

# Plot
plt.figure(figsize=(5, 5))
plt.plot(x, V, color='deepskyblue')
plt.xlabel('Plane angle')
plt.ylabel(str('Potential Energy, ' + '$U_{angle}$'), size=12)
plt.xlim(-8,8)
plt.ylim(0,15)
plt.tick_params(axis='y', color='white', left=False, labelleft=False)
plt.xticks(ticks=xnums, labels=xlabs)
plt.show()

import numpy as np
import matplotlib.pyplot as plt


def generate_dihedral_energy_plot(filename='dihedral_energy.png'):
    """
    Generates a potential energy plot for a dihedral angle.

    The potential is modeled using a combination of cosine terms to create
    two global minima at the boundaries and a local minimum at the center.
    """
    # Define the range for the dihedral angle (phi)
    # The range spans from -pi to pi to represent the rotation
    phi = np.linspace(-np.pi, np.pi, 500)

    # Construct the potential energy function U(phi)
    # The first term establishes the global minima at the edges
    # The second term introduces the characteristic double-peak structure
    k1 = 1.0
    k2 = 2.5
    u_dihedral = k1 * (1 + np.cos(phi)) + k2 * (1 - np.cos(2 * phi))

    # Identify the value at the center for the dashed reference line
    local_min_val = u_dihedral[len(phi) // 2]

    # Initialize the plot layout
    plt.figure(figsize=(6, 6))
    plt.plot(phi, u_dihedral, color='deepskyblue', linewidth=2.5)

    # Render a dashed horizontal line at the level of the local minimum
    plt.axhline(y=local_min_val, color='gray', linestyle='--', linewidth=1.5)

    # Apply labels using LaTeX formatting
    plt.xlabel('Dihedral angle', fontsize=14)
    plt.ylabel(r'Potential Energy, $U_{dihedral}$', fontsize=14)

    # Set axis limits and suppress numerical y-ticks to focus on the profile shape
    plt.xlim(-np.pi - 0.2, np.pi + 0.2)
    plt.ylim(0, np.max(u_dihedral) * 1.3)
    plt.yticks([])

    # Assign specific labels to the minima of interest
    ticks = [-np.pi, 0, np.pi]
    labels = [r'$\phi_0$', r'$\phi_{local}$', r'$\phi_0$']
    plt.xticks(ticks=ticks, labels=labels, fontsize=12)

    # Ensure layout is optimized for readability
    plt.tight_layout()
s
    # Save the generated visualization
    plt.savefig(filename)


if __name__ == "__main__":
    generate_dihedral_energy_plot()