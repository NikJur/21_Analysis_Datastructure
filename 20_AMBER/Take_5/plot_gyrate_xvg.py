import numpy as np
import matplotlib.pyplot as plt

# Load the data from the xvg file
def load_gyrate_data(filename):
    data = []
    with open(filename, 'r') as file:
        for line in file:
            if line.startswith(('@', '#')):  # Skip header lines
                continue
            values = list(map(float, line.split()))
            data.append(values)
    return np.array(data)

# Plot the RoG values
def plot_gyrate(data):
    time = data[:, 0]
    rg_total = data[:, 1]
    rg_x = data[:, 2]
    rg_y = data[:, 3]
    rg_z = data[:, 4]

    plt.figure(figsize=(10, 6))
    plt.plot(time, rg_total, label='Rg (Total)', color='blue')
    plt.plot(time, rg_x, label='Rg (X)', color='red')
    plt.plot(time, rg_y, label='Rg (Y)', color='green')
    plt.plot(time, rg_z, label='Rg (Z)', color='purple')

    plt.title('Radius of Gyration of RbsB Over Time')
    plt.xlabel('Time (ps)')
    plt.ylabel('Rg (nm)')
    plt.legend()
    plt.grid(True)
    plt.show()

# Main script
filename = 'RbsB_gyrate.xvg'
data = load_gyrate_data(filename)
plot_gyrate(data)
