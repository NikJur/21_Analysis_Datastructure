import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# Load the consolidated CSV file
csv_filename = 'consolidated_data.csv'
consolidated_data = pd.read_csv(csv_filename)

# Create an x-axis from 0 to 1000
x_values = np.linspace(0, 1000, num=consolidated_data.shape[0])

# Plotting
plt.figure(figsize=(7, 4))
plot_order = ['M2', 'CHARMM', 'M3', 'SIRAH', 'AMBER', 'M2 (PW)']  # Specify the order of legend items
for column in plot_order:
    # Interpolate the data to match the length of x_values
    interpolated_data = np.interp(x_values, range(consolidated_data.shape[0]), consolidated_data[column])
    plt.plot(x_values, interpolated_data, label=column)

plt.yticks([18.5, 19, 19.5, 20, 20.5])
# Move y-axis labels to the right side
plt.tick_params(axis='y', labelright=True, labelleft=False, right=True)

plt.xlabel('Time (ns)')
plt.ylabel('Box dimensions X=Y=Z (nm)')
# Adjust legend position
plt.legend(loc='upper center', bbox_to_anchor=(0.5, 1.2), ncol=3)

plt.grid(True)
plt.show()