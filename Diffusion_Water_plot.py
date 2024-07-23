import pandas as pd
import matplotlib.pyplot as plt

# Read the CSV file, skipping the first column
data = pd.read_csv("Diffusion_Water_table.csv").iloc[:, 1:]

# Get the column names (excluding the first column)
columns = data.columns

# Calculate average and standard deviation for each column
means = data.mean()
stds = data.std()

# Print average and standard deviation for each column
for column in columns:
    mean_value = means[column]
    std_value = stds[column]
    print(f"{column} - Average: {mean_value:.2f}e-5 cm^2/s, SD: {std_value:.2f}e-5 cm^2/s")

factor_corrected = ((pd.read_csv("Diffusion_Water_table.csv").iloc[:, 2]).mean())/2.54
print(f"TIP3P factor corrected average CHARMM: {factor_corrected:.2f}e-5 cm^2/s")

# Set figure size
plt.figure(figsize=(6, 4))

# Define colors for each force field
colors = ['blue', 'orange', 'green', 'red', 'purple', 'brown']

# Plot the means with error bars, each in a different color
for i, column in enumerate(columns):
    plt.errorbar(1, means[column], yerr=stds[column], fmt='o', capsize=5, color=colors[i % len(colors)], label=column)

# Add title and labels
plt.title('Diffusion Coefficients (Water)')
plt.ylabel('D_water (in 1e-5 cm^2/s)')
plt.xticks([1], ['Force Fields'])

# Adjust y-axis limits
plt.ylim(1, 5.5)

# Add legend to the right of the figure
plt.legend(loc='center left', bbox_to_anchor=(1, 0.5))

# Show the plot
plt.show()