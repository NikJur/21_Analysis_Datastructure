import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

# Read the Excel file
excel_file = "Cyr_Nik.xlsx"  # Change this to the path of your Excel file
df = pd.read_excel(excel_file)

# Extract the first and sixth columns
df_subset = df.iloc[:, [0, 5]]

# Drop rows with NaN values
df_subset = df_subset.dropna()

# Filter rows where the 6th column has the format "xx.xx kg"
df_subset = df_subset[df_subset.iloc[:, 1].str.match(r'^\d{2}\.\d{2} kg$')]

# Handle "Mo" in the date column
df_subset.iloc[:, 0] = df_subset.iloc[:, 0].str.replace(' Mo', '', regex=False)

# Filter out rows with unexpected values in the date column
df_subset = df_subset[df_subset.iloc[:, 0].str.match(r'^\d{1,2}\.\d{1,2}\.\d{2}$')]

# Convert dates to datetime objects
df_subset.iloc[:, 0] = pd.to_datetime(df_subset.iloc[:, 0], errors='coerce', format='%d.%m.%y')

# Sort by date
df_subset = df_subset.sort_values(by=df_subset.columns[0])

# Extract the xx.xx values from the 6th column
weights = df_subset.iloc[:, 1].str.split().str[0].astype(float)

# Perform polynomial regression
coefficients = np.polyfit(range(len(weights)), weights, 10)  # Adjust the polynomial degree as needed

# Generate polynomial function from coefficients
poly_func = np.poly1d(coefficients)

# Plot the values xx.xx in the order they appear
fig, ax1 = plt.subplots()

# Plot weight data
ax1.plot(df_subset.iloc[:, 0], weights, marker='o', color='steelblue', label='Weight')
ax1.set_xlabel('Date')
ax1.set_ylabel('Weight (kg)', color='steelblue')
ax1.tick_params(axis='y', labelcolor='steelblue')

# Plot the polynomial fit (changing color to red)
x_values = np.arange(len(weights))
ax1.plot(df_subset.iloc[:, 0], poly_func(x_values), color='red', linestyle='-', label='Polynomial Fit')

# Create a secondary y-axis for time speed
ax2 = ax1.twinx()

# Time speed data in seconds
time_speed_data_seconds = [6*60 + 52.0, 6*60 + 59.0, 6*60 + 53.8]

# Dates corresponding to time speed data
time_speed_dates = ['15.10.23', '24.2.24', '24.4.24']
time_speed_dates = pd.to_datetime(time_speed_dates, format='%d.%m.%y')

# Plot time speed data
ax2.plot(time_speed_dates, time_speed_data_seconds, marker='s', color='darkolivegreen', label='2k time')
ax2.set_ylabel('Speed (2k time)', color='darkolivegreen')
ax2.tick_params(axis='y', labelcolor='darkolivegreen')

# Convert y-ticks labels from seconds to minutes, seconds, and tenths of a second
seconds = ax2.get_yticks()
minutes = seconds // 60
seconds = seconds % 60
tenths = (seconds - seconds.astype(int)) * 10  # Get tenths of a second
seconds = seconds.astype(int)
y_labels = [f'{int(m):02d}:{int(s):02d}.{int(t):01d}' for m, s, t in zip(minutes, seconds, tenths)]
ax2.set_yticklabels(y_labels)

# Invert Y-axis on the right
ax2.invert_yaxis()

# Add grid
ax1.grid(True)

# Combine legends
lines1, labels1 = ax1.get_legend_handles_labels()
lines2, labels2 = ax2.get_legend_handles_labels()
ax1.legend(lines1 + lines2, labels1 + labels2, loc='upper left')

plt.title('Weight Data and 2k time')
plt.xticks(rotation=45)
plt.tight_layout()
plt.show()

test
