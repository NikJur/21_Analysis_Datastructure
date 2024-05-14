import pandas as pd

# Specify the number of entries to print (replace n with your desired number)
column_number = 18 # Selecting the fourth column (index 3)
n = 10
lower_bound = 42
upper_bound = 100

# Load the CSV file into a DataFrame
df = pd.read_csv('RbsB_RMSF_averages_303K.csv')

# Filter rows where the values in the fourth column are between 42 and 100
df_filtered = df[(df.iloc[:, column_number] >= lower_bound) & (df.iloc[:, column_number] <= upper_bound)]

# Take the columns of interest (columns 3, 4, and 5)
df_filtered = df_filtered.iloc[:, column_number:column_number+3]

# Sort the filtered DataFrame by the fifth column (index 4) in descending order
df_sorted_highest = df_filtered.sort_values(by=df_filtered.columns[1], ascending=False)

# Sort the filtered DataFrame by the fifth column (index 4) in ascending order
df_sorted_lowest = df_filtered.sort_values(by=df_filtered.columns[1], ascending=True)

# Print only the top n entries for both sorted DataFrames
print("Top {} entries (sorted by highest value in column 4):".format(n))
print(df_sorted_highest.head(n))

print("\nTop {} entries (sorted by lowest value in column 4):".format(n))
print(df_sorted_lowest.head(n))