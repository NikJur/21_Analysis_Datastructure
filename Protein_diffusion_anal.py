import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit


def linear_fit(x, a, b):
    return a * x + b


def calculate_diffusion_coefficient(filepath, start_ns_rbsb, end_ns_rbsb, start_ns_spea, end_ns_spea, start_ns_fkpa,
                                    end_ns_fkpa):
    # Load the data
    with open(filepath, 'r') as file:
        lines = file.readlines()

    # Skip header lines starting with '@' or '#'
    data = []
    for line in lines:
        if not line.startswith(('@', '#')):
            data.append(list(map(float, line.split())))

    # Convert to numpy array for easy indexing
    data = np.array(data)

    time_ps = data[:, 0]
    msd_rbsb = data[:, 1]
    msd_spea = data[:, 2]
    msd_fkpa = data[:, 3]

    # Convert nanoseconds to picoseconds for indexing
    start_ps_rbsb = start_ns_rbsb * 1000
    end_ps_rbsb = end_ns_rbsb * 1000
    start_ps_spea = start_ns_spea * 1000
    end_ps_spea = end_ns_spea * 1000
    start_ps_fkpa = start_ns_fkpa * 1000
    end_ps_fkpa = end_ns_fkpa * 1000

    # Select the data range for each protein
    range_rbsb = (time_ps >= start_ps_rbsb) & (time_ps <= end_ps_rbsb)
    range_spea = (time_ps >= start_ps_spea) & (time_ps <= end_ps_spea)
    range_fkpa = (time_ps >= start_ps_fkpa) & (time_ps <= end_ps_fkpa)

    time_rbsb = time_ps[range_rbsb]
    msd_rbsb_fit = msd_rbsb[range_rbsb]
    time_spea = time_ps[range_spea]
    msd_spea_fit = msd_spea[range_spea]
    time_fkpa = time_ps[range_fkpa]
    msd_fkpa_fit = msd_fkpa[range_fkpa]

    # Perform linear fits with errors
    popt_rbsb, pcov_rbsb = curve_fit(linear_fit, time_rbsb, msd_rbsb_fit)
    popt_spea, pcov_spea = curve_fit(linear_fit, time_spea, msd_spea_fit)
    popt_fkpa, pcov_fkpa = curve_fit(linear_fit, time_fkpa, msd_fkpa_fit)

    # Calculate diffusion coefficients
    dim = 3  # dimensionality
    D_rbsb = popt_rbsb[0] / (2 * dim) * 1e5
    D_spea = popt_spea[0] / (2 * dim) * 1e5
    D_fkpa = popt_fkpa[0] / (2 * dim) * 1e5

    # Calculate errors
    D_rbsb_error = np.sqrt(pcov_rbsb[0, 0]) / (2 * dim) * 1e5
    D_spea_error = np.sqrt(pcov_spea[0, 0]) / (2 * dim) * 1e5
    D_fkpa_error = np.sqrt(pcov_fkpa[0, 0]) / (2 * dim) * 1e5

    print(f"Diffusion coefficient for RbsB: {D_rbsb:.4f} ± {D_rbsb_error:.4f} (1e-5 cm^2/s)")
    print(f"Diffusion coefficient for SpeA: {D_spea:.4f} ± {D_spea_error:.4f} (1e-5 cm^2/s)")
    print(f"Diffusion coefficient for FkpA: {D_fkpa:.4f} ± {D_fkpa_error:.4f} (1e-5 cm^2/s)")

    # Calculate instantaneous diffusion coefficients
    diff_coef_rbsb = np.gradient(msd_rbsb, time_ps) / (2 * dim) * 1e5
    diff_coef_spea = np.gradient(msd_spea, time_ps) / (2 * dim) * 1e5
    diff_coef_fkpa = np.gradient(msd_fkpa, time_ps) / (2 * dim) * 1e5

    # Plot the instantaneous diffusion coefficients against time
    plt.figure(figsize=(10, 6))
    plt.plot(time_ps / 1000, diff_coef_rbsb, label='RbsB')
    plt.plot(time_ps / 1000, diff_coef_spea, label='SpeA')
    plt.plot(time_ps / 1000, diff_coef_fkpa, label='FkpA')
    plt.xlabel('Time (ns)')
    plt.ylabel('Instantaneous Diffusion Coefficient (1e-5 cm^2/s)')
    plt.title('Instantaneous Diffusion Coefficients vs. Time')
    plt.legend()
    plt.grid(True)
    plt.show()

    return D_rbsb, D_rbsb_error, D_spea, D_spea_error, D_fkpa, D_fkpa_error


# Example usage
filepath = '/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/20_AMBER/Take_1/diff_RbsB_SpeA_FkpA.xvg'
start_ns_rbsb = 100
end_ns_rbsb = 900
start_ns_spea = 100
end_ns_spea = 900
start_ns_fkpa = 100
end_ns_fkpa = 900

calculate_diffusion_coefficient(filepath, start_ns_rbsb, end_ns_rbsb, start_ns_spea, end_ns_spea, start_ns_fkpa,
                                end_ns_fkpa)