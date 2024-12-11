import numpy as np
import matplotlib.pyplot as plt
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

# Function to plot the overlap from the .xvg file (-over result)
def plot_overlap_xvg(xvg_file):
    # Parse the .xvg file (ignoring any comments starting with @ or #)
    eigenvector_index = []
    overlap = []

    with open(xvg_file, 'r') as f:
        for line in f:
            if line.startswith(('@', '#')):
                continue
            data = line.split()
            eigenvector_index.append(int(data[0]))  # x-axis: Eigenvector index
            overlap.append(float(data[1]))          # y-axis: Overlap value

    # Plotting
    plt.figure(figsize=(8, 5))
    plt.plot(eigenvector_index, overlap, label="Overlap", color='blue', linewidth=2)
    plt.xlabel('Eigenvectors of trajectory 2')
    plt.ylabel('Overlap')
    plt.title('Subspace Overlap\n(using eigenvectors of trajectory 1)')
    plt.grid(True)
    plt.legend()
    plt.show()



def plot_eps(eps_file):
    # Open and display the EPS file using Matplotlib
    plt.figure(figsize=(8, 6))
    img = plt.imread(eps_file)
    plt.imshow(img)
    plt.axis('off')  # Hide the axis for cleaner visualization
    plt.title('EPS Image Display')
    plt.show()


# Example usage:
plot_overlap_xvg('/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/PCA/AMBER_CHARMM_comp/AMBER_CHARMM_overlap.xvg')
plot_eps('/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/PCA/AMBER_CHARMM_comp/AMBER_CHARMM_PIXMAP.eps')