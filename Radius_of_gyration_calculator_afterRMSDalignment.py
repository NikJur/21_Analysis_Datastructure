import os
import MDAnalysis as mda
from MDAnalysis.analysis.base import AnalysisBase
from MDAnalysis.analysis import align
import numpy as np
import pandas as pd
import RMSF_visualizer
import RMSD_calculator
import matplotlib.pyplot as plt

def radgyr(atomgroup, masses, total_mass=None):
    # coordinates change for each frame
    coordinates = atomgroup.positions
    center_of_mass = atomgroup.center_of_mass()

    # get squared distance from center
    ri_sq = (coordinates-center_of_mass)**2
    # sum the unweighted positions
    sq = np.sum(ri_sq, axis=1)
    sq_x = np.sum(ri_sq[:,[1,2]], axis=1) # sum over y and z
    sq_y = np.sum(ri_sq[:,[0,2]], axis=1) # sum over x and z
    sq_z = np.sum(ri_sq[:,[0,1]], axis=1) # sum over x and y

    # make into array
    sq_rs = np.array([sq, sq_x, sq_y, sq_z])

    # weight positions
    rog_sq = np.sum(masses*sq_rs, axis=1)/total_mass
    # square root and return
    return np.sqrt(rog_sq)

class RadiusOfGyration2(AnalysisBase):  # subclass AnalysisBase

    def __init__(self, atomgroup, verbose=True):
        """
        Set up the initial analysis parameters.
        """
        # must first run AnalysisBase.__init__ and pass the trajectory
        trajectory = atomgroup.universe.trajectory
        super(RadiusOfGyration2, self).__init__(trajectory,
                                               verbose=verbose)
        # set atomgroup as a property for access in other methods
        self.atomgroup = atomgroup
        # we can calculate masses now because they do not depend
        # on the trajectory frame.
        self.masses = self.atomgroup.masses
        self.total_mass = np.sum(self.masses)

    def _prepare(self):
        """
        Create array of zeroes as a placeholder for results.
        This is run before we begin looping over the trajectory.
        """
        # This must go here, instead of __init__, because
        # it depends on the number of frames specified in run().
        self.results = np.zeros((self.n_frames, 6))
        # We put in 6 columns: 1 for the frame index,
        # 1 for the time, 4 for the radii of gyration

    def _single_frame(self):
        """
        This function is called for every frame that we choose
        in run().
        """
        # call our earlier function
        rogs = radgyr(self.atomgroup, self.masses,
                      total_mass=self.total_mass)
        # save it into self.results
        self.results[self._frame_index, 2:] = rogs
        # the current timestep of the trajectory is self._ts
        self.results[self._frame_index, 0] = self._ts.frame
        # the actual trajectory is at self._trajectory
        self.results[self._frame_index, 1] = self._trajectory.time

    def _conclude(self):
        """
        Finish up by calculating an average and transforming our
        results into a DataFrame.
        """
        # by now self.result is fully populated
        self.average = np.mean(self.results[:, 2:], axis=0)
        columns = ['Frame', 'Time (ps)', 'Radius of Gyration',
                   'Radius of Gyration (x-axis)',
                   'Radius of Gyration (y-axis)',
                   'Radius of Gyration (z-axis)',]
        self.df = pd.DataFrame(self.results, columns=columns)

def comp_and_plot_rad_of_gyration(input_xtc, reference_pdb, destination_root_path):
    '''
    Computes the radius of gyration (average, x, y, and z direction) and plots them in Angstrom, against nanoseconds.
    Radius of Gyration is computed on the backbone(!) of the protein structure.
    '''
    input_pdb = RMSD_calculator.pdb_file_from_xtc_name(input_xtc)
    print("change to xtc but backbone.pdb")
    input_pdb = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/20_AMBER/Take_1/RbsB_backbone.pdb"
    xtc_directory = os.path.dirname(input_xtc)  # Directory where the XTC file is located
    output_directory = os.path.join(xtc_directory, "RoG_results_afterRMSDalignment")  # Directory to save RoG.dat files

    # Create the output directory if it doesn't exist
    if not os.path.exists(output_directory):
        os.makedirs(output_directory)

    # Load your trajectory and atom group
    u = mda.Universe(input_pdb, input_xtc)
    ref_u = mda.Universe(reference_pdb)

    directory_path = os.path.dirname(input_xtc)     # Get the directory path from the file path
    number_proteins = RMSD_calculator.calulate_number_proteins_by_chains(u, input_xtc)
    chain_labels = RMSF_visualizer.read_protein_names(file_path=directory_path, last_folder_name="")

    # Align the trajectory to the reference structure
    # for ts in u.trajectory:
    align.alignto(u, ref_u, select='(backbone or name BB)')  # Use backbone atoms for alignment

    # Iterate through each protein chain
    for protein_index in range(number_proteins):
        # Select atoms belonging to the current protein chain
        chain_id = chr(protein_index + 65)  # Convert index to character ('A' for 0, 'B' for 1, and so on)
        atomgroup = u.select_atoms(f"chainID {chain_id} and (backbone or name BB)")

        # Use the chain_name_part to get the protein name from chain_labels dictionary
        protein_name = f'{chain_labels["chain_labels"].get(chain_id, chain_id)}'


        # Instantiate the RadiusOfGyration2 class
        rog_analysis = RadiusOfGyration2(atomgroup)
        # Run the analysis on the trajectory
        rog_analysis.run()

        # Convert picoseconds to nanoseconds (1 ps = 0.001 ns) and adds it as a column at beginning
        rog_analysis.df.insert(1, 'Time (ns)', rog_analysis.df['Time (ps)'] * 0.001)

        ## Saving the data
        output_file = os.path.join(output_directory, f'{chain_id}_RoG_afterRMSD_alignment.dat')
        with open(output_file, 'w') as f:
            for rog in rog_analysis.df['Radius of Gyration']:
                f.write(f'{rog}\n')

    ## Plotting
        fig, ax = plt.subplots(figsize=(16, 6))   # Set the figure size (adjust the width as needed)
        ax = rog_analysis.df.plot(x='Time (ns)', y=rog_analysis.df.columns[3:], ax=ax)
        ax.set_title(f'Radius of Gyration Over Time for {protein_name}')
        ax.set_ylabel('Radius of gyration (Å)')
        #increase dots per inch for higher resolution
        dpi = 300
        RMSF_visualizer.get_save_path_and_save_plot_in_new_folder(plt, rootpath=destination_root_path,
                                                                  rmsf_results_path=directory_path,
                                                                  plot_destination_root=destination_root_path,
                                                                  plot_name=f"radius_of_gyration_{protein_name}",
                                                                  folder_name="radius_of_gyration_afterRMSDalignment", dpi=dpi)


# Example usage
if __name__ == "__main__":
    input_xtc = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/20_AMBER/Take_1/RbsB_backbone_fitted.xtc"
    destination_root_path = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure"
    backbone = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/20_AMBER/Take_1/RbsB_backbone.pdb"
    comp_and_plot_rad_of_gyration(input_xtc=input_xtc, reference_pdb=backbone, destination_root_path=destination_root_path)