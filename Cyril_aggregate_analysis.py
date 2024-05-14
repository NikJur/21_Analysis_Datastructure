from collections import Counter
from cycler import cycler
import gc
import glob
import os
import MDAnalysis as mda
from tqdm.notebook import tqdm
import itertools

import gromacs.formats
import networkx as nx
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
import pickle as pkl
import re
import seaborn as sns
import shutil
import sparse
import string
# import scipy.sparse
from scipy import stats
import sys

# parallelising mda
import multiprocessing as mp
from multiprocessing import Pool
from functools import partial

# MDA
from MDAnalysis.analysis.leaflet import LeafletFinder
from MDAnalysis.analysis import rdf
from MDAnalysis.analysis import distances

import matplotlib.cm as cm
from matplotlib.colors import ListedColormap
from matplotlib.ticker import MultipleLocator, AutoMinorLocator
import matplotlib.ticker as ticker

import nglview as nv

# import pylipid_func_kinetics as pylip_kin


I_BEADS_PEP = 54

# fx to determine how many beads in ag1 are in contact with beads in ag2 (distance between atom pairs smaller than cutoff)
def which_neighbours_quick(
        frame_index: int,
        ag1: mda.core.groups.AtomGroup,
        ag1_idx: str,
        ag2: mda.core.groups.AtomGroup,
        f_cutoff: float,
):
    # index the trajectory to set it to the frame_index frame
    ag1.universe.trajectory[frame_index]
    # get the box dimensions for the current frame
    box = ag1.universe.dimensions
    ag2_around_ag1 = ag2.select_atoms(f"around {f_cutoff} global (index {ag1_idx})")
    set_res = set(ag2_around_ag1.fragments) - set(ag1.fragments)
    set_res = {int(float(f"{ag[0].index / I_BEADS_PEP}")) for ag in set_res}
    # return sorted set
    return sorted(set_res)


for f_cutoff in tqdm([F_CUTOFF_LOWER, F_CUTOFF_UPPER]):
    print(f"Calculating which peptides are in contact with which other peptides with cutoff {f_cutoff}")

    # get smallest distance between each peptide and other peptides
    for s_dir_sim, s_dir_res in tqdm(d_dir_sim_dir_res.items()):
        s_res = f"which_neighbours_pep_skip_{i_skip_total}_cutoff_{f_cutoff}.pkl"
        s_p_res = os.path.join(s_dir_res, s_res)
        if os.path.exists(s_p_res):
            continue

        XTC = os.path.join(s_dir_sim, s_xtc)
        TPR = os.path.join(s_dir_sim, s_tpr)
        u = load_universe(TPR, XTC)
        n_frames = u.trajectory.n_frames
        l_frames = np.arange(n_frames)[::i_skip_analysis]
        len_l_frames = len(l_frames)

        # select fragments in u that are peptides
        ag_peptides = u.select_atoms("protein")
        l_ag_peptides = list(ag_peptides.fragments)
        n_pep = len(l_ag_peptides)

        # select membrane and get leaflets
        mem = u.select_atoms(d_ag_sel_names["d_mda"]["mem"])
        mem_head = mem.select_atoms(d_ag_sel_names["d_mda"]["mem_head"])
        mem_tail = mem.select_atoms(d_ag_sel_names["d_mda"]["mem_tail"])

        # prefill empty pd dataframe
        df = pd.DataFrame(index=l_frames, columns=list(range(n_pep)))
        for i, ag_peptide in tqdm(enumerate(l_ag_peptides)):
            ag1_idx = " ".join([str(i) for i in ag_peptide.indices])
            run_per_frame = partial(
                which_neighbours_quick,
                ag1=ag_peptide,
                ag1_idx=ag1_idx,
                ag2=ag_peptides,
                f_cutoff=f_cutoff,
            )
            with Pool(n_processes) as worker_pool:
                res = worker_pool.map(run_per_frame, l_frames)
                df[i] = res
        # throw away first frame, making sure that the number of columns of result array is divisible by the number of concatenated xtcs
        # if (df.shape[0] - 1 % I_XTC_CAT) == 0:
        #     df = df[1:]
        # transform pd.df into pl.df -> skipping for now bc would take too long to learn # df = pl.DataFrame(df)
        # print first frame
        print(df.iloc[0])
        df.to_pickle(s_p_res)