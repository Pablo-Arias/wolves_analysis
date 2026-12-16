# Introduction

This repository contains all the code to analyse the data and generate the figures of the publication "Precise Pitch Matching in Wolf Howling", by Pablo Arias-Sarah1,2,3,+,\*, Sarah Vlasitz4, 5, +, Friederike Range5, W. Tecumseh Fitch4.

(1) School of Psychology and Neuroscience, University of Glasgow, 62 Hillhead St, G12 8QB Glasgow, UK 
(2) Lund University Cognitive Science, Helgonavägen 3, 223 62 Lund, Sweden 
(3) Univ. Grenoble Alpes, Univ. Savoie Mont Blanc, CNRS, LPNC, Grenoble, France
(4) Department of Behavioral and Cognitive Biology, University of Vienna, 1030 Vienna, Austria. 
(5) Domestication Lab, Konrad Lorenz Institute of Ethology Department of Interdisciplinary Life Sciences University of Veterinary Medicine Vienna, Savoyenstraße 1a, A-1160 Vienna, Austria

+co-first authors; \*Corresponding author

# Content

In this repository you will find several ipython notebook repositories, which will enable you to reproduce the analyses contained in the paper.

To execute these, you will need to download the data from : https://archive.org/details/wolves_shared_data_202612 (wolves_shared_data.zip, 124 MB). Unzip it and put the three folders inside `shared_data/` at the root of the repository:

- `data/` : the database of pitch contours (`all_data_df.csv`), the artificial vocalisations of the same-individual control (`single_together_df_unison_analysis.csv`), the results of the permutations run on the HPC cluster (`from_server/`) and the tables used by the R scripts.
- `text_data/` : the raw pitch contours (one txt file per contour), used by the notebook "Create DataBase with all howls".
- `audio/` : the recordings shown in the figures of the paper (Figure 3, Figure S7, Figure S8, Figure S9), used by the notebooks "Spectrogram and pitch contours" and "Pitch extraction accuracy". These notebooks skip the recordings that are not shared.

The largest intermediate files (`all_cts_df*.csv`, `leader_follower_method.csv`, `method_transposition.csv`) are not shared: the notebooks 4, 5 and 6 create them again (a few minutes each).

Then execute these scripts:

- 1- Create DataBase with all howls : This notebook prepares the data for analysis
- 2- Descriptive statistics : This python notebook computes the descriptive measures and their figures (Figure 1, Figure S6). The statistics are in R_scripts/descriptive_statistics.R: run the notebook up to the tables, then the R script, then the rest of the notebook
- 3- Spectrogram and pitch contours : This notebook generates the spectrograms presented in the paper.
- 4- Unison Analysis - Main method for paper - Dataset 1 : This python notebook performs the unison analysis with the same-individual control (Figure 2-C and 2-E, Figure 3). The section that creates the artificial vocalisations is random and is not needed to reproduce the paper: the notebook explains where to start from.
- 5- Unison Analysis - Leader_follower_dynamics - Data set 2 : This python notebook performs the unison analysis with the leader–follower control, which relies on defining leaders and followers (Figure 2-D and 2-F, Figure 4).
- 6- Unison Analysis - Transposition method : This python notebook performs the transposition analysis presented in the paper (Figure 5, Figure S11).
- 7- control_analysis_pitch_accuracy : Unison analysis with the leader–follower control, with ±25 cents of noise added to one contour of each vocalisation (Figure S10)
- 8 - Identity Analysis : Replicates the identity analysis in the paper (Figure 2-A and 2-B, Table S7)
- 9- Pitch extraction accuracy : Compares our manual contours with Praat on solo howls (Figure S8) and plots the zoomed spectrograms of Figure S9

# Permutations
Although it is not needed to replicate all the results and analyses, this repository also has a set of scripts to re-perform the permutations to perform maximum statistics, which can be executed in HPC clusters running SLURM, as these run much faster if run in parallel. These scripts are in the scripts_for_permutations folder. There, you will find two analyse_howls.py and analyse_howls_job.sh as well as permutation_job.sh, permutation_for_max_statistics.py. In the code, you can choose one of these three datasets to perform the permutations on :

```
csv_file_name = "../data/all_cts_df.csv" # Same-individual control
csv_file_name = "../data/all_cts_df_leader_follower.csv" # Leader–follower control
csv_file_name = "../data/all_cts_df_leader_follower_pitch_accuracy_control_analysis.csv" # control accuracy dataset
```

These scripts will generate all permutations inside : "base_path_indiv_csvs", where then they can be read by the different notebooks.

# R scripts
The repository also contains the R scripts to perform the statistical tests. These can be found inside the R_scripts folder.

- descriptive_statistics : Linear mixed models chorus vs solo for the eight descriptive measures (Table S5, Table S6)
- time_in_unison : Binomial GLMMs of the time in unison at 15 cents, natural vs artificial choruses (tables written by the notebooks 4 and 5)
- identity_analysis : Contains the statistics for the identity analysis (Figure 2-A and 2-B, Table S7)
- dtw_real_and_artificial : Contains the statistics of the distance between contours (DTW), natural vs artificial choruses (Figure 2-E and 2-F). Run it once per control : `Rscript dtw_real_and_artificial.R main_method` and `Rscript dtw_real_and_artificial.R method_leader_follower`