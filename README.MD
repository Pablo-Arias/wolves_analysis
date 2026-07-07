# Introdction

This repository contains all the code to analyse the data and generate the figures of the publication "Wolves can howl in Unison", by Pablo Arias-Sarah1,2,3,+,\*, Sarah Vlasitz4, 5, +, Friederike Range5, W. Tecumseh Fitch4.

(1) School of Psychology and Neuroscience, University of Glasgow, 62 Hillhead St, G12 8QB Glasgow, UK 
(2) Lund University Cognitive Science, Helgonavägen 3, 223 62 Lund, Sweden 
(3) Univ. Grenoble Alpes, Univ. Savoie Mont Blanc, CNRS, LPNC, Grenoble, France
(4) Department of Behavioral and Cognitive Biology, University of Vienna, 1030 Vienna, Austria. 
(5) Domestication Lab, Konrad Lorenz Institute of Ethology Department of Interdisciplinary Life Sciences University of Veterinary Medicine Vienna, Savoyenstraße 1a, A-1160 Vienna, Austria

+co-first authors; \*Corresponding author

# Content

In this repository you will find several ipython notebook repositories, which will enable you to reproduce the analyses contained in the paper.

To execute these, you will need to download the data from : XXXXX (TODO).

Then execute these scripts:

- Create DataBase with all howls : This notebook prepares the data for analysis
- Preprocessing : This data cleans the time series and exports a cleaned time series.
- Descriptive statistics:  This python notebook replicates the descriptive statistics analyses made in the paper
- Spectrogram and pitch contours : This notebook generates the spectrograms presented in the paper.
- Unison Analysis - Main method for paper - Dataset 1 : This python notebook performs the unison analysis 1 presented in the paper.
- Unison Analysis - Leader_follower_dynamics - Data set 2 : This python notebook performs the unison analysis 2 presented in the paper, which relies on defining leaders and followers
- Unison Analysis - Transposition method:  : This python notebook performs the transposition analysis presented in the paper.
- Identity Analysis.ipynb : Replicates the identity analysis in the paper

# Permutations
Although it is not needed to replicate all the results and analyses, this repository also has a set of scripts to re-perform the permutations to perform maximum statistics, which can be executed in HPC clusters running SLURM, as these run much faster if run in parallel. These scripts are in the scripts_for_permutations folder. There, you will find two analyse_howls.py and analyse_howls_job.sh as well as permutation_job.sh, permutation_for_max_statistics.py. In the code, you can choose one of these three datasets to perform the permutations on :

```
csv_file_name = "../data/all_cts_df.csv" # Main analysis
csv_file_name = "../data/all_cts_df_leader_follower.csv" # Control analysis 2
csv_file_name = "../data/all_cts_df_leader_follower_pitch_accuracy_control_analysis.csv" # control accuracy dataset
```

These scripts will generate all permutations inside : "base_path_indiv_csvs", where then they can be read by the different notebooks.

# R scripts
The repository also contains the R scripts to perform the statsitical tests. These can be found inside the R_scripts folder.

- 
- identity_analysis : Contains the statistics for the identity analysis (Figure 2)
- dtw_real_and_artificial : Contains the statistics of the DTW similarity measures (Main paper Figure 4)