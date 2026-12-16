## execute with this script:
## Execute script : 
## sbatch --account <your_account> permutation_job.sh

import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import numpy as np
import random
from scipy import stats
import polars as pl
import parselmouth
import numpy as np
from statsmodels.stats.proportion import proportions_ztest
import pandas as pd
import numpy as np
from statsmodels.stats.proportion import proportions_ztest
from concurrent.futures import ProcessPoolExecutor, as_completed
from itertools import product

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.stats.rates import test_poisson_2indep
import glob
import os
import logging
import random
import uuid
import traceback
import os

def poisson_rates(nb_real_clusters, nb_artificial_clusters, nb_chorus_vocalisations, nb_artificially_created_control_vocalisations):
    count1 = nb_real_clusters
    exposure1 = nb_chorus_vocalisations

    count2 = nb_artificial_clusters
    exposure2 = nb_artificially_created_control_vocalisations

    # Wald, Score, or exact methods can be used
    test_stat, p_value = test_poisson_2indep(count1, exposure1,
                                            count2, exposure2,
                                            method='wald')
    return test_stat, p_value

def process_params(params):
    """Process a single combination of (min_duration, threshold)."""
    min_duration, threshold, target_cts = params

    print("Starting processing", min_duration, threshold, target_cts, flush=True)

    #define target name
    target_csv = target_path_indiv_csvs+"dur_"+str(min_duration)+ "_thresh_"+str(threshold)+ "_target_cts_" +str(target_cts)+".csv"

    #check if file exists already:
    #if os.path.exists(target_csv):
    #    print("File exists, continuing")
    #    return 
    
    # 1) Copy the original data to avoid modifying in place
    df = all_cts_df.reset_index()

    # 2) Sort by group columns and time (important to ensure consecutive rows are in chronological order)
    df.sort_values(by=["dyad", "unique_id", "condition", "time"], inplace=True)

    #2.1) Shift cts time series to see if they are in sync if a specific target level
    df["cts"] = [abs(x - target_cts) for x in df["cts"].values]
    
    # 3) Define a boolean column for "in sync"
    df["in_sync"] = df["cts"] < threshold

    # 4) Calculate durations of each sample:
    df["time_next"] = df.groupby(["dyad", "unique_id", "condition"])["time"].shift(-1)
    df["duration_s"] = df["time_next"] - df["time"]
    df["duration_s"] = df["duration_s"].fillna(0)

    # 5) Identify clusters of consecutive in_sync rows.
    cols = ["dyad", "unique_id", "condition", "in_sync", "time_next", "time", "duration_s"]
    df = df.groupby(["dyad", "unique_id", "condition"], group_keys=False)[cols].apply(compute_clusters)

    # 6) Filter to keep only rows in sync
    df_in_sync = df[df["in_sync"]]

    # 7) Group by cluster_id to find each cluster’s total duration.
    df_clusters = (
        df_in_sync
        .groupby(["dyad", "unique_id", "condition", "cluster_id"], as_index=False)
        .agg({
            "time": "min",        
            "time_next": "max",   
            "duration_s": "sum"   
        })
        .rename(columns={
            "time": "cluster_start_s",
            "time_next": "cluster_end_s",
            "duration_s": "cluster_duration_s"
        })
    )

    # Add a useful column for unique cluster identification
    df_clusters["unique_cluster_id"] = df_clusters["unique_id"].astype(str) + "_" + df_clusters["cluster_id"].astype(str)

    df_analysis = df_clusters.copy()

    # Exclude clusters with a duration less than min_duration
    df_analysis = df_analysis.loc[df_analysis["cluster_duration_s"] > min_duration]

    # Select chorus and control vocalisations
    chorus_df = df_analysis.loc[df_analysis["condition"] == "chorus"]
    control_df = df_analysis.loc[df_analysis["condition"] == "control"]

    #Get mean cluster durations
    chorus_cluster_mean_dur  = chorus_df["cluster_duration_s"].mean()
    control_cluster_mean_dur = control_df["cluster_duration_s"].mean()

    #Get mean durations
    chorus_cluster_sum_dur  = chorus_df["cluster_duration_s"].sum()
    control_cluster_sum_dur = control_df["cluster_duration_s"].sum()

    #Get sum of durations
    nb_real_clusters = len(np.unique(chorus_df["unique_cluster_id"]))
    nb_artificial_clusters = len(np.unique(control_df["unique_cluster_id"]))

    #Get length of calls

    #Poisson rates
    poisson_t, poisson_p = poisson_rates(nb_real_clusters, nb_artificial_clusters, nb_chorus_vocalisations, nb_artificially_created_control_vocalisations)
    
    # Create the results DataFrame for this parameter pair
    aux_df = pd.DataFrame({
        "nb_real_clusters": [nb_real_clusters],
        "nb_artificial_clusters": [nb_artificial_clusters],
        "min_duration": [min_duration],
        "threshold": [threshold],
        "poisson_t": [poisson_t],
        "poisson_p": [poisson_p],
        "target_cts": [target_cts],
        "nb_chorus_vocalisations": [nb_chorus_vocalisations],
        "nb_artificially_created_control_vocalisations": [nb_artificially_created_control_vocalisations],
        "chorus_cluster_mean_dur": [chorus_cluster_mean_dur],
        "control_cluster_mean_dur": [control_cluster_mean_dur],
        "chorus_cluster_sum_dur": [chorus_cluster_sum_dur],
        "control_cluster_sum_dur": [control_cluster_sum_dur],

    })

    #Write results
    aux_df.to_csv(target_csv)

    #Print end
    print("Finished analysing parameter : ",min_duration, threshold, target_cts, flush=True)
    #return aux_df

# Generate lists of parameter values
def generate_target_cts_np(start, stop, step):
    return np.arange(start, stop + step, step).tolist()

def generate_thresholds_np(start, stop, step):
    return np.arange(start, stop + step, step).tolist()

def generate_min_durations_np(start, stop, step):
    return np.arange(start, stop + step/2, step).round(5).tolist()

def compute_clusters(sub_df):
    # sub_df is the subset for one (dyad, unique_id, condition)
    # We want a running ID that increments each time we go from False to True

    in_sync_array = sub_df["in_sync"].values
    # We'll create an array for cluster_id with the same length
    cluster_id = np.zeros(len(in_sync_array), dtype=float)
    cluster_id[:] = np.nan  # default to NaN

    current_cluster = 0
    is_currently_in_sync = False

    for i, is_sync in enumerate(in_sync_array):
        if is_sync:
            if not is_currently_in_sync:
                # We are transitioning from False -> True, start a new cluster
                current_cluster += 1
                is_currently_in_sync = True
            cluster_id[i] = current_cluster
        else:
            # If it's False, no cluster
            is_currently_in_sync = False
            # cluster_id remains NaN
            pass

    # Add cluster_id to the sub_df
    sub_df["cluster_id"] = cluster_id
    return sub_df

def permute_condition_df(all_cts_df, nb_chorus_vocalisations, nb_artificially_created_control_vocalisations):
    condition_list = ["chorus" for i in range(nb_chorus_vocalisations)] + ["control" for i in range(nb_artificially_created_control_vocalisations)]
    random.shuffle(condition_list)

    dfs = []
    for cpt, (ind, df) in enumerate(all_cts_df.groupby("unique_id")):
        df["condition"] = [condition_list[cpt] for i in range(len(df))]
        dfs.append(df)

    permuted_df = pd.concat(dfs)
    return permuted_df
    
def init_worker(global_df, global_nb_chorus, global_nb_control, global_target_path_indiv_csvs):
    """Initializer function for the worker processes.
       It sets global variables that can be used inside process_params.
    """
    global all_cts_df, nb_chorus_vocalisations, nb_artificially_created_control_vocalisations, target_path_indiv_csvs
    all_cts_df                = global_df
    nb_chorus_vocalisations   = global_nb_chorus
    nb_artificially_created_control_vocalisations = global_nb_control
    target_path_indiv_csvs = global_target_path_indiv_csvs

def chunkify(lst, chunk_size):
    """
    Yield successive chunk_size-sized chunks from lst.
    """
    for i in range(0, len(lst), chunk_size):
        yield lst[i:i + chunk_size]


if __name__ == "__main__":
    #--------------------------------------------------
    # Parallel computation parameters ------------------
    # Customize the batch size depending on your memory / CPU limits:
    BATCH_SIZE = 32  # e.g., process 1000 combinations at a time
    # Also adjust the number of workers to the cores allocated by Slurm
    MAX_WORKERS = 32
    nb_permutations = 1000

    base_path_indiv_csvs = "../data/permutation/individual_csvs_with_durations_pitch_accuracy_control/"

    #Create folder for results
    os.makedirs(base_path_indiv_csvs, exist_ok=True)

    #--------------------------------------------------
    # 1) Import and organize data
    #--------------------------------------------------
    #Choose one of these three datasets to perform the permutations on.
    #csv_file_name = "../data/all_cts_df_leader_follower.csv"
    #csv_file_name = "../data/all_cts_df.csv"
    csv_file_name = "../data/all_cts_df_leader_follower_pitch_accuracy_control_analysis.csv"

    all_cts_df = pd.read_csv(csv_file_name)

    print("Imported all_cts_df with columns : "+str(len(all_cts_df)))

    chorus_df = all_cts_df.loc[all_cts_df["condition"]=="chorus"]
    control_df = all_cts_df.loc[all_cts_df["condition"]=="control"]

    nb_chorus_vocalisations = len(np.unique(chorus_df["unique_id"]))
    nb_artificially_created_control_vocalisations = len(np.unique(control_df["unique_id"]))

    print("Number of real chorus vocalisations in the database:"  , nb_chorus_vocalisations)
    print("Number of artificially created control vocalisations:" , nb_artificially_created_control_vocalisations)

    #--------------------------------------------------
    # Generate parameters
    #--------------------------------------------------
    thresholds    = generate_thresholds_np(start=5,   stop=150, step=1)
    min_durations = generate_min_durations_np(start=0.01, stop=0.02,   step=0.01)
    target_cts    = [0]

    # Use this for target CTS analysis
    #thresholds    = generate_thresholds_np(start=5, stop=70, step=5)
    #min_durations = generate_min_durations_np(start=0.01, stop=0.03, step=0.01)
    #target_cts    = generate_target_cts_np(start=0, stop=2200, step=10)


    # Create all parameter combinations as a list of tuples.
    param_combinations = list(product(min_durations, thresholds, target_cts))
    print(f"Total parameter combinations: {len(param_combinations)}")

    random.shuffle(param_combinations)
    
    #Logs
    # Configure logging to include the timestamp, log level, and message
    logging.basicConfig(
    level=logging.ERROR,  # Set to ERROR to capture exception details
    format='%(asctime)s - %(levelname)s - %(message)s',
    handlers=[
        logging.FileHandler("process_errors.log"),  # Log to a file
        logging.StreamHandler()  # Also log to the console
    ])


    #--------------------------------------------------
    # Batch processing
    #--------------------------------------------------
    results_list = []
    for permutation in range(nb_permutations):
        print("--- STARTING Permutation : " + str(permutation))
        all_cts_df = permute_condition_df(all_cts_df, nb_chorus_vocalisations, nb_artificially_created_control_vocalisations)
        my_uuid = uuid.uuid4()
        uuid_str = str(my_uuid)
        target_path_indiv_csvs = base_path_indiv_csvs + uuid_str + "/"
        os.makedirs(target_path_indiv_csvs, exist_ok=True)

        if len(glob.glob("../data/permutation/permutation_statistics_*.csv")) >= nb_permutations:
            print("Already generated all permutations")
            continue

        # Break param_combinations into smaller chunks
        for batch_index, chunk in enumerate(chunkify(param_combinations, BATCH_SIZE)):
            print(f"Processing batch {batch_index} with {len(chunk)} parameter combinations...")

            # Create a ProcessPoolExecutor for each chunk
            with ProcessPoolExecutor(
                max_workers=MAX_WORKERS,
                initializer=init_worker,
                initargs=(all_cts_df,
                        nb_chorus_vocalisations,
                        nb_artificially_created_control_vocalisations, target_path_indiv_csvs)
            ) as executor:

                # Submit tasks for this chunk
                futures = {executor.submit(process_params, params): params for params in chunk}

                # Collect results
                for future in as_completed(futures):
                    try:
                        results_list.append(future.result())
                    except Exception as exc:
                        logging.error(
                            f"Parameter pair {futures[future]} generated an exception: {exc}",
                            exc_info=True
                        )
                        traceback.print_exc()

        #--------------------------------------------------
        # 4) Combine all results
        #--------------------------------------------------
        # Get a list of all CSV files in the directory
        csv_files = glob.glob(target_path_indiv_csvs+"*.csv")

        # Create an empty list to store each DataFrame
        dataframes = []

        # Loop over the list of CSV files
        for file in csv_files:
            df = pd.read_csv(file)
            dataframes.append(df)
            os.remove(file)

        # Concatenate all DataFrames into one
        combined_df = pd.concat(dataframes, ignore_index=True)

        # Optionally, save the combined DataFrame to a new CSV file
        combined_df.to_csv("../data/permutation/permutation_statistics_"+uuid_str+".csv", index=False)