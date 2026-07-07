#Execute in Parallel
from joblib import Parallel, delayed          # pip install joblib
import multiprocessing as mp
import pandas as pd
import numpy as np
from tslearn.metrics import dtw_path
import matplotlib.pyplot as plt
from scipy import stats
import os  
from statsmodels.tsa.stattools import acf # For determining AR order / Theiler window
import seaborn as sns
import pingouin as pg

# ------ Normalise DTW
def dtw_distance_normalised(x, y):
    """
    Compute DTW distance and two normalised versions.

    Parameters
    ----------
    x, y : 1-D numpy arrays (float)

    Returns
    -------
    dist_raw         : DTW distance returned by tslearn
    dist_per_pathlen : distance divided by the length of the warping path
    dist_per_seriesN : distance divided by the original series length
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)

    # Get warping path and distance
    path, dist_raw = dtw_path(x, y)        # `path` is a list of (i, j) index pairs

    path_len = len(path)                   # can be > len(x) because of repeats
    series_len = (len(x) + len(y))/2

    dist_per_pathlen = dist_raw / path_len if path_len else np.nan
    dist_per_seriesN = dist_raw / series_len if series_len else np.nan

    return dist_raw, dist_per_pathlen, dist_per_seriesN

# ------ General Helpers
def hz_to_cents(f, f_ref):
    """Convert a frequency array f (Hz) to cents
       relative to reference f_ref (Hz). Handles potential log(0) issues."""
    f = np.maximum(f, np.finfo(float).eps)
    f_ref = np.maximum(f_ref, np.finfo(float).eps)
    return 1200 * np.log2(f / f_ref)

fisher_z = lambda r: np.arctanh(np.clip(r, -1 + np.finfo(float).eps,1 - np.finfo(float).eps))

def _process_group_dtw_only(call_group_id, howl_df, lag_corr_window=40, verbose=False, output_plot_dir="plots/leader_follower/for_mi/", plot_diagnostics=True):
    """
    Worker that does *everything* you had inside the for-loop for a single
    call_group_id.  Returns:
        * result_entry   – dict with the MI/DTW metrics
        * aux_lags_df    – DataFrame of lag-corr values (may be empty)
    """
    indivs = np.unique(howl_df["individual"])
    if len(indivs) < 2:
        if verbose:
            print("returning None because : len(indivs) < 2")
        return None       # skip – not enough individuals

    ind1, ind2 = indivs[:2]
    rec_id_val = str(np.unique(howl_df["rec_id"])[0])
    unique_id_val = str(np.unique(howl_df["unique_id"])[0])

    # -------- prepare paired contours ---------------------------------
    aux1_df = (
        howl_df[howl_df["individual"] == ind1][["time", "freq"]]
        .set_index("time")
        .rename(columns={"freq": ind1})
    )
    aux2_df = (
        howl_df[howl_df["individual"] == ind2][["time", "freq"]]
        .set_index("time")
        .rename(columns={"freq": ind2})
    )
    df_aux = (
        aux1_df.merge(aux2_df, on="time", how="inner").dropna()
    )
    if len(df_aux) < max(2 * lag_corr_window, 20):
        if verbose:
            print("returning None because : len(df_aux) < max(2 * lag_corr_window, 20) len(df_aux) is :" + str(len(df_aux)))
        return None        # skip – too short after cleaning

    X_hz, y_hz = df_aux[ind1].values, df_aux[ind2].values
    all_freqs = np.concatenate([X_hz[X_hz > 0], y_hz[y_hz > 0]])
    if len(all_freqs) == 0:
        if verbose:
            print("returning None because : len(all_freqs) == 0")
        return None
    f_ref = np.exp(np.mean(np.log(all_freqs)))
    X_cents = hz_to_cents(X_hz, f_ref)
    y_cents = hz_to_cents(y_hz, f_ref)

    if plot_diagnostics:
        plt.figure()
        plt.plot(df_aux.index, X_cents, label=f'{ind1} Cents')
        plt.plot(df_aux.index, y_cents, label=f'{ind2} Cents')
        plt.title(f'Pitch Contours (Cents) - {call_group_id}')
        plt.xlabel('Time')
        plt.ylabel('Pitch (cents)')
        plt.legend()
        plt.savefig(os.path.join(output_plot_dir, str(call_group_id) + "_cents.pdf")) # Ensure call_group_id is string for path
        plt.close()  

    # -------- DTW only overlap ---------------------------------------------------
    dist_raw, dtw_norm_path, dtw_norm_len = dtw_distance_normalised(
                                                X_cents.astype(float),
                                                y_cents.astype(float))


    # -------- package results -----------------------------------------
    result_entry = {
        "call_group_id"      : str(call_group_id),
        "unique_id"          : str(unique_id_val),
        "rec_id"             : rec_id_val,
        "ind1"               : str(ind1),
        "ind2"               : str(ind2),
        "n_samples_overlap"  : len(X_cents),
        "dtw_dist"           : dist_raw,
        "dtw_norm_path"      : dtw_norm_path,
        "dtw_norm_len"       : dtw_norm_len,
        "complete_calls_dtw_dist"           : dist_raw,
        "complete_calls_dtw_norm_path"      : dtw_norm_path,
        "complete_calls_dtw_norm_len"       : dtw_norm_len,
    }

    return result_entry

# ----------------------------------------------------------------------
# 2.  Top-level parallel wrapper ---------------------------------------
# ----------------------------------------------------------------------
def compute_synchrony_parallel(df, group_col="unique_id", n_jobs=None, plot_diagnostics=False):
    """
    Parallel replacement for your original `compute_synchrony`.

    Parameters
    ----------
    df        : pandas DataFrame – the full dataset
    group_col : str             – column that identifies call_group_id
    n_jobs    : int or None     – workers; None = all logical CPUs

    Returns
    -------
    chorus_lags_df_final, chorus_mi_df_final – same as before
    """
    df_analysis = df.copy()
    df_analysis.loc[df_analysis['freq'] <= 0, 'freq'] = np.nan

    groups = list(df_analysis.groupby(group_col))

    # choose number of workers
    if n_jobs is None:
        n_jobs = mp.cpu_count()     # all available CPUs

    processed = Parallel(n_jobs=n_jobs, backend="loky", verbose=1)(
        delayed(_process_group_dtw_only)(gid, gdf, plot_diagnostics=plot_diagnostics) for gid, gdf in groups
    )

    # pull out results, drop the None’s
    dtw_results  = [r for r in processed if r is not None]

    chorus_dtw_df_final  = pd.DataFrame(dtw_results)
    return chorus_dtw_df_final

# ----------------------------------------------------------------------
# 3.  PLOT -------------------------------------------------------------
# ----------------------------------------------------------------------
def plot_comparison(measure, df_analysis, x_var="condition", grouping_var="dyad", perform_test=True, name_tag= "_method_7", save_pdf=False):
    # Create the base plot for individual data points and lines
    plt.figure(figsize=(3, 4))
    ax = sns.pointplot(
        x=x_var, 
        y=measure, 
        hue=grouping_var, 
        data=df_analysis, 
        palette="dark",  # Original palette for clarity before adjusting
        dodge=False,     # Avoids shifting
        markers="o",     # Add circular markers for points
        linestyles="-",  # Solid lines between points
        ax=None
    )

    # Adjust line and marker colors to black and set transparency
    for line in ax.lines:
        line.set_color("black")  # Set all lines to black
        line.set_alpha(0.2)      # Adjust transparency for lines
    for marker in ax.collections:  # Markers are in `collections`
        marker.set_color("black")  # Set marker color to black
        marker.set_alpha(0.2)      # Adjust transparency for markers

    # Overlay the bar plot
    sns.barplot(
        x=x_var, 
        y=measure, 
        data=df_analysis, 
        capsize=0.2, 
        ax=ax
    )

    # Bring the pointplot lines and markers to the front by setting a high zorder
    for line in ax.lines:
        line.set_zorder(10)
    for marker in ax.collections:
        marker.set_zorder(11)

    # Remove the legend created by pointplot
    ax.legend_.remove()
    sns.despine()

    plt.xlabel("Condition")
    plt.ylabel(measure)
    if save_pdf:
        plt.savefig("plots/"+measure+"_chorus_vs_control"+name_tag+".pdf", bbox_inches='tight')

    #Compute statistics:
    if  perform_test:
        single = df_analysis.loc[df_analysis["condition"] == "control"][measure].values
        chorus = df_analysis.loc[df_analysis["condition"] == "chorus"][measure].values
        stats.ttest_rel(single, chorus)
        print("-----T-test result ----- ", measure)
        print(pg.ttest(single, chorus, paired=True))