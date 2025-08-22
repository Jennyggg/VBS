import json
import logging
import os
import subprocess
import sys
from collections import defaultdict
from copy import deepcopy

import awkward as ak
import numpy as np
import pandas as pd
import vector

def h5load(ifile: str, label: str):
    """
    Load a pandas DataFrame from a HDF5 file, including metadata.
    Nota bene: metadata is unstable, we have found that using pandas==1.4.1 and pytables==3.7.0 works.
    """
    try:
        with pd.HDFStore(ifile, "r") as store:
            try:
                data = store[label]
                metadata = store.get_storer(label).attrs.metadata
                return data, metadata

            except KeyError:
                logging.warning("No key", label, ifile)
                return 0, 0
    except BaseException:
        logging.warning("Some error occurred", ifile)
        return 0, 0

def open_ntuple(
    ifile: str, redirector: str = "root://cmseos.fnal.gov/", xrootd: bool = False
):
    """
    Open a ntuple, either locally or on xrootd.
    """
    if not xrootd and "root://" not in ifile:
        return h5load(ifile, "vars")
    else:
        if "root://" in ifile:
            xrd_file = ifile
        else:
            xrd_file = redirector + ifile
        just_file = ifile.split("/")[-1].split(".")[0]
        os.system(f"xrdcp -s {xrd_file} {just_file}.hdf5")
        return h5load(just_file + ".hdf5", "vars")

def getXSection(
    dataset: str, path: str = "../data/", failOnKeyError: bool = True
) -> float:
    xsection = 1
    xsec_file = f"{path}/xsections.json"
    with open(xsec_file) as file:
        MC_xsecs = json.load(file)
        try:
            xsection *= MC_xsecs[dataset]
        except KeyError:
            logging.warning(
                f"WARNING: I did not find the xsection for {dataset} in {xsec_file}. Check the dataset name and the relevant yaml file."
            )
            if failOnKeyError:
                raise KeyError(f"Could not find xsection for {dataset} in {xsec_file}")
            else:
                return 1

    return xsection



def close_ntuple(ifile: str) -> None:
    """
    Delete the ntuple after it has been copied over via xrootd (see open_ntuple).
    """
    just_file = ifile.split("/")[-1].split(".")[0]
    os.system(f"rm {just_file}.hdf5")


def format_selection(selection: str, df: pd.DataFrame) -> list:
    """
    Format a selection string into a list of the form [attribute, operator, value].
    Converts value to a float, if needed.
    Checks if the attribute exists in the DataFrame.
    :return list: [attribute, operator, value]
    """
    if (
        type(selection) is str
    ):  # converts "attribute operator value" to ["attribute", "operator", "value"] to pass to make_selection()
        selection = selection.split(" ")
    if (
        selection[0] not in df.keys() and "deltaPhi" not in selection[0] and "deltaEta" not in selection[0]
    ):  # error out if variable doesn't exist in the DataFrame
        raise Exception(
            f"Trying to apply a cut on a variable {selection[0]} that does not exist in the DataFrame"
        )
    if type(selection[2]) is str and is_number(selection[2]):
        selection[2] = float(
            selection[2]
        )  # convert to float if the value to cut on is a number

    return selection

def cal_variable(df: pd.DataFrame, variable: str):
    if "deltaPhi" in variable:
        phi1 = variable.split("deltaPhi(")[1].split(',')[0].replace(' ','')
        phi2 = variable.split("deltaPhi(")[1].split(',')[1].split(')')[0].replace(' ','')
        return np.pi-np.absolute(np.absolute(df[phi1]-df[phi2])-np.pi)
    elif "deltaEta" in variable:
        eta1 = variable.split("deltaEta(")[1].split(',')[0].replace(' ','')
        eta2 = variable.split("deltaEta(")[1].split(',')[1].split(')')[0].replace(' ','')
        return np.absolute(df[eta1]-df[eta2])
    else:
        return df[variable]

def make_selection(
    df: pd.DataFrame, variable: str, operator: str, value, apply: bool = True
) -> pd.DataFrame:
    """
    Apply a selection on DataFrame df based on on the df column'variable'
    using the 'operator' and 'value' passed as arguments to the function.
    Returns the resulting DataFrame after the operation is applied.

    df: input dataframe.
    variable: df column.
    operator: see code below.
    value: value to cut variable on using operator.
    apply: toggles whether the selection is applied to the dataframe, or
    whether a list of booleans is returned matching the indices that
    passed and failed the selection.
    """

    if operator in ["greater than", "gt", ">"]:
        if apply:
            return df.loc[(cal_variable(df,variable) > value)]
        else:
            return cal_variable(df,variable) > value
    if operator in ["greater than or equal to", ">="]:
        if apply:
            return df.loc[(cal_variable(df,variable) >= value)]
        else:
            return cal_variable(df,variable) >= value
    elif operator in ["less than", "lt", "<"]:
        if apply:
            return df.loc[(cal_variable(df,variable) < value)]
        else:
            return cal_variable(df,variable) < value
    elif operator in ["less than or equal to", "<="]:
        if apply:
            return df.loc[(cal_variable(df,variable) <= value)]
        else:
            return cal_variable(df,variable) <= value
    elif operator in ["equal to", "eq", "=="]:
        if apply:
            return df.loc[(cal_variable(df,variable) == value)]
        else:
            return cal_variable(df,variable) == value
    else:
        raise Exception("Couldn't find operator requested " + operator)


def apply_scaling_weights(
    df,
    scaling_weights,
):
    df["event_weight"] *= ratio
    return df

def prepare_DataFrame(
    df: pd.DataFrame,
    config: dict,
    label_out: str,
    blind: bool = True,
    isMC: bool = False,
    cutflow: dict = {},
    output: dict = {},
) -> pd.DataFrame:
    """
    Applies blinding, selections, and makes new variables.

    INPUTS:
        df: input file DataFrame.
        config:  dictionary of definitions of ABCD regions, signal region, event selections.
        label_out: label associated with the output (e.g. "ISRRemoval"), as keys in
                   the config dictionary.
        sys: str of systematic being applied.

    OUTPUT: df: input DataFrame prepared for plotting
    """

    # 1. keep only events that passed this method, if any defined
    if config.get("method_var"):
        if config["method_var"] not in df.columns:
            return None
        # N.B.: this is the pandas-suggested way to do this, changing it gives performance warnings
        df = df[(~df[config["method_var"]].isnull())].copy()

    # 2. blind
    if blind and not isMC:
        df = blind_DataFrame(df, label_out, config["SR"])
        if "SR2" in config.keys():
            df = blind_DataFrame(df, label_out, config["SR2"])

    # 3. make new variables
    if "new_variables" in config.keys():
        for var in config["new_variables"]:
            try:
                df = make_new_variable(df, var[0], var[1], *var[2])
            except KeyError as e:
                logging.warning(
                    f"Could not make new variable {var[0]} because of KeyError: {e}"
                )
    if "selections" in config.keys():

        # store number of events passing using the event weights into the cutflow dict (this is redundant since the last cutflow value from ntuplemaker already exists)
        cutflow_label = "cutflow_histmaker_total"
        if cutflow_label in cutflow.keys():
            cutflow[cutflow_label] += np.sum(df["event_weight"])
        else:
            cutflow[cutflow_label] = np.sum(df["event_weight"])

        # make n-1 plots
        for i, isel in enumerate(config["selections"]):
            isel = format_selection(isel, df)

            # if the histogram is already initialized for this variable, make the N-1 histogram
            histName = isel[0] + "_" + label_out
            if histName not in output.keys():
                continue

            n1HistName = (
                isel[0]
                + "_noCut_"
                + isel[0]
                + "_"
                + isel[1]
                + "_"
                + str(isel[2])
                + "_"
                + label_out
            )
            if n1HistName not in output.keys():
                output[n1HistName] = output[histName].copy()

            # apply all but the ith selection
            mask = ~df[config["method_var"]].isnull()
            for j, jsel in enumerate(config["selections"]):
                if j == i:
                    continue
                jsel = format_selection(jsel, df)
                jmask = make_selection(df, jsel[0], jsel[1], jsel[2], apply=False)
                mask = mask & jmask

            assert len(mask) == df.shape[0]
            output[n1HistName].fill(df[mask][isel[0]], weight=df[mask]["event_weight"])

        # now, apply selections
        for isel, sel in enumerate(config["selections"]):
            sel = format_selection(sel, df)
            df = make_selection(df, sel[0], sel[1], sel[2], apply=True)

            # store number of events passing using the event weights into the cutflow dict
            cutflow_label = (
                "cutflow_" + sel[0] + "_" + sel[1] + "_" + str(sel[2]) + "_" + label_out
            )
            if cutflow_label in cutflow.keys():
                cutflow[cutflow_label] += np.sum(df["event_weight"])
            else:
                cutflow[cutflow_label] = np.sum(df["event_weight"])

    return df

def is_number(s: str) -> bool:
    try:
        float(s)
        return True
    except ValueError:
        return False


def make_new_variable(
    df: pd.DataFrame, name: str, function: callable, *columns: list
) -> pd.DataFrame:
    """
    Make a new column in the DataFrame df by applying the function to the columns
    passed as *columns. The new column will be named 'name'.
    """

    df[name] = function(*[df[col] for col in columns])
    return df

def fill_ND_distributions(df, output, label_out, input_method):
    """
    Fill all N>1 dimensional histograms.
    To do, we expect that they are named as follows:
    ND_var1_vs_var2_vs_var3_vs_..._vs_varNth_label_out
    Where var1, var2, ..., var N are the variables to be plotted in each dimension,
    and N is an integer greater than 1.
    """

    keys = list(output.keys())
    keys_NDhists = [k for k in keys if "_vs_" in k and k.endswith(label_out)]
    df_keys = list(df.keys())

    for key in keys_NDhists:

        nd_hist_name = key[3 : -(len(label_out) + 1)]  # cut out "ND_" and output label
        variables = nd_hist_name.split("_vs_")

        # skip histograms if there is a variable is not in the dataframe
        # if the input method is not in the variable name, add it
        skip = False
        for ivar, var in enumerate(variables):
            if var not in df_keys:
                var += "_" + input_method
                if var not in df_keys:
                    skip = True
                variables[ivar] = var
        if skip:
            continue

        output[key].fill(*[df[var] for var in variables], weight=df["event_weight"])

def auto_fill(
    df: pd.DataFrame,
    output: dict,
    config: dict,
    label_out: str,
    isMC: bool = False,
    do_regions: bool = False,
) -> None:
    input_method = config["input_method"]
    #####################################################################################
    # ---- Fill Histograms
    # Automatically fills all histograms that are declared in the output dict.
    #####################################################################################

    # 1. fill the distributions as they are saved in the dataframes
    # 1a. fill event wide variables
    event_plot_labels = [
                key for key in df.keys() if key + "_" + label_out in list(output.keys())
                ]
    for plot in event_plot_labels:
        output[plot + "_" + label_out].fill(df[plot], weight=df["event_weight"])

    # 1b. fill method variables
    method_plot_labels = [
            key
            for key in df.keys()
            if key.replace(input_method, label_out) in list(output.keys())
            and key.endswith(input_method)
            ]
    for plot in method_plot_labels:
        output[plot.replace(input_method, label_out)].fill(
            df[plot], weight=df["event_weight"]
        )

    # 2. fill some ND distributions
    fill_ND_distributions(df, output, label_out, input_method)

    # 3. divide the dfs by region
    if do_regions:
        # Add definitions of SR and CRs with make_selection, then filter the dataframe with the selections and add the plots with output[PLOT].fill(df_filtered, weight)
        print("not implemented yet")

def apply_normalization(plots: dict, norm: float) -> dict:
    if norm > 0.0:
        for plot in list(plots.keys()):
            plots[plot] = plots[plot] * norm
    else:
        logging.warning("Norm is 0, not applying normalization.")
    return plots

def blind_DataFrame(df: pd.DataFrame, label_out: str, SR: list) -> pd.DataFrame:
    """
    Blind a DataFrame df by removing events that pass the signal region SR definition.
    Expects a SR defined as a list of lists,
    e.g. SR = [["SUEP_S1_CL", ">=", 0.5], ["SUEP_nconst_CL", ">=", 70]],
    """
    if len(SR) != 2:
        sys.exit(
            label_out
            + """: Make sure you have correctly defined your signal region.
            For now we only support a two-variable SR, because of the way
            this function was written. Exiting."""
        )
    df = df.loc[
        ~(
            make_selection(df, SR[0][0], SR[0][1], SR[0][2], apply=False)
            & make_selection(df, SR[1][0], SR[1][1], SR[1][2], apply=False)
        )
    ]
    return df


