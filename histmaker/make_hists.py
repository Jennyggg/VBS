import argparse
import getpass
import logging
import os
import subprocess
import sys
import json
import numpy as np
import uproot
from tqdm import tqdm
import json
import fill_utils
import hist_defs

with open("../data/lumi.json","r") as f_lumi:
    lumi_years = json.load(f_lumi)


def makeParser(parser=None):
    if parser is None:
        parser = argparse.ArgumentParser(description="Famous Submitter")

    parser.add_argument("-o", "--output", type=str, help="output tag", required=True)
    parser.add_argument(
        "-dataset",
        "--dataset",
        type=str,
        default=None,
        help="sample name.",
        required=False,
    )
    parser.add_argument(
        "-t",
        "--tag",
        type=str,
        default="",
        help="ntuples production tag",
        required=False,
    )
    parser.add_argument("--files", type=str, nargs='*', help="Use specific input file(s)")
    parser.add_argument(
        "--xrootd",
        type=int,
        default=0,
        help="Local data or xrdcp from hadoop (default=False)",
    )
    parser.add_argument("-e", "--era", type=str, help="era", required=True)
    parser.add_argument("--isMC", type=int, help="Is this MC or data", required=True)
    parser.add_argument("--isSignal", type=int, help="Is this signal simulation", required=True)
    parser.add_argument(
        "--doSyst",
        type=int,
        default=0,
        help="Run systematic up and down variations in additional to the nominal.",
    )
    parser.add_argument(
        "--doRegions", type=int, default=0, help="make plots for each region"
    )
    parser.add_argument(
        "--blind", type=int, default=1, help="Blind the data (default=True)"
    )
    parser.add_argument(
        "--redirector",
        type=str,
        default="root://cmseos.fnal.gov/",
        help="xrootd redirector (default: root://cmseos.fnal.gov/)",
        required=False,
    )
    parser.add_argument(
        "--saveDir",
        type=str,
        default=f"test_hists",
        help="Use specific output directory.",
        required=False,
    )
    parser.add_argument(
        "--maxFiles",
        type=int,
        default=-1,
        help="Maximum number of files to process (default=None, all files)",
        required=False,
    )
    return parser


def plot_systematic(df, metadata, config, syst, options, output, cutflow={}):
    # we might modify this for systematics, so make a copy
    config = config.copy()

    # prepare new event weight
    if options.isMC:
        df["event_weight"] = df["genweight"].to_numpy()
    else:
        df["event_weight"] = np.ones(df.shape[0])

    # TODO: Determine the systematic uncertainty on the variable syst, and multiply df["event_weight"] with the systematic weights
    # Pileup, parton shower, JER, JES, trigger SF, other MC to data corrections

    for label_out, config_out in config.items():
        # rename output method if we have applied a systematic
        if len(syst) > 0:
            label_out = label_out + "_" + syst

        hist_defs.initialize_histograms(output, label_out, options, config_out)
        # prepare the DataFrame for plotting: blind, selections, new variables
        df_plot = fill_utils.prepare_DataFrame(
            df.copy(),
            config_out,
            label_out,
            isMC=options.isMC,
            blind=options.blind,
            cutflow=cutflow,
            output=output,
        )
        if df_plot is None:
            continue
        fill_utils.auto_fill(
            df_plot,
            output,
            config_out,
            label_out,
            isMC=options.isMC,
            do_regions=options.doRegions,
        )

def main():
    parser = makeParser()
    options = parser.parse_args()

    logging.basicConfig(level=logging.INFO)

    config = {
            "Default": {
                "input_method": "",
                "selections":[]
                },
            "Inclusive": {
                "input_method": "Inclusive",
                "method_var": "dijet_mass",
                "selections": [["dijet_mass", ">", 0]]
                },
            "InclusiveMuon":{
                "input_method": "Inclusive",
                "method_var": "topMuon_pt",
                "selections": [["n_tight_muons", ">", 0], ["n_tight_electrons", "==", 0]]
                },
            "InclusiveElectron":{
                "input_method": "Inclusive",
                "method_var": "topElectron_pt",
                "selections": [["n_tight_electrons", ">", 0], ["n_tight_muons", "==", 0]]
                },
            "ResolvedJets":{
                "input_method": "Resolved",
                "method_var": "W_from_resolvedJets_cosThetaStar",
                "selections": [["W_from_resolvedJets_cosThetaStar", ">", -1], ["W_from_resolvedJets_cosThetaStar", "<", 1]]
                },
            }
    # variables that will be filled
    nfailed = 0
    ntotal = 0
    total_gensumweight = 0
    xsection = 1
    lumi = 1
    output = {"labels": []}
    cutflow = {}
    # get list of files
    if options.files:
        files = options.files
        # Add optons for getting files in a directory of storage element
    else:
        print("No files are given")
        return
    if options.maxFiles > 0:
        files = files[: options.maxFiles]
    files = [f for f in files if ".hdf5" in f]
    ntotal = len(files)
    if ntotal == 0:
        logging.error("No files found, exiting.")
        sys.exit(1)

    ### Plotting loop ################################################################################################

    logging.info("Setup ready, filling histograms now.")
    dataset = options.dataset
    for ifile in tqdm(files):
        # get the file
        df, metadata = fill_utils.open_ntuple(
            ifile, redirector=options.redirector, xrootd=options.xrootd
        )
        logging.debug(f"Opened file {ifile}")
        # check if file is corrupted
        if type(df) == int:
            nfailed += 1
            logging.debug(f"File {ifile} is corrupted, skipping.")
            continue

        # check sample consistency
        if metadata != 0 and "sample" in metadata.keys():
            if (
                dataset is None
            ):  # we did not pass in any sample, and this is the first file
                dataset = metadata["sample"]
            elif (
                metadata["sample"] == "X"
            ):  # default option for ntuplemaker, when not run properly specifying which sample. Ignore this.
                pass
            else:  # if we already have a sample, check it matches the metadata of the first file or what we passed in
                assert (
                   dataset  == metadata["sample"]
                ), "This script should only run on one sample at a time. Found {} in metadata, and passed sample {}".format(
                    metadata["sample"], dataset
                )
        if metadata != 0 and "physics_process" in metadata.keys():
            physics_process = metadata["physics_process"]

        # update the gensumweight
        logging.info(f"metadata? {metadata}")
        logging.info(f"gensumweight {metadata['gensumweight']}")
        if options.isMC and metadata != 0:
            logging.debug("Updating gensumweight.")
            total_gensumweight += metadata["gensumweight"]

        # update the cutflows
        if metadata != 0 and any(["cutflow" in k for k in metadata.keys()]):
            logging.debug("Updating cutflows.")
            for k, v in metadata.items():
                if "cutflow" in k:
                    if k not in cutflow.keys():
                        cutflow[k] = v
                    else:
                        cutflow[k] += v

        # check if any events passed the selections
        if "empty" in list(df.keys()):
            logging.debug("No events passed the selections, skipping.")
            continue
        if df.shape[0] == 0:
            logging.debug("No events in file, skipping.")
            continue

        # define which systematics to loop over
        sys_loop = []
        if options.isMC and options.doSyst:
            sys_loop = []
            #TODO: replace this with the systematic uncertainties

        logging.debug("Running nominal histograms.")
        plot_systematic(df, metadata, config, "", options, output, cutflow)

        for syst in sys_loop:
            logging.debug(f"Running systematic {syst}")
            plot_systematic(df, metadata, config, syst, options, output, cutflow)

        # remove file at the end of loop
        if options.xrootd:
            logging.debug(f"Removing file {ifile}")
            fill_utils.close_ntuple(ifile)

    if nfailed > 0:
        logging.warning("Number of files that failed to be read: " + str(nfailed))

    ### Post-processing stuff ########################################################################################

    # not needed anymore
    output.pop("labels")

    logging.info("Applying symmetric systematics and normalization.")

    # store whether sample is signal
    isSignal = options.isSignal
    logging.debug("Is signal: " + str(isSignal))

    # apply normalization to samples
    if options.isMC:
        logging.info(f"Found total_gensumweight {total_gensumweight}.")
        xsection = fill_utils.getXSection(dataset, failOnKeyError=True)
        logging.info(f"Found cross section: {xsection}.")
        lumi = lumi_years[options.era]
        logging.info(f"Found lumi: {lumi}.")

        normalization = xsection * lumi / total_gensumweight

        logging.info(f"Applying normalization: {normalization}.")
        output = fill_utils.apply_normalization(output, normalization)
        cutflow = fill_utils.apply_normalization(cutflow, normalization)

    # form metadata
    metadata = {
        "ntuple_tag": options.tag,
        "isMC": int(options.isMC),
        "signal": int(isSignal),
        "era": options.era,
        "sample": dataset,
        "physics_process": physics_process,
        "xsec": float(xsection),
        "gensumweight": float(total_gensumweight),
        "lumi": float(lumi),
        "nfiles": ntotal,
        "nfailed": nfailed,
    }

    if cutflow is not {}:
        for k, v in cutflow.items():
            metadata[k] = v
    ### Write output #################################################################################################

    # write histograms and metadata to a root or pkl file
    outFile = options.saveDir + "/" + dataset + "_" + options.output + ".root"
    logging.info("Saving outputs to " + outFile)
    with uproot.recreate(outFile) as froot:
        # write out metadata
        for k, m in metadata.items():
            froot[f"metadata/{k}"] = str(m)
        # write out histograms
        for h, hist in output.items():
            froot[h] = hist


if __name__ == "__main__":
    main()

