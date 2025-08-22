import logging
import math
import os
import sys
import json
import hist
import hist.intervals
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
import sympy
import uproot
from sympy import diff, sqrt, symbols

sys.path.append("..")
from histmaker import fill_utils

default_colors = {
        "TT": mcolors.to_rgba("olive"),
        "WtoLNu-2Jets": mcolors.to_rgba("slateblue"),
        "DYto2L-2Jets": mcolors.to_rgba("darkturquoise"),
        "VBS_WV": mcolors.to_rgba("red"),
        "VBS_WZ": mcolors.to_rgba("magenta")
        }

default_labels = {
        "TT": r"$t\bar{t}$",
        "WtoLNu-2Jets": r"$W(l\nu)$+jets",
        "DYto2L-2Jets": r"$Z(ll)$+jets",
        "VBS_WV": "VBS WV",
        "VBS_ZV": "VBS ZV"
        }

with open("../data/lumi.json","r") as f_lumi:
    lumi_years = json.load(f_lumi)

def getColor(sample):
    if sample in default_colors.keys():
        return default_colors[sample]
    if "WtoLNu2J" in sample:
        return default_colors["WtoLNu2J"]
    elif "DYto2L-2Jets" in sample:
        return default_colors["DYto2L-2Jets"]
    else:
        return None

def getColors(samples):
    colors = []
    for sample in samples:
        colors.append(getColor(sample))
    return colors

def getLabel(sample):
    if sample in default_labels.keys():
        return default_labels[sample]
    if "WtoLNu2J" in sample:
        return default_labels["WtoLNu2J"]
    elif "DYto2L-2Jets" in sample:
        return default_labels["DYto2L-2Jets"]
    else:
        return None

def getLabels(samples):
    labels = []
    for sample in samples:
        labels.append(getLabel(sample))
    return labels

def lumiLabel(year):
    if year in ["2022","2022EE","2023","2024"]:
        return round(lumi_years[year]/1000,1)
    elif year == "all":
        return round((lumi_years["2022"]+lumi_years["2022EE"]+lumi_years["2023"]+lumi_years["2024"])/1000,1)
    else:
        raise Exception(f"Luminosity not found in year {year}")

def getHistLists(histDir, physics_process):
    hists = []
    files = os.listdir(f"{histDir}/{physics_process}/")
    for file in files:
        result_path = f"{histDir}/{physics_process}/{file}"
        hists.append(result_path)
    return hists

def openroot(infile_name):
    _plots = {}
    _metadata = {}
    _infile = uproot.open(infile_name)
    for k in _infile.keys():
        if "metadata" == k.split(";")[0]:
            for kk in _infile[k].keys():
                _metadata[kk.split(";")[0]] = _infile[k][kk].title()
        elif "metadata" not in k:
            _plots[k.split(";")[0]] = _infile[k].to_hist()
    return _plots, _metadata

def loader(
        inDir,
        year = "2023",
        physics_process = "WtoLNu2J"
        ):
    output = {}
    infile_names = getHistLists(f"{inDir}/{year}",physics_process)
    for infile_name in infile_names:
        if not os.path.isfile(infile_name):
            print("Warning: ",infile_name, " does not exist")
        elif ".root" not in infile_name:
            continue
        file_hists, file_metadata = openroot(infile_name)
        era = file_metadata["era"]
        lumi = file_metadata["lumi"]
        for key in file_hists.keys():
            if key in output.keys():
                output[key] += file_hists[key]
            else:
                output[key] = file_hists[key].copy()
    return output

def plot1d(h, ax, label, color="default", lw=1):
    if color == "default":
        color = default_colors[label]

    y, x = h.to_numpy()
    e = np.sqrt(h.variances())
    x = x[:-1]

    # ax.step(x[:-1],values, label=label, color=color, lw=lw)
    ax.errorbar(
        x, y, yerr=e, label=label, lw=lw, color=color, fmt="", drawstyle="steps-mid"
    )
    ax.set_xlabel(h.axes[0].label)
    ax.set_ylabel("Events")


def plot1d_stack(hlist, ax, labels, colors, density=False):
    hep.histplot(
            hlist,
            label=labels,
            density=density,
            stack=True,
            histtype="fill",
            color=colors,
            ax=ax,
    )

def plot1d_non_stack(hlist, ax, labels, colors, density=False):
    hep.histplot(
            hlist,
            label=labels,
            density=density,
            stack=False,
            histtype="step",
            color=colors,
            ax=ax,
    )

def rebin_piecewise(h_in, bins):
    if len(h_in.shape) != 1:
        raise Exception("Only 1D hists supported for now")
    z_vals, z_vars = [], []
    for iBin in range(len(bins) - 1):
        bin_lo = bins[iBin] * 1.0j
        bin_hi = bins[iBin + 1] * 1.0j
        h_fragment = h_in[bin_lo:bin_hi]
        z_vals.append(h_fragment.sum().value)
        z_vars.append(h_fragment.sum().variance)
    h_out = hist.Hist(
        hist.axis.Variable(bins, label=h_in.axes[0].label, name=h_in.axes[0].name),
        storage=hist.storage.Weight(),
        label=h_in.axes[0].label,
    )
    h_out[:] = np.stack([z_vals, z_vars], axis=-1)
    return h_out


def make_figure_1d(h_dic_list, physics_processes, var,year,isSignal = None,plotDir = "./", bins = "default", xrange="default", yrange="default", plot_label=None, log=True):
    fig = plt.figure(figsize = (8,6))
    plt.subplots_adjust(bottom=0.15, left=0.17)
    ax1 = plt.subplot2grid((1, 1), (0, 0), rowspan=1)
    hlist = []
    for h_dic in h_dic_list:
        if bins == "default":
            hlist.append(h_dic[var])
        else:
            hlist.append(rebin_piecewise(h_dic[var],bins))
    if isSignal is None:
        plot1d_stack(hlist,ax1,getLabels(physics_processes),getColors(physics_processes),density=False)
    else:
        print(len(isSignal),len(hlist),len(physics_processes))
        if len(isSignal) != len(hlist) or len(isSignal) != len(physics_processes):
            raise Exception("Length of isSignal, the histogram list and the physics processes list are not the same")
        else:
            hlist_stack = [hlist[ih] for ih in range(len(hlist)) if not isSignal[ih]]
            physics_processes_stack = [physics_processes[ih] for ih in range(len(physics_processes)) if not isSignal[ih]]
            plot1d_stack(hlist_stack,ax1,getLabels(physics_processes_stack),getColors(physics_processes_stack),density=False)
            hlist_no_stack = [hlist[ih] for ih in range(len(hlist)) if isSignal[ih]]
            physics_processes_no_stack = [physics_processes[ih] for ih in range(len(physics_processes)) if isSignal[ih]]
            plot1d_non_stack(hlist_no_stack,ax1,getLabels(physics_processes_no_stack),getColors(physics_processes_no_stack),density=False)
    if log:
        ax1.set_yscale("log")
    ax1.set_ylabel("Events", y=1, ha="right")
    ax1.legend(loc="upper left", bbox_to_anchor=(1.02, 1))
    if yrange != "default":
        ax1.set_ylim(yrange[0], yrange[1])
    if xrange != "default":
        ax1.set_xlim(xrange[0], xrange[1])
    hep.cms.label(data = False,lumi=lumiLabel(year), ax=ax1,com=13.6)
    figure_name = f"{plotDir}/{var}.png" if plot_label is None else f"{plotDir}/{var}_{plot_label}.png"
    plt.savefig(figure_name, dpi=300, bbox_inches='tight')


def check_proxy(time_min=100):
    """
    Checks for existence of proxy with at least time_min
    left on it.
    If it's inactive or below time_min, it will regenerate
    it with 140 hours.
    """
    home_base = os.environ["HOME"]
    proxy_base = f"x509up_u{os.getuid()}"
    proxy_copy = os.path.join(home_base, proxy_base)
    regenerate_proxy = False
    if not os.path.isfile(proxy_copy):
        logging.warning("--- proxy file does not exist")
        regenerate_proxy = True
    else:
        lifetime = subprocess.check_output(
            ["voms-proxy-info", "--file", proxy_copy, "--timeleft"]
        )
        lifetime = float(lifetime)
        lifetime = lifetime / (60 * 60)
        if lifetime < time_min:
            logging.warning("--- proxy has expired !")
            regenerate_proxy = True

    if regenerate_proxy:
        redone_proxy = False
        while not redone_proxy:
            status = os.system("voms-proxy-init -voms cms --hours=140")
            lifetime = 140
            if os.WEXITSTATUS(status) == 0:
                redone_proxy = True

    return lifetime
