#! /usr/bin/python

#
# Description:
# ================================================================
# Time-stamp: "2024-03-14 11:13:38 trottar"
# ================================================================
#
# Author:  Richard L. Trotta III <trotta@cua.edu>
#
# Copyright (c) trottar
#

##################################################################################################################################################

# Import relevant packages
import uproot as up
import numpy as np
import root_numpy as rnp
import ROOT
import scipy
import scipy.integrate as integrate
from scipy.integrate import quad
import matplotlib.pyplot as plt
from collections import defaultdict
import sys, math, os, subprocess
from array import array
from ROOT import TCanvas, TH1D, TH2D, gStyle, gPad, TPaveText, TArc, TGraphPolar, TFile, TLegend, TMultiGraph, TLine
from ROOT import kBlack, kCyan, kRed, kGreen, kMagenta
from functools import reduce

################################################################################################################################################
'''
ltsep package import and pathing definitions
'''

# Import package for cuts
from ltsep import Root

lt=Root(os.path.realpath(__file__),"Plot_LTSep")

# Add this to all files for more dynamic pathing
USER=lt.USER # Grab user info for file finding
HOST=lt.HOST
REPLAYPATH=lt.REPLAYPATH
UTILPATH=lt.UTILPATH
LTANAPATH=lt.LTANAPATH
ANATYPE=lt.ANATYPE
OUTPATH=lt.OUTPATH

##################################################################################################################################################

def calculate_ratio(kin_type, phiset, yieldDict):

    dict_lst = []
    data_nested_dict = yieldDict["binned_DATA"][phiset][kin_type]
    simc_nested_dict = yieldDict["binned_SIMC"][phiset][kin_type]
    data_key_tuples = list(data_nested_dict)
    simc_key_tuples = list(simc_nested_dict)
    # Sort data and simc t/phi bins to match 
    data_key_tuples = sorted(data_key_tuples, key=lambda x: (x[0], x[1]))    
    simc_key_tuples = sorted(simc_key_tuples, key=lambda x: (x[0], x[1]))
    for data_key_tuple,simc_key_tuple in zip(data_key_tuples,simc_key_tuples):
        i = data_key_tuple[0] # t bin
        j = data_key_tuple[1] # phi bin
        # Fill histogram
        data_entry = data_nested_dict[data_key_tuple]
        simc_entry = simc_nested_dict[simc_key_tuple]
        yield_data = data_entry[kin_type]
        yield_simc = simc_entry[kin_type]
        yield_err_data = data_entry["{}_err".format(kin_type)]
        yield_err_simc = simc_entry["{}_err".format(kin_type)]
        #print("\nYield_data: {}".format(yield_data))
        #print("Yield_simc: {}".format(yield_simc))
        try:
            ratio = yield_data/yield_simc
            # Calculate ratio error in quadrature (absolute error)
            #ratio_err = np.sqrt((yield_err_data/yield_data)**2+(yield_err_simc/yield_simc)**2)*ratio
            # Matching formatting from average_ratio.f
            ratio_err = (yield_err_data/yield_simc)**2
            ratio_err += ((ratio/yield_simc)**2)*(yield_err_simc**2)
            ratio_err = np.sqrt(ratio_err)
        except ZeroDivisionError:
            ratio = 0.0
            ratio_err = 0.0
        if not math.isfinite(ratio):
            ratio = 0.0
            ratio_err = 0.0
        print("Ratio for t-bin {} phi-bin {}: {:.3e} +/- {:.3e}".format(i+1, j+1, ratio, ratio_err))
        dict_lst.append((i, j, ratio, ratio_err))
    
    # Group the tuples by the first two elements using defaultdict
    groups = defaultdict(list)
    for tup in dict_lst:
        key = (tup[0], tup[1])
        groups[key] = {
            "ratio".format(kin_type) : tup[2],
            "ratio_err".format(kin_type) : tup[3],
        }            
            
    return groups

def find_ratio(histlist, inpDict, yieldDict):

    from background_config import resolve_joint_d_selection
    if resolve_joint_d_selection(inpDict)["estimator"]=="joint_d":
        from joint_d_statistics import common_covariance
        result={"t_bins":histlist[0]["t_bins"],"phi_bins":histlist[0]["phi_bins"]}
        for hist in histlist:
            selected=hist.get("_joint_d_selected_yields")
            if not selected: raise ValueError("selected source-aware ratio payload missing")
            a=selected["arrays"];groups={}
            for ti in range(len(hist["t_bins"])-1):
                data=a[f"t{ti}_nominal_1.0_yield"][:-1];mc=a[f"t{ti}_original_reference"][:-1]
                good=np.isfinite(data)&np.isfinite(mc)&(mc>0)
                ids=np.flatnonzero(good)
                if not len(ids): continue
                draws=a[f"t{ti}_U5_data_reference_draws"][:,ids]
                ratio_draws=np.divide(draws[:,:,0],draws[:,:,1],out=np.full(draws.shape[:2],np.nan),where=draws[:,:,1]>0)
                covariance=common_covariance(ratio_draws,[int(j) for j in ids])
                for k,j in enumerate(ids):
                    groups[(ti,int(j))]={"ratio":float(data[j]/mc[j]),"ratio_err":float(np.sqrt(covariance["covariance"][k,k])),
                        "estimator":"joint_d","uncertainty_scope":"joint U5 numerator/denominator realizations once"}
            result[hist["phi_setting"]]={"ratio":groups}
        return {"binned":result}

    for hist in histlist:
        t_bins = hist["t_bins"]
        phi_bins = hist["phi_bins"]

    ratioDict = {
        "t_bins" : t_bins,
        "phi_bins" : phi_bins
    }

    # Loop through histlist and update yieldDict
    for hist in histlist:
        print("\n\n")
        print("-"*25)
        print("-"*25)
        print("Finding ratios for {}...".format(hist["phi_setting"]))
        print("-"*25)
        print("-"*25)
        ratioDict[hist["phi_setting"]] = {}
        ratioDict[hist["phi_setting"]]["ratio"] = calculate_ratio("yield", hist["phi_setting"], yieldDict)
            
    return {"binned" : ratioDict}
