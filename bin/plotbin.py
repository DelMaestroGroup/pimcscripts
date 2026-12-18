#!/usr/bin/env python
# plotbin.py
# Chris Herdman
# 12.03.2012
# 
# Plot binning analysis for raw MC data
import numpy as np

import argparse
import pimcscripts.pimchelp as pimchelp
import pimcscripts.MCstat as MCstat
from pimcscripts.description import get_desc

# -----------------------------------------------------------------------------
# Begin Main Program 
# -----------------------------------------------------------------------------
def main(): 
    
    # setup the command line parser options 
    parser = argparse.ArgumentParser(description='Plot binning analysis for \
                                            MC Data for Scalar Estimators.')
    parser.add_argument('fileNames', help='Scalar estimator files', nargs='+')
    parser.add_argument('--estimator','-e', help='A list of estimator names \
                                            that are to be plotted.', type=str)
    parser.add_argument('--skip','-s', help='Number of measurements to be \
                        skipped in the binning analysis.', type=int, default=0)
    parser.add_argument('--scale', help='Option to compare binning results \
                        for different parameters', action='store_true')
    parser.add_argument('--savefig', help='Save the figures (disables displaying)', action='store_true')
    args = parser.parse_args()
    
    fileNames = args.fileNames
    scale = args.scale
    savefig = args.savefig

    if savefig:
        import time
        import matplotlib
        matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    numFiles = len(fileNames)
    yLong = get_desc().estimatorLongName.get(args.estimator, args.estimator)
    deltas = []
    for fileName in fileNames:
        headers = pimchelp.getHeadersDict(fileName)
        if args.estimator not in headers:
            parser.error(f"Need to specify one of {', '.join(headers)} for {fileName}")
        data = np.loadtxt(fileName, usecols=headers[args.estimator], ndmin=1)[args.skip:]
        if len(data) < 32:
            parser.error(f"Need at least 32 measurements after skipping in {fileName}")
        deltas.append(MCstat.bin(data)[:, 0])
    
    # ============================================================================
    # Figure 1 : Error vs. bin level
    # ============================================================================
    plt.figure(1)
    
    colors = ["#688EAF", "#FC991D", "#7DEB74", "#FA6781", "#8B981D", "#BB7548", 
            "#AD8FE4", "#96E4AA", "#D669B0", "#E1C947", "#A78200", "#7C9FE4", 
            "#957DA6", "#75BF38", "#C3B059", "#51C17A", "#79AEBB", "#2790AC", 
            "#688ECE", "#749DB7"]
    for i in range(3):
        colors += colors
    
    if numFiles > 1:
        if scale:
            for m,delta in enumerate(deltas):
                plt.plot(delta,marker='s',markersize=4,\
                         linestyle='-',linewidth=1.0,color=colors[m],\
                         markeredgecolor=colors[m])
        else:
            # Only average levels present in every run. Missing levels are not zero.
            levels = min(map(len, deltas))
            delta_ar = np.stack([delta[:levels] for delta in deltas])
            Delta = np.average(delta_ar,0)
            dDelta = np.std(delta_ar,0)/np.sqrt(numFiles)
            plt.errorbar(np.arange(len(Delta)),Delta,dDelta,marker='s',markersize=4,\
                     linestyle='-',linewidth=1.0,color=colors[0],\
                     markeredgecolor=colors[0])
            if levels > 1:
                bin_ac = MCstat.bin_ac(Delta,dDelta)
                bin_conv = MCstat.bin_conv(Delta,dDelta)
                print('Convergence Ratio: %1.2f+/-%1.2f' %
                      (bin_conv['CF'].item(), bin_conv['dCF'].item()))
                print('autocorrelation time: %2.1f+/-%2.1f' %
                      (bin_ac['tau'].item(), bin_ac['dtau'].item()))
    else:
        delta = deltas[0]
        plt.plot(delta,marker='s',markersize=4,linestyle='-',linewidth=1.0,\
             color=colors[0],markeredgecolor=colors[0])
        if len(delta) > 1:
            print('Convergence Ratio: %1.3f' % MCstat.bin_conv(delta)['CF'].item())
            print('autocorrelation time: %3.3f' % MCstat.bin_ac(delta)['tau'].item())
    
    plt.ylabel(r"$\Delta_l$")
    plt.xlabel("$l$")
    plt.title("Bin scaling: "+yLong)
    plt.tight_layout()
    if savefig:
        plt.savefig('plotbin-{}.png'.format(int(time.time())),dpi=400,bbox_inches="tight")
        plt.savefig('plotbin-{}.svg'.format(int(time.time())),bbox_inches="tight")
    else: 
        plt.show()
# ----------------------------------------------------------------------
# ----------------------------------------------------------------------
if __name__ == "__main__": 
    main()
