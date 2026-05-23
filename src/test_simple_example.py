
##########################################################################################
# 
# Copyright (C) 2026 Matthew Lakin, Abigail Carlson
# 
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
# 
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
# 
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.
# 
##########################################################################################

###############################################################################
# 
# Simple example for visualizing the prgress of the minimizer using a
# doubly-tethered duplex with single-stranded spacers
#
###############################################################################

from params import makeParamsDict, printParamsDict
from sgparser import *
from paper_examples import *
from speciesabstract import *
from enumerator_geometric import *
from strandgraph import *
import math
from constraintchecker_sampling import ConstraintChecker_Sampling
from constraintchecker_minimizer import ConstraintChecker_Minimizer, reconstructCoords
from regiongraph import computeAngleBetweenRegions
from structures import CartesianCoords
import sys
from timeit import default_timer as timer
import matplotlib.pyplot as plt
import numpy as np
import subprocess
from test_and_plot import *

###############################################################################

# Hide runtime warnings from the solver
import warnings
warnings.filterwarnings("ignore", category=RuntimeWarning)

###############################################################################

def compareMethods(version=None, nickAngleUpperBound=105, samplingTrials=100):

    assert version is not None
    assert version in [1,2]

    ###############################################################################
    ## GENERATE INPUT STRINGS FOR SIMPLE EXAMPLES, DEPENDING ON "VERSION" PARAMETER
    ## ALSO CHOOSE DIFFERENT NUMBER OF INTER-TETHER DISTANCES TO TEST!!!
    ###############################################################################
    if version == 1:
        # Version 1 system description
        domainLengthStr = 'longDomain spcr length 5 longDomain x length 30'
        def structureStrFn(interTetherDistanceNanoMeters):
            return f'( [[ <tether(0,0) spcr x> | <tether({interTetherDistanceNanoMeters},0) spcr x*> ]])'
        # Inter-tether distances to test
        interTetherDistancesNm = range(21) # Full test uses inter-tether distances ranging from 0 to 20 (inclusive)
    elif version == 2:
        # Version 2 system description
        domainLengthStr = 'longDomain spcr length 5 longDomain x length 20 longDomain y length 20'
        def structureStrFn(interTetherDistanceNanoMeters):
            return f'( [[ <tether(0,0) spcr y!i1 x> | <y*!i1> | <tether({interTetherDistanceNanoMeters},0) spcr x*> ]])'
        interTetherDistancesNm = range(31) # Full test uses inter-tether distances ranging from 0 to 30 (inclusive)
    else:
        assert False    

    params = makeParamsDict(NICKED_FLAG=True,                               # False or True
                            NICKEDANGLE_UPPER_BOUND = nickAngleUpperBound,  # Default is 105 degrees
                            SAMPLING_TRIALS=samplingTrials)                 # Typically 10 or 100 or 1000
    
    assert params['SS_LENGTH'] == 0.68 # Play with SS_LENGTH?

    # Initialize data containers
    samplingTimes = []
    minimizerTimes = []
    samplingResults = []
    minimizerResults = []
    samplingExtraInfos = []
    minimizerExtraInfos = []
    samplingCRNs = []
    minimizerCRNs = []

    # Seeds for creating the enumerator objects
    samplingSeed = 11
    minimizerSeed = 11
    minimizerSeed = 11

    # Actually create the enumerator objects
    samplingEnumerator = mkEnumeratorGeometric(samplingSeed, params)
    minimizerEnumerator = mkEnumeratorGeometricMinimizer(minimizerSeed, params)
    
    # Run tests for specified inter-tether distances (expressed in nm)
    for i in interTetherDistancesNm:
        print('********** interTetherDistanceNanoMeters = '+str(i)+' **********')
        (crnFromSampling, timeFromSampling, extraInfoFromSampling) = run_example(domainLengthStr, structureStrFn(i), samplingEnumerator, verbose=False)
        (crnFromMinimizer, timeFromMinimizer, extraInfoFromMinimizer) = run_example(domainLengthStr, structureStrFn(i), minimizerEnumerator, verbose=False)
        samplingTimes.append(timeFromSampling)
        minimizerTimes.append(timeFromMinimizer)
        samplingResults.append(0 if crnFromSampling.reactions == [] else 1)   # 0 = failure, 1 = success
        minimizerResults.append(0 if crnFromMinimizer.reactions == [] else 1) # 0 = failure, 1 = success
        samplingExtraInfos.append(extraInfoFromSampling)
        minimizerExtraInfos.append(extraInfoFromMinimizer) # NB: this includes all the minimizer successes and failures...
        samplingCRNs.append(crnFromSampling)
        minimizerCRNs.append(crnFromMinimizer)

    #######
    #
    # CREATE PLOT 1 - INITIAL PLOT
    #
    #######
    
    bar_width = 0.35

    fig, ax1 = plt.subplots(figsize=(12, 6))

    # Bar plots for execution time
    bars1 = ax1.bar(np.array(interTetherDistancesNm) - bar_width/2, samplingTimes, width=bar_width, label="Sampling Times", color="red")
    bars2 = ax1.bar(np.array(interTetherDistancesNm) + bar_width/2, minimizerTimes, width=bar_width, label="Minimizer Times", color="blue")
    ax1.set_xlabel("Inter-Tether Distance (nm)")
    ax1.set_ylabel("Time to Complete (sec)")
    ax1.set_title("Comparison of Time and Enumeration Results: Sampling vs Minimizer")
    ax1.set_xticks(interTetherDistancesNm)
    ax1.legend(loc="upper left")
    ax1.grid(True, linestyle="--", alpha=0.5, zorder=-99)

    # Create secondary axis for failure rate
    ax2 = ax1.twinx()
    ax2.plot(interTetherDistancesNm, samplingResults, label="Sampling Results", color="red", marker="x", linestyle="--", markersize=10)
    ax2.plot(interTetherDistancesNm, minimizerResults, label="Minimizer Results", color="darkblue", marker="o", linestyle="--", markersize=4)
    ax2.set_ylabel("Result (0 = fail, 1 = success)")
    ax2.set_yticks([0, 1])
    ax2.set_ylim(-0.05, 1.05)

    # Combine legends from both axes
    #lines_labels = [ax1.get_legend_handles_labels(), ax2.get_legend_handles_labels()]
    #handles, labels = zip(lines_labels)
    #ax1.legend(handles, labels, loc="upper right")

    plt.tight_layout()
    thisPlotFileName = f'CURRENT_PLOTS_V{version}/OTHERDATA/PLOT___test_simple_example_v{version}_plot1.pdf'
    mkdir_if_needed(os.path.dirname(thisPlotFileName))
    plt.savefig(thisPlotFileName, bbox_inches='tight')
    plt.close()
 
    #######
    #
    # CREATE PLOT 2 - SHOWING SMALLEST MINIMIZED ERRORS
    #
    #######

    fig, ax1 = plt.subplots(figsize=(12, 6))
    
    # Bar plot for minimized energy
    minimumEnergies = []
    scatter_points = []
    assert len(minimizerResults) == len(minimizerExtraInfos)
    assert len(minimizerResults) == len(interTetherDistancesNm)
        
    for (itd,success,crn,ei) in zip(interTetherDistancesNm, minimizerResults, minimizerCRNs, minimizerExtraInfos):
        # NB: Each element of ei['plausible_species'] / ei['implausible_species'] is a pair.
        #     The first element is the species object itself.
        # The second element is the sampling info: actually a list of dicts, one per sampling (could be several samplings done for a TileSpecies).
        if success:
            assert len(ei["plausible_species"]) == 2
            assert len(ei["implausible_species"]) == 0
            # species_object_of_interest = ei['plausible_species'][1][0]
            assert len(ei['plausible_species'][1][1]) == 1
            sampling_info_of_interest = ei['plausible_species'][1][1][0]
        else:
            assert len(ei["plausible_species"]) == 1
            assert len(ei["implausible_species"]) == 1
            # species_object_of_interest = ei["implausible_species"][0][0]
            assert len(ei["implausible_species"][0][1]) == 1
            sampling_info_of_interest = ei["implausible_species"][0][1][0]
        if sampling_info_of_interest['succeeded_using_minimizer']:
            assert len(sampling_info_of_interest['minimizer_results_all']) == sampling_info_of_interest['sampling_unsuccessful_trials'] + 1
        else:
            assert len(sampling_info_of_interest['minimizer_results_all']) == sampling_info_of_interest['sampling_unsuccessful_trials']
        if len(sampling_info_of_interest['minimizer_results_all']) == 0: ## This means we succeeded on first try by sampling, without even needing to use the minimizer!
            minimumEnergies.append(-1)
        else:
            all_minimized_energies = [mr['minimizedTotalEnergy'] for mr in sampling_info_of_interest['minimizer_results_all']]
            minimumEnergies.append(min(all_minimized_energies))
            scatter_points += [(itd,e) for e in all_minimized_energies]

    bars = ax1.bar(interTetherDistancesNm, minimumEnergies, width=bar_width*2, label="Smallest minimized energies", color="green")
    
    ax1.set_xlabel("Inter-Tether Distance (nm)")
    ax1.set_ylabel("Energy")
    ax1.set_title("Comparison of All Minimized Energies and Enumeration Results")
    ax1.set_xticks(interTetherDistancesNm)
    ax1.legend(loc="upper left")
    ax1.grid(True, linestyle="--", alpha=0.5, zorder=-99)
    ax1.set_yscale('log')

    # Create secondary axis for failure rate
    ax2 = ax1.twinx()
    ax2.plot(interTetherDistancesNm, samplingResults, label="Sampling Results", color="red", marker="x", linestyle="--", markersize=10)
    ax2.plot(interTetherDistancesNm, minimizerResults, label="Minimizer Results", color="darkblue", marker="o", linestyle="--", markersize=4)
    ax2.set_ylabel("Result (0 = fail, 1 = success)")
    ax2.set_ylim(-0.05, 1.05)
    ax2.set_yticks([0, 1])
    ax2.legend()

    # Combine legends from both axes
    #lines_labels = [ax1.get_legend_handles_labels(), ax2.get_legend_handles_labels()]
    #handles, labels = zip(lines_labels)
    #ax1.legend(handles, labels, loc="upper right")

    plt.tight_layout()
    thisPlotFileName = f'CURRENT_PLOTS_V{version}/OTHERDATA/PLOT___test_simple_example_v{version}_plot2.pdf'
    mkdir_if_needed(os.path.dirname(thisPlotFileName))
    plt.savefig(thisPlotFileName, bbox_inches='tight')
    plt.close()

    #######
    #
    # CREATE PLOT 3 - SHOWING ALL MINIMIZED ERRORS
    #
    #######

    fig, ax1 = plt.subplots(figsize=(12, 6))
    
    # Create secondary axis for failure rate
    ax2 = ax1.twinx()
    ax1.plot(interTetherDistancesNm, samplingResults, label="Sampling Results", color="red", marker="x", linestyle="--", markersize=10)
    ax1.plot(interTetherDistancesNm, minimizerResults, label="Minimizer Results", color="darkblue", marker="o", linestyle="--", markersize=4)
    ax1.set_ylim(-0.05, 1.05)
    ax1.legend()

    # Scatter plot for minimized energies
    scatter_xs = [x for (x,_) in scatter_points]
    scatter_ys = [y for (_,y) in scatter_points]
    ax2.scatter(scatter_xs, scatter_ys, label="All minimized energies", color="purple", marker='o', s=5)
    ax2.set_yscale('log')
    
    ax1.set_xlabel("Inter-Tether Distance (nm)")
    ax1.set_ylabel("Result (0 = fail, 1 = success)")
    ax2.set_ylabel("Energy")
    ax1.set_title("Comparison of All Minimized Energies and Enumeration Results")
    ax1.set_xticks(interTetherDistancesNm)
    ax1.set_yticks([0, 1])
    ax1.legend(loc="upper left")
    ax1.grid(True, linestyle="--", alpha=0.5, zorder=-99)

    # Combine legends from both axes
    #lines_labels = [ax1.get_legend_handles_labels(), ax2.get_legend_handles_labels()]
    #handles, labels = zip(lines_labels)
    #ax1.legend(handles, labels, loc="upper right")

    plt.tight_layout()
    thisPlotFileName = f'CURRENT_PLOTS_V{version}/OTHERDATA/PLOT___test_simple_example_v{version}_plot3.pdf'
    mkdir_if_needed(os.path.dirname(thisPlotFileName))
    plt.savefig(thisPlotFileName, bbox_inches='tight')
    plt.close()
    
    # Summary printout
    print(f"Sampling Total Successes: {samplingResults.count(1)}")
    print(f"Minimizer Total Successes: {minimizerResults.count(1)}")

    ##########################################################################################################################################
    # Do something extra with the outputs from the minimizer!
    for (idx,(i, crnFromMinimizer, timeFromMinimizer, extraInfoFromMinimizer)) in enumerate(zip(interTetherDistancesNm, minimizerCRNs,
                                                                                                minimizerTimes, minimizerExtraInfos)):
        #####################
        # ### DRAW SOME 3D PLOTS OF MINIMIZED STRUCTURES!!!
        if len(extraInfoFromMinimizer["plausible_species"]) == 2: # Only do this where the reaction was actually enumerated!
            (species, sampling_info_list) = extraInfoFromMinimizer['plausible_species'][1] # Want the 2nd species, i.e., the reacted one!
            theseRegionGraphs = []
            theseSuccessfulStructures = []
            for si in sampling_info_list:
                theseRegionGraphs.append(si['region_graph'])
                assert ((si['minimizer_result_successful'] is not None and
                         si['sampling_result_successful'] is None) or
                        (si['minimizer_result_successful'] is None and
                         si['sampling_result_successful'] is not None))
                if si['minimizer_result_successful'] is not None:
                    assert si['succeeded_using_minimizer']
                    theseSuccessfulStructures.append(si['minimizer_result_successful']['minimizedStructure'])
                elif si['sampling_result_successful'] is not None:
                    assert not si['succeeded_using_minimizer']
                    theseSuccessfulStructures.append(si['sampling_result_successful'])
            plot_sampled_regiongraph(theseRegionGraphs, theseSuccessfulStructures, minimizerEnumerator,
                                     filename=f'CURRENT_PLOTS_V{version}/PDF/STRUCTUREPLOT_simple_example_v{version}_SUCCESSFULSTRUCTURE_{i}nm_{str(idx).zfill(3)}.pdf')
            assert len(sampling_info_list) == 1
            assert len(theseRegionGraphs) == 1
            if sampling_info_list[0]['minimizer_result_successful'] is not None:
                thisMinimizerResultSuccessful = sampling_info_list[0]['minimizer_result_successful']
                structureHistory = []
                for a in thisMinimizerResultSuccessful['paramsHistory']:
                    structureHistory.append([reconstructCoords(thisMinimizerResultSuccessful['samplingActions'], a) ])
                plot_sampled_regiongraph_multiplestructures(theseRegionGraphs, structureHistory, minimizerEnumerator, f'CURRENT_PLOTS_V{version}',
                                                            f'STRUCTUREPLOT_simple_example_v{version}_OPTIMIZINGSTRUCTURE_{i}nm_{str(idx).zfill(3)}',
                                                            fileTypeToSave='pdf')
                plot_sampled_regiongraph_multiplestructures(theseRegionGraphs, structureHistory, minimizerEnumerator, f'CURRENT_PLOTS_V{version}',
                                                            f'STRUCTUREPLOT_simple_example_v{version}_OPTIMIZINGSTRUCTURE_{i}nm_{str(idx).zfill(3)}',
                                                            fileTypeToSave='png', makeAnimatedGif=True)
        print(f'Finished dealing with results for interTetherDistance = {i}nm')
    ##########################################################################################################################################
    
if __name__ == '__main__':

    compareMethods(version=1, nickAngleUpperBound=105, samplingTrials=1000)
    #compareMethods(version=1, nickAngleUpperBound=60, samplingTrials=1000)
    compareMethods(version=2, nickAngleUpperBound=105, samplingTrials=1000)
    #compareMethods(version=2, nickAngleUpperBound=60, samplingTrials=100)
    #compareMethods(version=2, nickAngleUpperBound=60, samplingTrials=10)
