
##########################################################################################
# 
# Copyright (C) 2026 Matthew Lakin, Sarika Kumar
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
# Test examples, and also plot the resulting structures and how they change!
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
from constraintchecker_minimizer import ConstraintChecker_Minimizer
from regiongraph import computeAngleBetweenRegions
from structures import CartesianCoords
import sys
from timeit import default_timer as timer
import matplotlib.pyplot as plt
import numpy as np
import subprocess
import os
import os.path

def mkdir_if_needed(dirname):
    if os.path.exists(dirname):
        if os.path.isdir(dirname):
            return
        else:
            assert False
    else:
        os.makedirs(dirname)

def run_example(domainLengthStr, s, enumeratorGeometric, verbose=False):
    start_time = timer()
    if verbose:
        print(f'INPUT STRINGS:\n{domainLengthStr}\n{s}\n')
        print('PARAMETERS:')
        printParamsDict(enumeratorGeometric['settings']['constraintChecker'].params)
    p = sgparser.parse(s)
    species_list = speciesFromProcess(p, domainLengthStr)
    if verbose:
        print()
        print("INITIAL SPECIES:")
        for index, species in enumerate(species_list):
            print(f'sp_{index}:')
            species.displayRepresentation()
        print()
    crn = enumeratorGeometric.enumerateReactions(species_list) # Actually do the enumeration!
    if verbose:
        print('Found '+str(len(crn.species))+' species and '+str(len(crn.reactions))+' reactions in total.')
        print()
        crn.displayRepresentation()
    extraInfo = {'plausible_species':enumeratorGeometric.getPlausibleSpecies(),
                 'implausible_species':enumeratorGeometric.getImplausibleSpecies()}
    end_time = timer()
    elapsed_time = end_time - start_time
    if verbose:
        print('Time taken to enumerate reactions for settings '+enumeratorGeometric.settings['name']+': '+str(elapsed_time)+' seconds')
        print()
    return (crn, elapsed_time, extraInfo)

# For debugging / manuscript figure purposes, plot region graph with given sampled coordinates
def plot_sampled_regiongraph(rg_list, sampled_structures_list, enumeratorGeometric, xlim=None, ylim=None, zlim=None, zMinZero=True,
                             equalAxes=True, printMsg=False, filename=None, titleSuffix=None, pngDPI=300, doShow=False,
                             speciesName=None, showEnergies=False):
    numStructures = len(rg_list)
    assert numStructures > 0
    assert len(sampled_structures_list) == numStructures
    fig = plt.figure(figsize=(12, 12))
    ax = fig.add_subplot(111, projection='3d')
    edgeInfoStrings = []
    vertexInfoStrings = []
    nickInfoStrings = []
    energyInfoStrings = []
    cc = enumeratorGeometric.settings['constraintChecker']
    params = cc.params
    for (sdx,(rg, sampled_structures)) in enumerate(zip(rg_list, sampled_structures_list)):
        sIndexStr = '' if numStructures == 1 else f'S{sdx}'
        if params['NICKED_FLAG']:
            for (nick_vertexes, nick_edges) in rg.nicks_list:
                (v1,v2,v3) = nick_vertexes
                (e1,e2) = nick_edges
                c1 = sampled_structures[str(v1)][0]
                c2 = sampled_structures[str(v2)][0]
                c3 = sampled_structures[str(v3)][0]
                nickAngle = computeAngleBetweenRegions(c1, c2, c3)
                satisfied = cc.nickAngleConstraintSatisfied(rg, nick_vertexes, sampled_structures)
                satStr = 'SAT' if satisfied else 'UNSAT'
                thisInfoString = f'Nick {sIndexStr}E{e1.label}-{sIndexStr}E{e2.label}: deviation angle={nickAngle:.3f}, max={params["NICKEDANGLE_UPPER_BOUND"]}, {satStr}'
                nickInfoStrings.append(thisInfoString)
                # Extend one line, then draw a chord across the correct angle!
                xtnCoord = c1.combine(c2, -0.2)
                chordCoordA = c1.midpoint(xtnCoord)
                chordLengthB = c1.dist(xtnCoord) * 0.5
                chordCoordB = c1.combineAbsolute(c3, chordLengthB)
                ax.plot([chordCoordA.x, chordCoordB.x], [chordCoordA.y, chordCoordB.y], [chordCoordA.z, chordCoordB.z],
                        solid_capstyle='round', color='hotpink' if satisfied else 'purple')
                ax.plot([c1.x, xtnCoord.x], [c1.y, xtnCoord.y], [c1.z, xtnCoord.z], color='grey')
        for (edx,edge) in enumerate(rg.edge_list): ## (edx,edge) in enumerate(rg.edge_list): # Previous version used "edx" instead of "edge.label" below...
            satisfied = cc.distanceConstraintSatisfied(edge, sampled_structures)
            satStr = 'SAT' if satisfied else 'UNSAT'
            linecolor = 'green' if satisfied else 'orange'
            linestyle = '-' if edge.doubleStranded else ':'
            d = cc.calculateEdgeLengthNm(edge, sampled_structures)
            if edge.doubleStranded:
                expectedLength = edge.totalNucleotideLength * params['DS_LENGTH']
                edgeInfoStrings.append(f'{sIndexStr}E{edge.label}: type=DS, exp={expectedLength:.3f}nm, len={d:.3f}nm, {satStr}')
            else:
                maxLength = edge.totalNucleotideLength * params['SS_LENGTH']
                edgeInfoStrings.append(f'{sIndexStr}E{edge.label}: type=SS, max={maxLength:.3f}nm, len={d:.3f}nm, {satStr}')
            if str(edge.v1) == str(edge.v2):
                c = sampled_structures[str(edge.v1)][0]
                circumference = expectedLength if edge.doubleStranded else maxLength
                radius = circumference / (2.0 * np.pi)
                numPoints = 100
                thetas = np.linspace(0, 2*np.pi, numPoints)
                circle_XS = c.x + (radius * np.cos(thetas))
                circle_YS = np.array([c.y] * numPoints) # For now, just hard-coding these to always be parallel to the Y-axis
                circle_ZS = c.z + radius + (radius * np.sin(thetas)) # Shift up wrt Z-axis so the circle passes through the vertex rather than being centered on it.
                plt.plot(circle_XS, circle_YS, circle_ZS, color=linecolor, linestyle=linestyle)
                ax.text(c.x, c.y, c.z++radius*1.1, f'{sIndexStr}E{edge.label}', ha='center', va='bottom')
            else:
                c1 = sampled_structures[str(edge.v1)][0]
                c2 = sampled_structures[str(edge.v2)][0]
                ax.plot([c1.x, c2.x], [c1.y, c2.y], [c1.z, c2.z], color=linecolor, linestyle=linestyle)
                ax.text((c1.x +c2.x)/2, (c1.y + c2.y)/2, (c1.z + c2.z)/2, f'{sIndexStr}E{edge.label}', ha='center', va='bottom')
        thisRgEnergyValue = sum(cc.calculateEnergiesForStructure(rg, sampled_structures, debug=False))
        thisRgEnergyInfoString = f'Tethered regiongraph {"" if sIndexStr == "" else sIndexStr+" "}energy: {thisRgEnergyValue:.3f}'
        energyInfoStrings.append(thisRgEnergyInfoString)
        for (vdx,v) in enumerate(rg.vertices_list): # Could I store an index in the vertex itself, like edges do?
            c = sampled_structures[str(v)][0]
            satisfied = cc.tileConstraintSatisfied(v, sampled_structures)
            tethered = rg.isTethered(v)
            satStr = 'SAT' if satisfied else 'UNSAT'
            vertexInfoStrings.append(f'{sIndexStr}V{vdx}{" (tether)" if tethered else ""}: posns={str(v)}, coords=({c.x:.3f}, {c.y:.3f}, {c.z:.3f}), {satStr}')
            markercolor = 'lime' if satisfied else 'red'
            markershape = 'x' if tethered else 'o'
            markersize = 50 if tethered else 15
            ax.scatter([c.x], [c.y], [c.z], s=markersize, color=markercolor, marker=markershape)
            ax.text(c.x, c.y, c.z, f'\n{sIndexStr}V{vdx}', ha='center', va='top')
    if zlim is not None and zMinZero:
        assert zlim[1] > 0
        zlim = (0, zlim[1])        
    if xlim is not None:
        ax.set_xlim(xlim[0], xlim[1])
    if ylim is not None:
        ax.set_ylim(ylim[0], ylim[1])
    if zlim is not None:
        ax.set_zlim(zlim[0], zlim[1])
        if zMinZero:
            assert zlim[1] > 0
            ax.set_zlim(0, zlim[1])
        else:
            ax.set_zlim(zlim[0], zlim[1])
    if equalAxes:
        if xlim is not None and ylim is not None and zlim is not None:
            sharedMin = min(xlim[0], ylim[0], zlim[0])
            sharedMax = max(xlim[1], ylim[1], zlim[1])
            ax.set_xlim(sharedMin, sharedMax)
            ax.set_ylim(sharedMin, sharedMax)
            ax.set_zlim(sharedMin, sharedMax)
            #ax.set_box_aspect([1, 1, 1]) # Not needed any more, given the above!?!
    ax.set_xlabel('X (nm)')
    ax.set_ylabel('Y (nm)')
    ax.set_zlabel('Z (nm)')
    plotTitle = '\n'.join(([] if speciesName is None else [speciesName, '']) +
                          vertexInfoStrings + [''] + edgeInfoStrings +
                          ([] if nickInfoStrings == [] else (['']+nickInfoStrings)) +
                          ([] if (not showEnergies) or (energyInfoStrings == []) else (['']+energyInfoStrings)) +
                          ([] if titleSuffix is None else ['', titleSuffix]))
    ax.set_title(plotTitle)
    if filename is not None:
        mkdir_if_needed(os.path.dirname(filename))
        if filename.endswith('.png'):
            plt.savefig(filename, bbox_inches='tight', dpi=pngDPI)
        else:
            plt.savefig(filename, bbox_inches='tight')
        if printMsg:
            print(f'Saved structure plot to {filename}')
    if filename is None or doShow:
        plt.show()
    plt.close()

def calc3DLimits(sampled_structures_list_list):
    xlim_min = np.inf
    xlim_max = -np.inf
    ylim_min = np.inf
    ylim_max = -np.inf
    zlim_min = np.inf
    zlim_max = -np.inf
    for sampled_structures_list in sampled_structures_list_list:
        for sampled_structures in sampled_structures_list:
            for (v,rhs) in sampled_structures.items():
                c = rhs[0]
                if c.x < xlim_min:
                    xlim_min = c.x
                if c.x > xlim_max:
                    xlim_max = c.x
                if c.y < ylim_min:
                    ylim_min = c.y
                if c.y > ylim_max:
                    ylim_max = c.y
                if c.z < zlim_min:
                    zlim_min = c.z
                if c.z > zlim_max:
                    zlim_max = c.z
    assert xlim_min < xlim_max
    assert ylim_min < ylim_max
    assert zlim_min < zlim_max
    xlim = (xlim_min, xlim_max)
    ylim = (ylim_min, ylim_max)
    zlim = (zlim_min, zlim_max)
    # print(f'xlim={xlim}, ylim={ylim}, zlim={zlim}')
    return (xlim, ylim, zlim)

def plot_sampled_regiongraph_multiplestructures(rg_list, sampled_structures_list_list, enumeratorGeometric, outputFolder, filenamePrefix, doShow=False,
                                                fileTypeToSave='pdf', makeAnimatedGif=False, gifDelayMost=50, gifDelayFinal=300, speciesName=None, showEnergies=False):
    assert fileTypeToSave in ['pdf', 'png']
    totalNumPlots = len(sampled_structures_list_list)
    allAnimationFileNames = []
    (xlim, ylim, zlim) = calc3DLimits(sampled_structures_list_list)
    for (sdx, sampled_structures_list) in enumerate(sampled_structures_list_list):
        thisPlotFileName = f'{outputFolder}/{fileTypeToSave.upper()}/{filenamePrefix}_{str(sdx).zfill(3)}.{fileTypeToSave}'
        plot_sampled_regiongraph(rg_list, sampled_structures_list, enumeratorGeometric, doShow=doShow, filename=thisPlotFileName, xlim=xlim, ylim=ylim, zlim=zlim,
                                 titleSuffix=f'Frame {sdx+1} of {totalNumPlots}', speciesName=speciesName, showEnergies=showEnergies)
        allAnimationFileNames.append(thisPlotFileName)
    if makeAnimatedGif:
        # NB: requires imagemagick
        animationFileName = f'{outputFolder}/GIF/{filenamePrefix}_ANIMATION.gif'
        mkdir_if_needed(os.path.dirname(animationFileName))
        command = f'magick -delay {gifDelayMost} {" ".join(allAnimationFileNames[:-1])} -delay {gifDelayFinal} {allAnimationFileNames[-1]} -loop 0 {animationFileName}'
        subprocess.run(command, shell=True)
        #print(f'Finished creating animated gif: {animationFileName}')
