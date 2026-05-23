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

import math
import random
import numpy as np
import scipy as sp
import matplotlib.pyplot as plt
from constraintchecker_abstract import *
from params import makeParamsDict
from distributions import *
from domain import *
from angle_distributions import *
from length_distributions import *
from structures import *
from regiongraph import *
from tilespecies import TileSpecies
from freespecies import FreeSpecies

# np.set_printoptions(linewidth=240) ## <<< FOR DEBUG PRINTING!?!

####################################################################################################################################################################
# Convert to/from array of params, wrt a specific sequence of samplingActions.
# NB: these must match the samplingAction formats produced by the three local functions within the sampleCoordinates method, below...
def mkParamsArrayFromSamplingActions(samplingActions):
    paramsLst = []
    for sa in samplingActions:
        if sa['type'] == 'fixVertex':
            pass
        elif sa['type'] == 'doubleStranded':
            paramsLst += [sa['sampledUnitVec'].x, sa['sampledUnitVec'].y, sa['sampledUnitVec'].z]
        elif sa['type'] == 'singleStranded':
            paramsLst += [sa['sampledUnitVec'].x, sa['sampledUnitVec'].y, sa['sampledUnitVec'].z, sa['sampledLengthNm']]
        else:
            assert False
    assert len(paramsLst) == expectedNumParams(samplingActions)
    return np.array(paramsLst)
def mkParamsBoundsFromSamplingActions(samplingActions):
    paramsLowerBoundsLst = []
    paramsUpperBoundsLst = []
    for sa in samplingActions:
        if sa['type'] == 'fixVertex':
            pass
        elif sa['type'] == 'doubleStranded':
            paramsLowerBoundsLst += [-1, -1, -1] # NB: not sure how necessary this is; I do normalize them to unit vectors when doing the calculations
            paramsUpperBoundsLst += [+1, +1, +1] # NB: not sure how necessary this is; I do normalize them to unit vectors when doing the calculations
        elif sa['type'] == 'singleStranded':
            paramsLowerBoundsLst += [-1, -1, -1, 0]                 # NB: not sure how necessary this is (EXCEPT FOR THE LAST ONE!); I do normalize them to unit vectors when doing the calculations
            paramsUpperBoundsLst += [+1, +1, +1, sa['maxLengthNm']] # NB: not sure how necessary this is (EXCEPT FOR THE LAST ONE!); I do normalize them to unit vectors when doing the calculations
        else:
            assert False
    expNumParams = expectedNumParams(samplingActions)
    assert len(paramsLowerBoundsLst) == expNumParams
    assert len(paramsUpperBoundsLst) == expNumParams
    for (lb,ub) in zip(paramsLowerBoundsLst, paramsUpperBoundsLst):
        assert lb < ub
    return (paramsLowerBoundsLst, paramsUpperBoundsLst)
def expectedNumParams(samplingActions):
    n = 0
    for sa in samplingActions:
        if sa['type'] == 'fixVertex':
            pass
        elif sa['type'] == 'doubleStranded':
            n += 3
        elif sa['type'] == 'singleStranded':
            n += 4
        else:
            assert False
    return n
def reconstructCoords(samplingActions, paramsArray):
    assert len(paramsArray) == expectedNumParams(samplingActions)
    idx = 0
    newCoords = {}
    for sa in samplingActions:
        if sa['type'] == 'fixVertex':
            newKey = str(sa['vtx'])
            assert newKey not in newCoords
            newCoords[newKey] = (sa['coords'], None)
        elif sa['type'] == 'doubleStranded':
            newKey = str(sa['new_vtx'])
            assert newKey not in newCoords
            oldKey = str(sa['existing_vtx'])
            assert oldKey in newCoords
            thisVec, thisLenNm = UnitVector(paramsArray[idx], paramsArray[idx+1], paramsArray[idx+2]), sa['fixedLengthNm']
            idx += 3
            cX = newCoords[oldKey][0].x + (thisVec.x * thisLenNm)
            cY = newCoords[oldKey][0].y + (thisVec.y * thisLenNm)
            cZ = newCoords[oldKey][0].z + (thisVec.z * thisLenNm)
            newCoords[newKey] = (CartesianCoords(cX, cY, cZ), None)
        elif sa['type'] == 'singleStranded':
            newKey = str(sa['new_vtx'])
            assert newKey not in newCoords
            oldKey = str(sa['existing_vtx'])
            assert oldKey in newCoords
            thisVec, thisLenNm = UnitVector(paramsArray[idx], paramsArray[idx+1], paramsArray[idx+2]), paramsArray[idx+3]
            idx += 4
            cX = newCoords[oldKey][0].x + (thisVec.x * thisLenNm)
            cY = newCoords[oldKey][0].y + (thisVec.y * thisLenNm)
            cZ = newCoords[oldKey][0].z + (thisVec.z * thisLenNm)
            newCoords[newKey] = (CartesianCoords(cX, cY, cZ), None)
        else:
            assert False
    return newCoords

####################################################################################################################################################################

class ConstraintChecker_Minimizer(ConstraintChecker_Abstract):
    
    def __init__(self, params=makeParamsDict(), seed=None):
        super().__init__()
        self.reseed(seed=seed)
        self.params = params
        self.ssDomainLengthDist = WormLikeChainLengthDistribution() #UniformLengthDistribution()
        self.dsDomainLengthDist = MaxLengthDistribution()
        self.tetherAngleDist = UniformSphereAngleDistribution() # UniformHemisphereAngleDistribution() # No tethering
        self.ssDomainAngleDist = UniformSphereAngleDistribution()
        self.dsdsDomainAngleDist = UniformSphereAngleDistribution() #NickedAngleDistribution() #UniformSphereAngleDistribution()

    def debugPrint(self, x, debug=False):
        if debug:
            print(x)

    def reseed(self, seed=None):
        if seed is None:
            self.prng = random.Random()
        else:
            self.prng = random.Random(seed)

    def isPlausible(self, sp, debug=False):
        if(sp is None): return (False, 0)
        sg_list = []
        if isinstance(sp, FreeSpecies):
            sg_list = [sp.sg]
        elif(isinstance(sp, TileSpecies)):
            sg_list = sp.tiles_sg
        else:
            assert False
        global_coordinates =[]
        species_sampling_info = []
        for sg in sg_list:
            unsuccessful_trials = 0
            assert sg.isConnected()
            rg = regionGraphFromStrandGraph(sg)
            minimizer_results_all = []
            for i in range(self.params['SAMPLING_TRIALS']):
                (sampled_structures, samplingActions) = self.sampleCoordinates(rg, global_coordinates)
                # #####################################################################################################################################
                # ## CODE THAT CAN DO SOME SANITY CHECKING OF THE CODE FOR CONVERTING TO AND FROM THE PARAMS ARRAYS, IF NEEDED!!!
                # ## NB: I HAVE LEFT THIS GOING FOR QUITE A FEW TESTS, AND I'VE NEVER HAD IT FAIL, SO I'M HAPPY THE CODE IS CORRECT!!!
                # paramsArray = mkParamsArrayFromSamplingActions(samplingActions)
                # newCoords = reconstructCoords(samplingActions, paramsArray)
                # for k in sampled_structures:
                #     if not sampled_structures[k][0].isclose(newCoords[k][0]):
                #         print(f'ERROR --- Reconstructed coords for key {k} DO NOT match (using isclose)! Original was {sampled_structures[k][0]}; reconstructed is {newCoords[k][0]}.')
                #         assert False
                # #####################################################################################################################################
                plausible = self.checkConstraints(rg, sampled_structures)
                if plausible:
                    self.debugPrint("printing sampled_Structures::::", debug=debug)
                    self.debugPrint("Satisfiable due to sampling!!!!---Sampling", debug=debug)
                    self.debugPrint("numer of unsuccessful trials  " + str(i), debug=debug)
                    self.debugPrint("numer of unsuccessful trials  " + str(i), debug=debug)
                    succeeded_using_minimizer = False
                    sampling_info = {'this_species':sp,
                                     'sampling_unsuccessful_trials': unsuccessful_trials,
                                     'succeeded_using_minimizer': succeeded_using_minimizer,
                                     'region_graph': rg,
                                     'sampling_result_successful': sampled_structures,
                                     'minimizer_results_all': minimizer_results_all,
                                     'minimizer_result_successful': None}
                    species_sampling_info.append(sampling_info)
                    global_coordinates += [val[0] for val in sampled_structures.values()]
                    self.debugPrint("isPlausible: "+ str(plausible), debug=debug)
                    self.debugPrint("sampling_unsuccessful_trials: "+ str(unsuccessful_trials), debug=debug)
                    self.debugPrint("succeeded_using_minimizer: "+str(succeeded_using_minimizer), debug=debug)
                    break # NB: we don't just return True here because there is a whole list of species that we need to ALL be plausible (e.g., for multiple species tethered to a tile)
                else:
                    minimizerResult = self.minimizeSample(rg, sampled_structures, samplingActions)
                    minimizer_results_all.append(minimizerResult)
                    plausible = self.checkConstraints(rg, minimizerResult['minimizedStructure'])
                    if plausible:
                        self.debugPrint("printing sampled_Structures::::", debug=debug)
                        self.debugPrint("Satisfiable due to minimizer!!!!---Sampling", debug=debug)
                        self.debugPrint("number of unsuccessful trials  " + str(i), debug=debug)
                        succeeded_using_minimizer = True
                        sampling_info = {'this_species':sp,
                                         'sampling_unsuccessful_trials': unsuccessful_trials,
                                         'succeeded_using_minimizer': succeeded_using_minimizer,
                                         'region_graph': rg,
                                         'sampling_result_successful': None,
                                         'minimizer_results_all': minimizer_results_all,
                                         'minimizer_result_successful': minimizerResult}
                        species_sampling_info.append(sampling_info)
                        global_coordinates += [val[0] for val in sampled_structures.values()]
                        self.debugPrint("isPlausible: "+ str(plausible), debug=debug)
                        self.debugPrint("sampling_unsuccessful_trials : "+ str(unsuccessful_trials), debug=debug)
                        self.debugPrint("succeeded_using_minimizer: "+str(succeeded_using_minimizer), debug=debug)
                        break # NB: we don't just return True here because there is a whole list of species that we need to ALL be plausible (e.g., for multiple species tethered to a tile)
                    else:
                        unsuccessful_trials += 1
                        self.debugPrint("Initial sampling and minimization both failed; number of unsuccessful trials is now: "+ str(unsuccessful_trials), debug=debug)
            if (unsuccessful_trials == self.params['SAMPLING_TRIALS']):
                succeeded_using_minimizer = False
                self.debugPrint("UnSatisfiable!!!!---Sampling")
                self.debugPrint("number of unsuccessful trials  " + str(unsuccessful_trials))
                self.debugPrint("isPlausible: "+ str(plausible), debug=debug)
                self.debugPrint("sampling_unsuccessful_trials : "+ str(unsuccessful_trials), debug=debug)
                self.debugPrint("succeeded_using_minimizer: "+str(succeeded_using_minimizer), debug=debug)
                sampling_info = {'this_species':sp,
                                 'sampling_unsuccessful_trials': unsuccessful_trials,
                                 'succeeded_using_minimizer': succeeded_using_minimizer,
                                 'region_graph': rg,
                                 'sampling_result_successful': None,
                                 'minimizer_results_all': minimizer_results_all,
                                 'minimizer_result_successful': None}
                species_sampling_info.append(sampling_info)
                # NB: THIS RETURNS FALSE IMMEDIATELY IF ___ANY___ OF THE TETHERED SPECIES ON THE TILE ARE NOT FOUND TO BE PLAUSIBLE.
                #     MIGHT WE WANT TO TRY AND SOLVE AS MUCH AS POSSIBLE???
                return (False, (sp, species_sampling_info))
        return (True, (sp, species_sampling_info))

    # Main function to do coordinate sampling
    def sampleCoordinates(self, rg, global_coordinates):

        # Functions to create "samplingAction" descriptors, for more intelligent structure refinement
        def mkFixVertexSamplingAction(vtx, c):
            return {'type':'fixVertex', 'vtx':vtx, 'coords':c}
        def mkDoubleStrandedSamplingAction(label, existing_vtx, new_vtx, sampledUnitVec, sampledLengthNm, maxLengthNm):
            assert maxLengthNm > 0
            return {'type':'doubleStranded', 'edge_label':label, 'existing_vtx':existing_vtx, 'new_vtx':new_vtx,
                    'sampledUnitVec':sampledUnitVec, 'fixedLengthNm':maxLengthNm}
        def mkSingleStrandedSamplingAction(label, existing_vtx, new_vtx, sampledUnitVec, sampledLengthNm, maxLengthNm):
            assert maxLengthNm > 0
            return {'type':'singleStranded', 'edge_label':label, 'existing_vtx':existing_vtx, 'new_vtx':new_vtx,
                    'sampledUnitVec':sampledUnitVec, 'sampledLengthNm':sampledLengthNm, 'maxLengthNm':maxLengthNm}

        # Create four lists of regions, to organize the processing
        dsDNA_regions = []
        ssDNA_regions = []
        unprocessed_regions = []
        skipped_regions = []
        # Initial values
        sampled_structures = {}
        max_deg_vertex = []
        tethered_vertices = rg.getTethers()
        samplingActions = []
        if(len(tethered_vertices) == 0):
            # Randomly choose a maximum degree vertex for free species case, and call it the origin
            max_deg_vertices = rg.findMaxDegreeVertices()
            max_deg_vertex = self.prng.choice(max_deg_vertices)
            c = CartesianCoords(0, 0, 0)
            sampled_structures[str(max_deg_vertex)] =  (c, None)
            samplingActions.append(mkFixVertexSamplingAction(max_deg_vertex, c))
            # Split regions among ssDNA_region, dsDNA_region and other_region
            # Here, we add to dsDNA_regions or ssDNA_regions those that connect to our chosen max degree vertex
            for edge in rg.edge_list:
                if (edge.v1 == max_deg_vertex or edge.v2 == max_deg_vertex):
                    if (edge.doubleStranded):
                        dsDNA_regions.append(edge)
                    else:
                        ssDNA_regions.append(edge)
                else:
                    unprocessed_regions.append(edge)
        else:
            # Fix coordinates for all tethered vertices
            for v, tether_coord in tethered_vertices:
                if(v is not None):
                    c = CartesianCoords(tether_coord[0], tether_coord[1], 0)
                    sampled_structures[str(v)] =  (c, None)
                    samplingActions.append(mkFixVertexSamplingAction(v, c))
            # Split regions among ssDNA_region, dsDNA_region and other_region
            # Here, we add to dsDNA_regions or ssDNA_regions those that connect to any tethered vertex
            for edge in rg.edge_list:
                for v, tether_coord in tethered_vertices:
                    if (edge.v1 == v or edge.v2 == v):
                        if (edge.doubleStranded):
                            dsDNA_regions.append(edge)
                        else:
                            ssDNA_regions.append(edge)
                    else:
                        unprocessed_regions.append(edge)
        dist = Distributions(self.ssDomainLengthDist, self.dsDomainLengthDist, self.tetherAngleDist, self.ssDomainAngleDist, self.dsdsDomainAngleDist)
        # Keep processing regions, while there are any left to process!
        while ((len(dsDNA_regions) > 0) or (len(ssDNA_regions) > 0)  or (len(unprocessed_regions) > 0)):
            if(len(dsDNA_regions) > 0):
                region_edge = dsDNA_regions.pop(self.prng.randrange(0,len(dsDNA_regions)))
                if (str(region_edge.v1) in sampled_structures.keys() and str(region_edge.v2) in sampled_structures.keys()):
                    skipped_regions.append(region_edge)
                else:
                    res = self.sampleJunctionBetweenRegions(sampled_structures, dist, region_edge, ssDNA_regions, dsDNA_regions, unprocessed_regions, global_coordinates)
                    sampled_structures, ssDNA_regions, dsDNA_regions, unprocessed_regions, existing_vertex, new_vertex = res
                    sampledUnitVec = sampled_structures[str(new_vertex)][1]['unitVec']
                    sampledLengthNm = sampled_structures[str(new_vertex)][1]['sampledLength']
                    maxLengthNm = region_edge.totalNucleotideLength * self.params['DS_LENGTH']
                    samplingActions.append(mkDoubleStrandedSamplingAction(region_edge.label, existing_vertex, new_vertex, sampledUnitVec, sampledLengthNm, maxLengthNm))
            elif(len(ssDNA_regions) > 0):
                region_edge = ssDNA_regions.pop(self.prng.randrange(0,len(ssDNA_regions)))
                if (str(region_edge.v1) in sampled_structures.keys() and str(region_edge.v2) in sampled_structures.keys()):
                    skipped_regions.append(region_edge)
                else:
                    res = self.sampleJunctionBetweenRegions(sampled_structures, dist, region_edge, ssDNA_regions, dsDNA_regions, unprocessed_regions, global_coordinates)
                    sampled_structures, ssDNA_regions, dsDNA_regions, unprocessed_regions, existing_vertex, new_vertex = res
                    sampledUnitVec = sampled_structures[str(new_vertex)][1]['unitVec']
                    sampledLengthNm = sampled_structures[str(new_vertex)][1]['sampledLength']
                    maxLengthNm = region_edge.totalNucleotideLength * self.params['SS_LENGTH']
                    samplingActions.append(mkSingleStrandedSamplingAction(region_edge.label, existing_vertex, new_vertex, sampledUnitVec, sampledLengthNm, maxLengthNm))
            else:
                assert False
        # Sampled structures should be done, so return it now!
        return (sampled_structures, samplingActions)

    def sampleJunctionBetweenRegions(self, sampled_structures, dist, e, ssDNA_regions, dsDNA_regions, unprocessed_regions, global_coordinates):
        vtx1_sampled = str(e.v1) in sampled_structures.keys()
        vtx2_sampled = str(e.v2) in sampled_structures.keys()
        assert vtx1_sampled or vtx2_sampled ## NB: could this be tightened to (vtx1_sampled and not vtx2_sampled) or (vtx2_sampled and not vtx1_sampled)? I think so...

        currentDomain = RegionDomain(e.doubleStranded, e.totalNucleotideLength, self.params)
        if(vtx1_sampled):
            previousCoord = sampled_structures[str(e.v1)][0]
            previousDomainInfo = sampled_structures[str(e.v1)][1]
            existing_vertex = e.v1
            new_vertex = e.v2
        else:
            previousCoord = sampled_structures[str(e.v2)][0]
            previousDomainInfo = sampled_structures[str(e.v2)][1]
            existing_vertex = e.v2
            new_vertex = e.v1

        domainUnitVec, domainLengthNM, sampledAngle = samplePoint(previousDomainInfo, currentDomain, dist, self.prng, self.params)
        coord = CartesianCoords(previousCoord.x + domainUnitVec.x * domainLengthNM, previousCoord.y + domainUnitVec.y * domainLengthNM, previousCoord.z + domainUnitVec.z * domainLengthNM)
        while(coord.z < 0 and (coord not in global_coordinates)):
            domainUnitVec, domainLengthNM, sampledAngle = samplePoint(previousDomainInfo, currentDomain, dist, self.prng, self.params)
            coord = CartesianCoords(previousCoord.x + domainUnitVec.x * domainLengthNM, previousCoord.y + domainUnitVec.y * domainLengthNM, previousCoord.z + domainUnitVec.z * domainLengthNM)
            
        previousDomainInfo = {}
        previousDomainInfo['unitVec'] = domainUnitVec
        previousDomainInfo['domain'] = currentDomain
        previousDomainInfo['sampledAngle'] = sampledAngle
        previousDomainInfo['prev_label'] = existing_vertex
        previousDomainInfo['sampledLength'] = domainLengthNM
        if (vtx1_sampled):
            sampled_structures[str(e.v2)] = (coord, previousDomainInfo)
        else:
            sampled_structures[str(e.v1)] = (coord, previousDomainInfo)

        # If any regions from other regions to be processed set involve that point,
        # add them to the set of ssDNA/dsDNA regions to be processed next as appropriate.
        del_reg = []
        for rg_edge in unprocessed_regions:
            if(str(rg_edge.v1) in sampled_structures.keys() or str(rg_edge.v2) in sampled_structures.keys()):
                if (rg_edge.doubleStranded):
                    dsDNA_regions.append(rg_edge)
                else:
                    ssDNA_regions.append(rg_edge)
                del_reg.append(rg_edge)
        for item in del_reg:
            unprocessed_regions.remove(item)

        return sampled_structures, ssDNA_regions, dsDNA_regions, unprocessed_regions, existing_vertex, new_vertex

    def checkConstraints(self, rg, sampled_structures):
        if(self.checkDistanceConstraints(rg, sampled_structures) and
           self.checkAngleConstraints(rg, sampled_structures) and
           self.checkTileConstraints(rg, sampled_structures)):
            return True
        else: 
            return False

    def tileConstraintSatisfied(self, v, sampled_structures):
        c = sampled_structures[str(v)][0]
        if (not ((c.z > 0) or math.isclose(c.z, 0))):
            self.debugPrint("returning false 3")
            return False
        else:
            return True

    def checkTileConstraints(self, rg, sampled_structures):
        for v in rg.vertices_list:
            if not self.tileConstraintSatisfied(v, sampled_structures):
                return False
        return True

    def distanceConstraintSatisfied(self, edge, sampled_structures):
        c1 = sampled_structures[str(edge.v1)][0]
        c2 = sampled_structures[str(edge.v2)][0]
        d = (((c1.x - c2.x) ** 2) + ((c1.y - c2.y) ** 2) + ((c1.z - c2.z) ** 2)) ** 0.5
        # if double stranded, then equality equation otherwise inequality equation
        if (edge.doubleStranded):
            # Form an equality equation
            l = (edge.totalNucleotideLength * self.params['DS_LENGTH'])
            self.debugPrint("edge.totalNucleotideLength "+ str(edge.totalNucleotideLength) + " : DS_LENGTH: " + str(self.params['DS_LENGTH']))
            self.debugPrint("label: "+ str(edge.label) + " total nucleotised LEngth *ds: "+ str(l) + " actual double bond len: "+ str(d))
            self.debugPrint(math.isclose(d, l))
            if (not math.isclose(d, l)):
                self.debugPrint("returning false 1")
                return False
            else:
                return True
        else:
            l_ss = edge.totalNucleotideLength * self.params['SS_LENGTH']
            self.debugPrint("l edge.totalNucleotideLength * SS_LENGTH")
            self.debugPrint("label: "+ str(edge.label) + " total nucleotised LEngth *ds: "+ str(l_ss) + " actual double bond len: "+ str(d))
            self.debugPrint(l_ss)
            self.debugPrint(d == l_ss)
            if (not ((d <= l_ss) or math.isclose(d, l_ss))):
                self.debugPrint("returning false 2")
                return False
            else:
                return True
    
    def checkDistanceConstraints(self, rg, sampled_structures):
        for edge in rg.edge_list:
            if not self.distanceConstraintSatisfied(edge, sampled_structures):
                return False
        return True

    ##########

    # def checkAngleConstraints(self, rg, sampled_structures):
    #     if (not self.params['NICKED_FLAG']):
    #         return True
    #     for edge1 in rg.edge_list:
    #         for edge2 in rg.edge_list:
    #             theta = None
    #             if ((edge1 != edge2) and (not (edge1.v1 == edge1.v2 or edge2.v1 == edge2.v2)) and (edge1.doubleStranded and edge2.doubleStranded)):
    #                 if (edge1.v1 == edge2.v1):
    #                     theta = computeAngleBetweenRegions(sampled_structures[str(edge1.v1)][0], sampled_structures[str(edge1.v2)][0], sampled_structures[str(edge2.v2)][0])
    #                 if (edge1.v1 == edge2.v2):
    #                     theta = computeAngleBetweenRegions(sampled_structures[str(edge1.v1)][0], sampled_structures[str(edge1.v2)][0], sampled_structures[str(edge2.v1)][0])
    #                 if (edge1.v2 == edge2.v1):
    #                     theta = computeAngleBetweenRegions(sampled_structures[str(edge1.v2)][0], sampled_structures[str(edge1.v1)][0], sampled_structures[str(edge2.v2)][0])
    #                 if (edge1.v2 == edge2.v2):
    #                     theta = computeAngleBetweenRegions(sampled_structures[str(edge1.v2)][0], sampled_structures[str(edge1.v1)][0], sampled_structures[str(edge2.v1)][0])
    # 
    #                 if (theta is not None and ((theta < self.params['NICKEDANGLE_LOWER_BOUND']) or (theta > self.params['NICKEDANGLE_UPPER_BOUND']))):
    #                     return False
    #     return True

    # # Check an individual nick angle constraint
    # def nickAngleConstraintSatisfied(self, rg, nick_vertexes, sampled_structures, debugPrint=False):
    #     theta = rg.computeSingleNickedAngle(nick_vertexes, sampled_structures)
    #     if theta > self.params['NICKEDANGLE_UPPER_BOUND']:
    #         return False
    #     else:
    #         return True

    # Check an individual nick angle constraint
    def nickAngleConstraintSatisfied(self, rg, nick_vertexes, sampled_structures, debugPrint=False):
        theta = rg.computeSingleNickedAngle(nick_vertexes, sampled_structures)
        satisfied = not (theta > self.params['NICKEDANGLE_UPPER_BOUND'])
        if debugPrint:
            print(f'>>>>>>>> in nickAngleConstraintSatisfied... angle of deviation = {theta:.2f}, upper bound = {self.params["NICKEDANGLE_UPPER_BOUND"]}, satisfied = {satisfied}')
        return satisfied

    # Check nick angle constraints (though can't access them individually, currently...)
    def checkAngleConstraints(self, rg, sampled_structures):
        if not self.params['NICKED_FLAG']: 
            return True
        else:
            for (nick_vertexes, nick_edges) in rg.nicks_list:
                self.debugPrint("Angle: "+str(rg.computeSingleNickedAngle(nick_vertexes, sampled_structures)))
                if not self.nickAngleConstraintSatisfied(rg, nick_vertexes, sampled_structures):
                    return False
            return True

    # ### OLDER VERSION:
    # def checkAngleConstraints(self, rg, sampled_structures):
    #     if not self.params['NICKED_FLAG']: 
    #         return True
    #     else:
    #         nicked_angles_info = rg.computeNickedAngles(sampled_structures)
    #         for key, angle in nicked_angles_info.items():
    #             self.debugPrint("Angle: "+str(angle))
    #             if (angle > self.params['NICKEDANGLE_UPPER_BOUND']):
    #                 return False   
    #         return True

    ########################################################################################################################################################################

    # Calculate actual length of an edge in nanometers, given a sampled structure
    def calculateEdgeLengthNm(self, edge, this_structure):
        c1 = this_structure[str(edge.v1)][0]
        c2 = this_structure[str(edge.v2)][0]
        return (((c1.x - c2.x) ** 2) + ((c1.y - c2.y) ** 2) + ((c1.z - c2.z) ** 2)) ** 0.5
    
    # Calculate individual energies for region graph, given current coordinate values (tethered / untethered are in separate arrays)
    def calculateEdgeLengthEnergy(self, edge, this_structure, idx=None, debug=False):
        d = self.calculateEdgeLengthNm(edge, this_structure)
        if (edge.doubleStranded):
            target_len = edge.totalNucleotideLength * self.params['DS_LENGTH']
            e_ds = self.params['ENERGYWEIGHT_DS_LENGTH'] * ((target_len - d) ** 2)
            self.debugPrint('>> dsDNA edge '+str(edge)+' (idx='+str(idx)+'):', debug=debug)
            self.debugPrint('     d = '+str(d)+', target_len = '+str(target_len)+', ENERGY = '+str(e_ds), debug=debug)
            return e_ds
        else:
            max_len = edge.totalNucleotideLength * self.params['SS_LENGTH']
            e_ss = self.params['ENERGYWEIGHT_SS_LENGTH'] * ((max_len - d) ** 2) if (d > max_len) else 0.0
            self.debugPrint('>> ssDNA edge '+str(edge)+' (idx='+str(idx)+'):', debug=debug)
            self.debugPrint('     d = '+str(d)+', max_len = '+str(max_len)+', ENERGY = '+str(e_ss), debug=debug)
            return e_ss
    def calculateVertexZCoordEnergy(self, v, this_structure, idx=None, debug=False):
        zCoord = this_structure[str(v)][0].z
        e = 1e100 if zCoord < 0.0 else 0.0   ## e = zCoord ** 2 if zCoord < 0.0 else 0.0
        self.debugPrint('>> Vertex '+str(v)+' (idx='+str(idx)+'):', debug=debug)
        self.debugPrint('     zCoord = '+str(zCoord)+', ENERGY = '+str(e), debug=debug)
        return e
        
    # Calculate nick angle energies (all together in a list for now)
    ### TO DO: CONSIDER PRECOMPUTING THE PARTS OF THE STRUCTURE THAT CORRESPOND TO "NICKED ANGLES", AND WRITING CODE TO LOOK UP THE ANGLE FOR EACH, INDEPENDENTLY!!!
    ### TO DO: DECIDE WHETHER TO USE 1e100 AS THE ENERGY FOR UNSATISFIED ANGLE CONSTRAINTS, OR THE SQUARED ERROR!!!
    def calculateAllNickedAngleEnergies(self, rg, this_structure):
        if not self.params['NICKED_FLAG']:
            return []
        else:
            all_nicked_angle_energies = []
            nicked_angles_info = rg.computeNickedAngles(this_structure)
            for (key, angle) in nicked_angles_info.items():
                #e = 1e100 if angle > self.params['NICKEDANGLE_UPPER_BOUND'] else 0.0
                e = self.params['ENERGYWEIGHT_NICKEDANGLE'] * ((self.params['NICKEDANGLE_UPPER_BOUND'] - angle) ** 2) if angle > self.params['NICKEDANGLE_UPPER_BOUND'] else 0.0
                all_nicked_angle_energies.append(e)
            return all_nicked_angle_energies

    ########################################################################################################################################################################

    # Calculate energies for region graph, given current structure.
    # NB: don't need to deal with tether constraints: these are implicit!!!
    def calculateEnergiesForStructure(self, rg, this_structure, debug=False):
        #########################################################################################################
        # Gather all energy values in a list, for now
        es = []
        #########################################################################################################
        # Loop over edges, adding energy values for single-stranded and double-stranded edge constraints
        for (idx,edge) in enumerate(rg.edge_list):
            es.append(self.calculateEdgeLengthEnergy(edge, this_structure, idx=idx, debug=debug))
        #########################################################################################################
        # Loop over vertexes, adding energy values for all z-coordinate constraints
        for (idx,v) in enumerate(rg.vertices_list):
            es.append(self.calculateVertexZCoordEnergy(v, this_structure, idx=idx, debug=debug))
        #########################################################################################################
        # Loop over nicks, checking that all nicked angle constraints are satisfied
        # NB: THE LOCATIONS OF THE NICKS ARE CALCULATED WITHIN THIS FUNCTION; FIX THIS!?!
        es += self.calculateAllNickedAngleEnergies(rg, this_structure)
        #########################################################################################################
        # Return list of energy values
        return es

    # Calculate energies for region graph, given params array and list of sampling actions.
    # NB: don't need to deal with tether constraints: these are implicit!!!
    def calculateEnergies(self, rg, paramsArray, samplingActions, debug=False):
        #########################################################################################################
        self.debugPrint('In calculateEnergies; paramsArray='+str(paramsArray), debug=debug)
        #########################################################################################################
        # Reassemble a "sampled_structure" object from the two coordinate arrays
        this_structure = reconstructCoords(samplingActions, paramsArray)
        self.debugPrint('>> this_structure = '+str(this_structure), debug=debug)
        #########################################################################################################
        # Call the method that does this based ob the reconstructed structure!
        es = self.calculateEnergiesForStructure(rg, this_structure, debug=debug)
        #########################################################################################################
        # Return list of energy values
        self.debugPrint('>> Final list of energies: '+str(es), debug=debug)
        return es

    # Version initially used with basinhopping, which doesn't include an explicit check for bounds on the parameters...
    # NB: I THINK ONE CAN BE IMPLEMENTED, USING THE "ACCEPT_TEST" FUNCTION, BUT IT SEEMS TO RUN SLOWER...
    def calculateExplicitBoundsEnergies(self, paramsArray, bounds):
        ebes = []
        (lowerBounds, upperBounds) = bounds
        for (x, lb, ub) in zip(paramsArray, lowerBounds, upperBounds):
            ebes += [0.0] if lb <= x <= ub else [1e100] ## NB: Can't just overwrite energies in the list, as the params and energies don't correspond directly!
        return ebes
    
    def calculateEnergies_ExplicitBoundsEnergies(self, rg, paramsArray, samplingActions, bounds, debug=False):
        this_structure = reconstructCoords(samplingActions, paramsArray)
        es = self.calculateEnergiesForStructure(rg, this_structure, debug=debug)
        ebes = self.calculateExplicitBoundsEnergies( paramsArray, bounds)
        return es + ebes
        
    # Function to minimize sampled coordinates (includes definition of energy function!!!)
    def minimizeSample(self, rg, sampled_structures, samplingActions, debug=False):
        # NB: the "initialParamsArray", extracted from samplingActions here, is what is optimized over
        initialParamsArray = mkParamsArrayFromSamplingActions(samplingActions)
        #####
        # self.debugPrint("In minimizeSample...", debug=debug)
        # self.debugPrint("region graph: "+str(rg), debug=debug)
        # self.debugPrint("sampled_structures: "+str(sampled_structures), debug=debug)
        # self.debugPrint("rg.tethers_list: "+str(rg.tethers_list), debug=debug)
        # self.debugPrint('*************************', debug=debug)
        # for v in rg.vertices_list:
        #     self.debugPrint(str(v)+' --- '+str(rg.isTethered(v))+' --- '+str(rg.getVertexTether(v)), debug=debug)
        #     self.debugPrint(sampled_structures[(str(v))][0], debug=debug)
        #     self.debugPrint(sampled_structures[(str(v))][0].z, debug=debug)
        # self.debugPrint('*************************', debug=debug)
        # for (k,v) in sampled_structures.items():
        #     self.debugPrint(str(k)+' --- '+str(v), debug=debug)
        # self.debugPrint('*************************', debug=debug)
        # self.debugPrint('samplingActions: '+str(samplingActions), debug=debug)
        # self.debugPrint('initialParamsArray: '+str(initialParamsArray), debug=debug)
        # self.debugPrint('*************************', debug=debug)
        # s2 = reconstructCoords(samplingActions, initialParamsArray)
        # for (k,v) in s2.items():
        #     self.debugPrint(str(k)+' --- '+str(v), debug=debug)
        # del s2
        # self.debugPrint('*************************', debug=debug)        
        #####
        paramsHistory = [initialParamsArray]
        lowestEnergyFound = np.inf
        if self.params['MINIMIZER_METHOD'] == 'least_squares':
            bounds = mkParamsBoundsFromSamplingActions(samplingActions)
            allEnergiesFn = lambda paramsArray: self.calculateEnergies(rg, paramsArray, samplingActions, debug=debug)
            eFn = lambda paramsArray: sum(allEnergiesFn(paramsArray))
            callbackFn = lambda intermediate_result: paramsHistory.append(intermediate_result.x)
            res = sp.optimize.least_squares(eFn, initialParamsArray, method='trf', callback=callbackFn, bounds=bounds)
        ################################################################################################################################################
        # THIS VERSION ENFORCES PARAMETER BOUNDS VIA ADDITIONAL ENERGIES... (SEEMS TO RUN FASTER!!!)
        elif self.params['MINIMIZER_METHOD'] == 'basinhopping':
            bounds = mkParamsBoundsFromSamplingActions(samplingActions)
            allEnergiesFn = lambda paramsArray: self.calculateEnergies_ExplicitBoundsEnergies(rg, paramsArray, samplingActions, bounds, debug=debug)
            eFn = lambda paramsArray: sum(allEnergiesFn(paramsArray))
            reshuffledBounds = list(zip(bounds[0], bounds[1]))
            def callbackFn(x, f, accept):
                nonlocal lowestEnergyFound
                # Only save params to the history when the step is accepted! (And the energy is smaller than our lowest-energy state seen so far...)
                if accept:
                    if f < lowestEnergyFound:
                        lowestEnergyFound = f
                        paramsHistory.append(x)
                # If found an energy of zero, quit now rather than trying to get it any lower!
                if f == 0.0:
                    return True
            (lowerBounds, upperBounds) = bounds
            bhseed = self.prng.randint(0, int(1e100)) # Use self.prng to seed the rng for basinhopping. So it is all deterministic, with just one seed...
            res = sp.optimize.basinhopping(eFn, initialParamsArray, minimizer_kwargs={'method':'BFGS', 'bounds':reshuffledBounds},
                                           callback=callbackFn, rng=bhseed)
        ################################################################################################################################################
        # # THIS VERSION ENFORCES PARAMETER BOUNDS WITHIN AN "ACCEPT TEST" FUNCTION... (SEEMS TO RUN SLOWER!!!)
        # elif self.params['MINIMIZER_METHOD'] == 'basinhopping':
        #     bounds = mkParamsBoundsFromSamplingActions(samplingActions)
        #     allEnergiesFn = lambda paramsArray: self.calculateEnergies(rg, paramsArray, samplingActions, debug=debug)
        #     eFn = lambda paramsArray: sum(allEnergiesFn(paramsArray))
        #     reshuffledBounds = list(zip(bounds[0], bounds[1]))
        #     def callbackFn(x, f, accept):
        #         nonlocal lowestEnergyFound
        #         # Only save params to the history when the step is accepted! (And the energy is smaller than our lowest-energy state seen so far...)
        #         if accept:
        #             if f < lowestEnergyFound:
        #                 lowestEnergyFound = f
        #                 paramsHistory.append(x)
        #         # If found an energy of zero, quit now rather than trying to get it any lower!
        #         if f == 0.0:
        #             return True
        #     (lowerBounds, upperBounds) = bounds
        #     def enforceBoundsacceptTestFn(f_new, x_new, f_old, x_old):
        #         for (x, lb, ub) in zip(x_new, lowerBounds, upperBounds):
        #             if not(lb <= x <= ub):
        #                 return False
        #         return True
        #     bhseed = self.prng.randint(0, int(1e100)) # Use self.prng to seed the rng for basinhopping. So it is all deterministic, with just one seed...
        #     res = sp.optimize.basinhopping(eFn, initialParamsArray, minimizer_kwargs={'method':'BFGS', 'bounds':reshuffledBounds},
        #                                    callback=callbackFn, rng=bhseed, accept_test=enforceBoundsacceptTestFn)
        ################################################################################################################################################
        else:
            assert False
        self.debugPrint(res, debug=debug)
        self.debugPrint(res.x, debug=debug)
        minimizedParamsArray = res.x
        minimizedIndividualEnergies = allEnergiesFn(minimizedParamsArray)
        minimizedStructure = reconstructCoords(samplingActions, minimizedParamsArray)
        minimizedTotalEnergy = eFn(minimizedParamsArray)
        energyHistory = [allEnergiesFn(p) for p in paramsHistory]
        ## IT'S CONVENIENT TO BE ABLE TO SWITCH THESE DEBUG PRINTS ON SEPARATELY, IF NEEDED...
        energy_debug = debug
        histories_debug = debug
        if histories_debug:
            self.debugPrint('******* Printing energy history: ********', debug=histories_debug)
            for e in energyHistory:
                self.debugPrint(e, debug=minimizerDebug)
            self.debugPrint('******* Printing params history: ********', debug=histories_debug)
            for p in paramsHistory:
                self.debugPrint(p, debug=minimizerDebug)
            self.debugPrint('******* Printing coords history: ********', debug=histories__debug)
            for p in paramsHistory:
                self.debugPrint(reconstructCoords(samplingActions, p), debug=histories_debug)
        if energy_debug:
            ## NB: THE FOLLOWING ASSUMES A CERTAIN ORDERING OF THE ENERGIES PRODUCED BY THE OPTIMIZER!!!
            ##     (OPTIMIZERS THAT IMPLEMENT BOUNDS VIA ENERGIES SHOULD ADD THOSE AT THE END, SO THIS SHOULD STILL WORK OK...)
            nicked_angles_info = rg.computeNickedAngles(sampled_structures) if self.params['NICKED_FLAG'] else {}
            assert len(minimizedIndividualEnergies) == len(rg.edge_list) + len(rg.vertices_list) + len(nicked_angles_info)
            for (edx,edge) in enumerate(rg.edge_list): ## EDX SHOULD MATCH THE INDEXES OF THE GENERATED EDGE LENGTH CONSTRAINTS, FROM ABOVE!!!
                if (edge.doubleStranded):
                    edgeTypeStr = 'dsDNA'
                    min_len = edge.totalNucleotideLength * self.params['DS_LENGTH']
                    max_len = edge.totalNucleotideLength * self.params['DS_LENGTH']
                else:
                    edgeTypeStr = 'ssDNA'
                    min_len = 0.0
                    max_len = edge.totalNucleotideLength * self.params['SS_LENGTH']
                c1 = minimizedStructure[str(edge.v1)][0]
                c2 = minimizedStructure[str(edge.v2)][0]
                actual_len = (((c1.x - c2.x) ** 2) + ((c1.y - c2.y) ** 2) + ((c1.z - c2.z) ** 2)) ** 0.5
                thisStr = f'Edge index {edx}, between {edge.v1} and {edge.v2}: type={edgeTypeStr}, min_len={min_len}, max_len={max_len}, ACTUAL_LEN={actual_len}, ENERGY={minimizedIndividualEnergies[edx]}'
                self.debugPrint(thisStr, debug=energy_debug)
            for (idx,v) in enumerate(rg.vertices_list):
                vdx = idx + len(rg.edge_list) ## VDX SHOULD MATCH THE INDEXES OF THE GENERATED VERTEX Z-COORD CONSTRAINTS, FROM ABOVE!!!
                z_coord = minimizedStructure[str(v)][0].z
                thisStr = f'Vertex index {idx}, labels={v}, COORDS={minimizedStructure[str(v)][0]}, Z_COORD={z_coord}, ENERGY={minimizedIndividualEnergies[vdx]}'
                self.debugPrint(thisStr, debug=energy_debug)
            for (idx,(key, angle)) in enumerate(nicked_angles_info.items()):
                adx = idx + len(rg.edge_list) + len(rg.vertices_list)
                thisStr = f'Nicked angle with key {key}, ANGLE = {angle}, ENERGY={minimizedIndividualEnergies[adx]}'
                self.debugPrint(thisStr, debug=energy_debug)
        self.debugPrint(f'INITIAL ENERGY VALUE: {eFn(initialParamsArray)}; FINAL ENERGY VALUE: {eFn(minimizedParamsArray)}', debug=energy_debug)
        minimizerResult = {'minimizedTotalEnergy': minimizedTotalEnergy,
                           'minimizedIndividualConstraintEnergies': minimizedIndividualEnergies,
                           'minimizedParamsArray': minimizedParamsArray,
                           'minimizedStructure': minimizedStructure,
                           'samplingActions':samplingActions,
                           'paramsHistory':paramsHistory}
        return minimizerResult

