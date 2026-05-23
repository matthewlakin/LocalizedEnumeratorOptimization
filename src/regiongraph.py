
##########################################################################################
# 
# Copyright (C) 2024-2026 Matthew Lakin, Sarika Kumar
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

try:
    import graphviz
    GraphvizAvailable = True
except:
    GraphvizAvailable = False

from structures import CartesianCoords
import math
import lib
import numpy as np


#
# Classes and functions to translate strand graph to region graph.
#

# Class to represent end position of any strand as a pair (s,w) where s is the site and w is a tag w ∈ {5', 3'}
class Position:
    
    def __init__(self, site, tag):
        self.s = site
        self.w = tag

    def __str__(self):
        return self.__repr__()

    def __repr__(self):
        return str(self.s) +" "+ str(self.w) 

    def __metric__(self):
        return (self.s, self.w)
    
    def __eq__(self, other):
        if isinstance(other, Position):
            return self.__metric__() == other.__metric__()
        else:
            return False

    def __ne__(self, other):
        return not self.__eq__(other)

    def __lt__(self, other):
        assert isinstance(other, Position)
        return self.__metric__() < other.__metric__()

    def __gt__(self, other):
        assert isinstance(other, Position)
        return self.__metric__() > other.__metric__()

    def __le__(self, other):
        return self.__lt__(other) or self.__eq__(other)

    def __ge__(self, other):
        return self.__gt__(other) or self.__eq__(other)


############################################################################################################
# Class to represent regions implemented for representing condensing the graph and generating constraints.
#

class Region:

    def __init__(self, sites, comp_sites, totalNucleotideLength, label, tether_info):
        self.sites = sites
        self.comp_sites = comp_sites
        self.totalNucleotideLength = totalNucleotideLength
        self.label = label
        self.tether_info = tether_info

    def __str__(self):
        return self.__repr__()

    def __repr__(self):
        return '{Region: '+ str(self.sites) + "_" + str(self.comp_sites) + "_totalNtLen:" + str(self.totalNucleotideLength) + "_tether_info:" + str(self.tether_info) + '}'

    def __metric__(self):
        return (self.sites, self.comp_sites, self.totalNucleotideLength)
    
    def __eq__(self, other):
        if isinstance(other, Region):
            return self.__metric__() == other.__metric__()
        else:
            return False

    def __ne__(self, other):
        return not self.__eq__(other)

    def __lt__(self, other):
        assert isinstance(other, Region)
        return self.__metric__() < other.__metric__()

    def __gt__(self, other):
        assert isinstance(other, Region)
        return self.__metric__() > other.__metric()

    def __le__(self, other):
        return self.__lt__(other) or self.__eq__(other)

    def __ge__(self, other):
        return self.__gt__(other) or self.__eq__(other)

    def isBoundRegion(self):
        return False if self.comp_sites is None else True

    def getRegionLabel(self):
        return self.label

    def regionsites(self):
        if self.isBoundRegion():
            return (self.sites + self.comp_sites)
        else:
            return self.sites
 
############################################################################################################

class RegionEdge:

    def __init__(self, v1, v2, doubleStranded, label, totalNucleotideLength):
        self.v1 = v1
        self.v2 = v2
        self.doubleStranded = doubleStranded
        self.label = label
        self.totalNucleotideLength = totalNucleotideLength

    def getLength(self):
        return self.totalNucleotideLength

    # Make a string representation of this region edge.
    def __str__(self):
        return self.__repr__()

    def __repr__(self):
        return '{v1='+str(self.v1)+', v2='+str(self.v2)+', dsDNA='+str(self.doubleStranded)+', label='+str(self.label)+', totalNtLen='+str(self.totalNucleotideLength)+'}'

############################################################################################################
############################################################################################################

class RegionGraph:

    def __init__(self, vertices_list, edge_list, region_list):
        self.vertices_list = vertices_list    # Type: list<list<regiongraph.Position>>
        self.edge_list = edge_list            # Type: list<regiongraph.RegionEdge>
        self.region_list = region_list        # Type: list<regiongraph.Region>
        self.tethers_list = self.getTethers() # Type: list<tuple<list<regiongraph.Position>, tuple<float, float>>>
        self.nicks_list = self.findNicks()    # Type: list<tuple<tuple<regiongraph.Position (list?) x3>, tuple<RegionEdge x2>>>

    # Finding all of the tethers (used in the initializer!)
    def getTethers(self):
        tether_list = []
        # Go through the list of edges once and record the tethers.
        for region in self.region_list:
            for s, teth in region.tether_info:
                for v in self.vertices_list:
                    if ((teth[0] == '5prime' and (Position(s, "5'") in v)) or (teth[0] == '3prime' and (Position(s, "3'") in v))) :
                        tether_list.append((v, (teth[1][0], teth[1][1])))
        return tether_list

    # Make a string representation of this region graph.
    def __str__(self):
        return self.__repr__()

    def __repr__(self):
        return '{{\n  vertices_list: '+str(self.vertices_list)+'\n  edge_list: '+str(self.edge_list)+'\n  region_list: '+str(self.region_list)+'\n  tethers_list: '+str(self.tethers_list)+'\n}}'

    # Get the tether coord associated with a vertex, if any
    def getVertexTether(self, v): 
        for (tethered_vtxlist, tether_coord) in self.tethers_list:
            for vtx in v:
                if vtx in tethered_vtxlist:
                    return tether_coord ## --- NB: what if there are several!?!?!
        return None

    # Make a graphical representation of this region graph.
    def makeGraphicalRepresentation(self):

        if not GraphvizAvailable:
            lib.error('Graphviz module not available!')

        d = graphviz.Graph('d') 
        d.attr('node')

        for v in self.vertices_list:
            teth = getVertexTether(v)
            if(teth is None):
                vertex_label = str(' ')
            else:
                vertex_label = str(teth)
            d.node(str(v), label= vertex_label, width='0.001', height='0.001',
                    fontname='Arial',shape = 'circle',  xlabel = str(v))

        for e in self.edge_list:
            thisColor = 'black:black' if e.doubleStranded else 'black'
            d.edge(str(e.v1), str(e.v2), color = thisColor, label = str(e.label))
        return d

    # Display graphical representation of this region graph.
    def displayRepresentation(self):
        try:
            testJupyter = display
            useGraphviz = True
        except NameError:
            useGraphviz = False
        if useGraphviz:
            display(self.makeGraphicalRepresentation())

    #Finding the vertexes with maximum degree
    def findMaxDegreeVertices(self):
        vertex_degree = {}
        # Go through the list of edges once and record the degree of vertexes in a dict.
        for edge in self.edge_list:
            for v in [edge.v1, edge.v2]:
                if(str(v) in vertex_degree.keys()):
                    item = vertex_degree[str(v)]
                    vertex_degree[str(v)] = (v, (item[1] + 1))
                else:
                    vertex_degree[str(v)] = (v, 1)
        # Find the vertexes with maximum degree
        max_deg_vertices = []
        max_value = 0
        for k, val in vertex_degree.values():
            if (val > max_value):
                max_deg_vertices = [k]
                max_value = val
            elif(val == max_value):
                max_deg_vertices.append(k)
        return max_deg_vertices

    # Return true / false depending on whether given vertex has a tether associated with it.
    def isTethered(self, v):
        return False if self.getVertexTether(v) is None else True

    # Get ordered coordinate arrays for tethered / nontethered, given a sampled_structures dict.
    # Needed for input to minimizer used for structure optimization.
    # #######################################################################################################################################
    # vvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv
    # NB: PROBABLY WON'T NEED THIS ANY MORE, IF THE NEW VERSION WORKS!!!
    # ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
    # #######################################################################################################################################
    def getOrderedCoordinateArrays(self, sampled_structures):
        untetheredVertexIdxs = [idx for (idx,v) in enumerate(self.vertices_list) if not self.isTethered(v)]
        untetheredVertexes = [v for v in self.vertices_list if not self.isTethered(v)]
        assert len(untetheredVertexIdxs) == len(untetheredVertexes)
        tetheredVertexIdxs = [idx for (idx,v) in enumerate(self.vertices_list) if self.isTethered(v)]
        tetheredVertexes = [v for v in self.vertices_list if self.isTethered(v)]
        assert len(tetheredVertexIdxs) == len(tetheredVertexes)
        untetheredVertexCoordsList = []
        for idx in untetheredVertexIdxs:
            thisCoord = sampled_structures[str(self.vertices_list[idx])][0]
            untetheredVertexCoordsList += [thisCoord.x, thisCoord.y, thisCoord.z]
        untetheredVertexCoordsArray = np.array(untetheredVertexCoordsList)
        tetheredVertexCoordsList = []
        for idx in tetheredVertexIdxs:
            thisCoord = sampled_structures[str(self.vertices_list[idx])][0]
            tetheredVertexCoordsList += [thisCoord.x, thisCoord.y, thisCoord.z]
        tetheredVertexCoordsArray = np.array(tetheredVertexCoordsList)
        return {'untetheredVertexIdxs': untetheredVertexIdxs,
                'untetheredVertexes': untetheredVertexes,
                'untetheredVertexCoordsArray': untetheredVertexCoordsArray,
                'tetheredVertexIdxs': tetheredVertexIdxs,
                'tetheredVertexes': tetheredVertexes,
                'tetheredVertexCoordsArray': tetheredVertexCoordsArray}

    # Reassemble a sampled_structures dict from ordered coordinate arrays or tethered / nontethered.
    # Needed to interpret output from minimizer used for structure optimization.
    # NB: this "reassembly" process loses any information stored in the second part of the vertex (related to vectors and angles from the sampling process...)
    #      \--->IS THIS A PROBLEM???
    # #######################################################################################################################################
    # vvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv
    # NB: PROBABLY WON'T NEED THIS ANY MORE, IF THE NEW VERSION WORKS!!!
    # ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
    # #######################################################################################################################################
    def reassembleSampledStructure(self, untetheredVertexCoordsArray, tetheredVertexCoordsArray):
        untetheredVertexIdxs = [idx for (idx,v) in enumerate(self.vertices_list) if not self.isTethered(v)]
        assert len(untetheredVertexCoordsArray) == (len(untetheredVertexIdxs) * 3)
        tetheredVertexIdxs = [idx for (idx,v) in enumerate(self.vertices_list) if self.isTethered(v)]
        assert len(tetheredVertexCoordsArray) == (len(tetheredVertexIdxs) * 3)
        sampled_structures = {}
        for (idx, vertexID) in enumerate(untetheredVertexIdxs):
            vertex = self.vertices_list[vertexID]
            assert str(vertex) not in sampled_structures
            x = untetheredVertexCoordsArray[(3*idx)]
            y = untetheredVertexCoordsArray[(3*idx)+1]
            z = untetheredVertexCoordsArray[(3*idx)+2]
            sampled_structures[str(vertex)] = (CartesianCoords(x, y, z), None)
        for (idx, vertexID) in enumerate(tetheredVertexIdxs):
            vertex = self.vertices_list[vertexID]
            assert str(vertex) not in sampled_structures
            x = tetheredVertexCoordsArray[(3*idx)]
            y = tetheredVertexCoordsArray[(3*idx)+1]
            z = tetheredVertexCoordsArray[(3*idx)+2]
            sampled_structures[str(vertex)] = (CartesianCoords(x, y, z), None)
        return sampled_structures
            

    # Compute a representation of which edge intersections at which vertexes are nicks for this region graph.
    # This should only need to be called once, in the constructor. (I suppose, if the RegionGraph object were updated in-place, it should be recomputed, but I don't think that happens...)
    def findNicks(self):
        nicks = []
        for (idx1,e1) in enumerate(self.edge_list):
            for (idx2,e2) in enumerate(self.edge_list):
                if (idx1 < idx2) and (e1 != e2): ## NB: maybe don't need the "e1 != e2" part...
                    if((not (e1.v1 == e1.v2 or e2.v1 == e2.v2)) and (e1.doubleStranded and e2.doubleStranded)):#self.isNickedRegion(e1, e2)): ## MAYBE ALSO REQUIRE THAT THE DEGREE OF THE VERTEX IS PRECISELY TWO!?!
                        this_nick = None
                        ### NB: DO WE ALSO NEED TO TEST THAT THERE ARE ONLY THE TWO EDGES INTERSECTING AT THAT POINT?
                        ###     IF NOT, IT COULD BE ARGUED THAT IT'S NOT REALLY A NICK, BUT RATHER SOME KIND OF N-ARMED JUNCTION (WITH N>2)...
                        if e1.v1 == e2.v1:
                            this_nick = ((e1.v1, e1.v2, e2.v2), (e1, e2)) # NB: first 3 should be in correct order for feeding coords to "computeAngleBetweenRegions" (CENTRAL VERTEX IS FIRST), last 2 are just to find the edges for plotting
                        elif e1.v1 == e2.v2:
                            this_nick = ((e1.v1, e1.v2, e2.v1), (e1, e2))
                        elif e1.v2 == e2.v1:
                            this_nick = ((e1.v2, e1.v1, e2.v2), (e1, e2))
                        elif e1.v2 == e2.v2:
                            this_nick = ((e1.v2, e1.v1, e2.v1), (e1, e2))
                        if this_nick is not None:
                            nicks.append(this_nick)
        return nicks

    # Factoring this out here, though maybe this (or the "computeAngleBetweenRegions" function) is not even needed...
    def computeSingleNickedAngle(self, nick_vertexes, sampled_structures): # NB: assumes v1 is the center of the nick
        (v1, v2, v3) = nick_vertexes
        coord1 = sampled_structures[str(v1)][0]
        coord2 = sampled_structures[str(v2)][0]
        coord3 = sampled_structures[str(v3)][0]
        return computeAngleBetweenRegions(coord1, coord2, coord3)
    
    # TO DO: THIS CURRENTLY RETURNS A DICT FOR BACKWARD COMPATABILITY. SHOULD BE EASY ENOUGH TO JUST RETURN THE LIST OF NICK ANGLES CORRESPONDING TO SELF.NICKS_LIST...
    def computeNickedAngles(self, sampled_structures):
        nick_angles = {}
        for (nick_vertexes, nick_edges) in self.nicks_list:
            (e1, e2) = nick_edges
            key = (str(e1.label), str(e2.label))
            nick_angles[key] = self.computeSingleNickedAngle(nick_vertexes, sampled_structures)
        return nick_angles
    
    # #################################################################################################################################################################
    # #################################################################################################################################################################
    # #################################################################################################################################################################
    # ### THIS IS THE OLD VERSION OF THIS CODE: IT LOCATES THE NICKS EACH TIME, AND THEN COMPUTES THE ANGLES.
    # ### THEY ARE STORED IN A DICT, WHICH IS NOT NECESSARY.
    # #################################################################################################################################################################
    # #################################################################################################################################################################
    # #################################################################################################################################################################
    # # Compute the angle between the double bonded regions.
    # def computeNickedAngles(self, sampled_structures):
    #     ## print(sampled_structures) ## <--- dict mapping str(vertex) to a CartesianCoords
    #     ## print(self.vertices_list)    ## <--- these are the things that are used as keys into the sampled_structures dict
    #     ## print(self.nicks_list)
    #     nicked_angles = {}     
    #     for (idx1,e1) in enumerate(self.edge_list):
    #         for (idx2,e2) in enumerate(self.edge_list):
    #             #if (e1 != e2):
    #             if (idx1 < idx2) and (e1 != e2): ## NB: maybe don't need the "e1 != e2" part...
    #                 if((not (e1.v1 == e1.v2 or e2.v1 == e2.v2)) and (e1.doubleStranded and e2.doubleStranded)):#self.isNickedRegion(e1, e2)): ## MAYBE ALSO REQUIRE THAT THE DEGREE OF THE VERTEX IS PRECISELY TWO!?!
    #                     coord1 =  sampled_structures[str(e1.v1)][0]
    #                     coord2 =  sampled_structures[str(e1.v2)][0]
    #                     coord3 =  sampled_structures[str(e2.v1)][0]
    #                     coord4 =  sampled_structures[str(e2.v2)][0]
    #                     theta = None
    #                     ### NB: DO WE ALSO NEED TO TEST THAT THERE ARE ONLY THE TWO EDGES INTERSECTING AT THAT POINT?
    #                     ###     IF NOT, IT COULD BE ARGUED THAT IT'S NOT REALLY A NICK, BUT RATHER SOME KIND OF N-ARMED JUNCTION (WITH N>2)...
    #                     if(coord1 == coord3):
    #                         assert e1.v1 == e2.v1
    #                         theta = computeAngleBetweenRegions(coord1, coord2, coord4)
    #                     elif(coord1 == coord4): ## NB: ARE THESE BRANCHES MUTUALLY EXCLUSIVE??? (COULD YOU HAVE TWO NICKS FORMING BETWEEN SAME TWO DSDNA DUPLEXES AT THE SAME POINT? I THINK NOT...)
    #                         assert e1.v1 == e2.v2
    #                         theta = computeAngleBetweenRegions(coord1, coord2, coord3)
    #                     elif(coord2 == coord3):
    #                         assert e1.v2 == e2.v1
    #                         theta = computeAngleBetweenRegions(coord2, coord1, coord4)
    #                     elif(coord2 == coord4):
    #                         assert e1.v2 == e2.v2
    #                         theta = computeAngleBetweenRegions(coord2, coord1, coord3)
    #                     if (theta is not None):
    #                         nicked_angles[str(e1.label) + str(e2.label)] = theta ## NB: e1.label and e2.label are just indexes given to the edges when they are created... (Could be a pair. but, don't even need a dict here???)
    #     #print('nicked angles computed: '+str(nicked_angles)) ## <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
    #     return nicked_angles
    # #################################################################################################################################################################
    # #################################################################################################################################################################
    # #################################################################################################################################################################

###########################################################

# Following functions were formerly in the RegionMapping class

# Returns the set of position located at 5' end of given region r 
# In single stranded case, there is only one 5' 
# In double stranded case, the function returns 5' of one end and 5' of complementary strand. 
def five_prPosns(r):
    if r.isBoundRegion():
        return [Position(r.sites[0], "5'"), Position(r.comp_sites[-1], "5'")]
    else:
        return [Position(r.sites[0], "5'")]

# Returns the set of position located at 3' end of given region r  
def three_prPosns(r):
    if r.isBoundRegion():
        return [Position(r.sites[-1], "3'"), Position(r.comp_sites[0], "3'")]
    else:
        return [Position(r.sites[-1], "3'")]

# A and B are the two ends of the regions. 
# This function returns the set of positions at one end of the region
def APosns(r):
    if r.isBoundRegion():
        if (r.sites[0] < r.comp_sites[-1]):
            return [Position(r.sites[0], "5'"), Position(r.comp_sites[0], "3'")]
        elif (r.comp_sites[-1] < r.sites[0]):
            return [Position(r.comp_sites[-1], "5'"), Position(r.sites[-1], "3'")]
        else:
            assert False
    else:
        return [Position(r.sites[0], "5'")]

# This function returns the set of positions at other end of the region. 
def BPosns(r):
    if r.isBoundRegion():
        if (r.sites[-1] < r.comp_sites[0]):
            return [Position(r.sites[-1], "3'"), Position(r.comp_sites[-1], "5'")]
        elif (r.comp_sites[0] < r.sites[-1]):
            return [Position(r.comp_sites[0], "3'"), Position(r.sites[0], "5'")]
        else:
            assert False
    else:
        return [Position(r.sites[-1], "3'")]

# This function makes a check of rules while creating the region graph. 
# These rules are defined in the document. 
def check_rules(v1, v2, region_list, debug=False):
    def debugPrint(x):
        if debug:
            print(x)
    for p1 in v1:
        for p2 in v2:                          
            for i in range(len(region_list)):
                if(p1 in APosns(region_list[i]) and
                   p1 in five_prPosns(region_list[i]) and
                   p2 in APosns(region_list[i]) and
                   p2 in three_prPosns(region_list[i])):
                    return True
                if(p1 in BPosns(region_list[i]) and
                   p1 in five_prPosns(region_list[i]) and
                   p2 in BPosns(region_list[i]) and
                   p2 in three_prPosns(region_list[i])):
                    return True
                if((p1.s.v == p2.s.v) and ((p1.s.n - 1  == p2.s.n) and p1.w == "5'" and p2.w == "3'")):
                    return True
                if((p1.s.v == p2.s.v) and (p1.s.n + 1 == p2.s.n) and (p1.w == "3'" and p2.w == "5'")):
                    return True
    return False

####################################################################################################

# Check to find which vertex from vertices_list contains ALL the positions from posns, if any.
# In a well-constructed region graph, all positions from posns should be in the same vertex.
def findVertexContainingPosns(vertices_list, posns):
    for v1 in vertices_list:
        flag = True
        for p1 in posns:
            if (v1 != []) and (p1 not in v1):
                flag = False
        if (flag):
            return v1
    return None # Flags an error (should not happen in a well-constructed region graph). Dealt with at call site.

# Main function to create region graph from a given strand graph.
def regionGraphFromStrandGraph(sg, debug=False):
    assert sg.isConnected()
    """Creating region graph from strand graph"""
    vertices_list = [] 
    edge_list = []
    region_list = condenseStrandGraphToRegionList(sg) ## TO DO --- FOLD THIS FUNCTION IN HERE.


    ######## Find all positions at end of some region in the list ##########
    all_posns = []
    for i in range(len(region_list)):
        all_posns += five_prPosns(region_list[i])
        all_posns += three_prPosns(region_list[i])
    all_posns = sorted(all_posns)
  
    ######## Create Vertices ##########
    for j in range(len(all_posns)):
        vertices_list.append([all_posns[j]])

    ####### Merge Vertices ########
    while (True):
        merged = False
        for v1 in vertices_list:
            for v2 in vertices_list:
                    if (v1 != v2):
                        if(check_rules(v1, v2, region_list)):
                            v1 += v2
                            vertices_list.remove(v2)
                            merged = True

        if(not merged):
            break
    ######### create edges #############
    for i in range(len(region_list)):
        v1 = findVertexContainingPosns(vertices_list, APosns(region_list[i]))
        v2 = findVertexContainingPosns(vertices_list, BPosns(region_list[i]))
        assert (v1 is not None and v2 is not None)
        edge_list.append(RegionEdge(v1, v2, region_list[i].isBoundRegion(), i, region_list[i].totalNucleotideLength))       

    return RegionGraph(vertices_list, edge_list, region_list)

# This function condenses the given sites into a list of regions.
# NB: this function is only called from the regionGraphFromStrandGraph function above,
# and could arguably just be folded into that function as it has no meaning beyond that context.
# TO DO: FIX THIS!!!
def condenseStrandGraphToRegionList(sg, debug=False):
    def debugPrint(x):
        if debug:
            print(x)
    totalNucleotideLength = 0
    regions = []
    visited_sites= []
    sites = sg.getSites()
    i = 0
    label = 0
    while(i < len(sites)):
        tether_info = []
        # Single stranded case
        if(not sg.siteIsBound(sites[i])):
            reg_ssDNA = [sites[i]]
            tether_info = addTethers(sg, sites[i], None, tether_info)
            debugPrint(sites[i])
            debugPrint(sg.getDomain(sites[i]).name)
            #totalNucleotideLength = sg.getDomain(sites[i]).domainNucleotideLength
            totalNucleotideLength = sg.domainLength[str(sg.getDomain(sites[i]).name)][1]
            while(((i + 1) < len(sites)) and (sites[i].v == sites[i + 1].v) and (not sg.siteIsBound(sites[i+1]))):
                #totalNucleotideLength +=  sg.getDomain(sites[i+1]).domainNucleotideLength
                totalNucleotideLength += sg.domainLength[str(sg.getDomain(sites[i+1]).name)][1]
                reg_ssDNA.append(sites[i+1])
                tether_info = addTethers(sg, sites[i+1], None, tether_info)             
                debugPrint(i+1)
                debugPrint(sg.getDomain(sites[i+1]).name)
                i = i + 1

            regions.append(Region(reg_ssDNA, None, totalNucleotideLength, label, tether_info))
            debugPrint("label: "+str(label))
            label += 1
            visited_sites += reg_ssDNA
        else: # Double stranded case
            debugPrint(sites[i])
            debugPrint(sg.getBindingPartner(sites[i]))
            d1_comp = sg.getBindingPartner(sites[i])
            reg_dsDNA_s1 = [sites[i]]
            reg_dsDNA_s2 = [d1_comp]
            tether_info = addTethers(sg, sites[i], d1_comp, tether_info)
            debugPrint(sites[i])
            debugPrint(d1_comp)
            if((sites[i] not in visited_sites) and  (d1_comp not in visited_sites)):
                #totalNucleotideLength = sg.getDomain(sites[i]).domainNucleotideLength
                totalNucleotideLength = sg.domainLength[str(sg.getDomain(sites[i]).name)][1]
                while(((i+1) < len(sites)) and (sites[i].v == sites[i + 1].v)):
                    d2_comp = sg.getBindingPartner(sites[i + 1])
                    if((d2_comp is not None) and (d1_comp.v == d2_comp.v) and (d1_comp.n == d2_comp.n +1) and (sites[i+1] not in visited_sites and  d2_comp not in visited_sites)):
                        assert (sg.getDomain(sites[i+1]).domainNucleotideLength ==  sg.getDomain(d2_comp).domainNucleotideLength)
                        #totalNucleotideLength +=  sg.getDomain(sites[i+1]).domainNucleotideLength
                        totalNucleotideLength += sg.domainLength[str(sg.getDomain(sites[i+1]).name)][1]
                        reg_dsDNA_s1.append(sites[i + 1])
                        tether_info = addTethers(sg, sites[i+1], d2_comp, tether_info)
                        debugPrint(i+1)
                        debugPrint(sg.getDomain(sites[i+1]).name)
                        reg_dsDNA_s2.append(d2_comp)
                        debugPrint(sg.getDomain(d2_comp).name)
                        i = i + 1
                        d1_comp = d2_comp
                    else:
                        break
                regions.append(Region(reg_dsDNA_s1, reg_dsDNA_s2, totalNucleotideLength, label, tether_info))
                debugPrint("label: "+str(label))
                label += 1
                visited_sites += reg_dsDNA_s1
                visited_sites += reg_dsDNA_s2
        i = (i + 1)
    return regions

def addTethers(sg, s, comp_site, tether_info):
    if(s is not None):
        teth = sg.colors_info[sg.vertex_colors[s.v]]['tether']
        if(teth is not None and ((teth[0] == '5prime' and s.fivePrimeAdjacentSite() is None) or (teth[0] == '3prime' and s.threePrimeAdjacentSite() is None))):
            tether_info.append((s, teth))
    if(comp_site is not None):
        teth_comp = sg.colors_info[sg.vertex_colors[comp_site.v]]['tether']
        if(teth_comp is not None and ((teth_comp[0] == '5prime' and comp_site.fivePrimeAdjacentSite()  is None) or (teth_comp[0] == '3prime' and comp_site.threePrimeAdjacentSite() is None))):
            tether_info.append((s, teth_comp)) 
    return tether_info   

# This function computes the angle between the regions given their (x, y, z) coordinates.
# Returns the angle between the vectors (coord2->coord1) and (coord3->coord1),
# which should be normalized into the range between 0 and 180 degrees.
# ## NOTE: IT APPEARS THAT COORD1 IS THE _MIDDLE_ COORDINATE, WHICH IS CONFUSING...
# ## TO DO: CHECK THIS!!!
def computeAngleBetweenRegions(coord1, coord2, coord3):
    vect1 = CartesianCoords(coord2.x - coord1.x, coord2.y - coord1.y, coord2.z - coord1.z)
    vect2 =  CartesianCoords(coord1.x - coord3.x, coord1.y - coord3.y, coord1.z - coord3.z)
    vect1_mag = math.sqrt(vect1.x ** 2 + vect1.y ** 2 + vect1.z ** 2)
    vect2_mag = math.sqrt(vect2.x ** 2 + vect2.y ** 2 + vect2.z ** 2)

    assert (vect1_mag != 0 and vect2_mag != 0)
    val = (vect1.x * vect2.x + vect1.y * vect2.y + vect1.z * vect2.z) / (vect1_mag * vect2_mag)
    if (math.isclose(val, 1)):
        val = 1
    elif (math.isclose(val, -1)):
        val = -1 
    theta = math.degrees(math.acos(val)) # NB: return of acos guaranteed to be between 0 and pi, so 0 <= theta < 180 degrees.
    
    return theta
