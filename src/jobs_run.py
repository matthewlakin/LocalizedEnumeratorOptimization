
##########################################################################################
# 
# Copyright (C) 2026 Matthew Lakin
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

import json
import sys
from params import makeParamsDict
from test_and_plot import run_example
from paper_examples import *

# Ignore runtime warnings from the solver
import warnings
warnings.filterwarnings("ignore", category=RuntimeWarning)

def runJob(jobfilename):
    print(f'Starting work on {jobfilename}')
    with open(jobfilename, 'r') as f:
        job = json.load(f)
    if 'results' in job:
        print(f'{jobfilename} already contains results... skipping!')
        return
    ###############################################################################################
    # Set job info based on system type specified in job file
    ###############################################################################################
    domainLengthStr_Chatterjee = ' '.join(['toeholdDomain spcr1 length 5',
                                           'toeholdDomain spcr2 length 5',
                                           'toeholdDomain spcr3 length 5',
                                           'longDomain s length 12',
                                           'toeholdDomain a0 length 6',
                                           'toeholdDomain f length 6',
                                           'toeholdDomain x length 6',
                                           'toeholdDomain y length 6'])
    ######
    if job['job_info']['system'] == 'simple':
        domainLengthStr = 'longDomain spcr length 5 longDomain x length 30'
        structureStr = f'( [[ <tether(0,0) spcr x> | <tether({job["job_info"]["distance"]},0) spcr x*> ]])'
        def addExtraResultInfo(crn, resultInfo):
            assert 'binding_reaction_enumerated' not in resultInfo
            resultInfo['binding_reaction_enumerated'] = resultInfo['numElementaryReactions'] == 1
    ######
    elif job['job_info']['system'] == 'chatterjee_2stators':
        domainLengthStr = domainLengthStr_Chatterjee
        structureStr = ' | '.join(['( <s a0^>',
                                   '[[<tether(0,0) spcr1^ a0^* s*!i1 f^ s!i1>',
                                   f'<tether({job["job_info"]["distance"]},0) spcr2^ x^* s*!i3 y^ s!i3> ]]',
                                   '<s!i2 x^ s*!i2 f^*>',
                                   '<s*!i4 y^*>',
                                   '<s!i4> )'])
        targetSpecies = getSingleSpecies('( <s> )', domainLengthStr)
        def addExtraResultInfo(crn, resultInfo):
            assert 'cascade_completed' not in resultInfo
            resultInfo['cascade_completed'] = crn.speciesIsIrreversibleProduct(targetSpecies)
            if job['job_info']['distance'] == 10.88:
                resultInfo['expected_num_reactions_found'] = (resultInfo['numElementaryReactions'] == 15)
            elif job['job_info']['distance'] == 21.76:
                resultInfo['expected_num_reactions_found'] = (resultInfo['numElementaryReactions'] == 8)
            else:
                assert False
    ######
    elif job['job_info']['system'] == 'chatterjee_3stators':
        domainLengthStr = domainLengthStr_Chatterjee
        structureStr = ' | '.join(['( <s a0^>',
                                   '[[<tether(0,0) spcr1^ a0^* s*!i1 f^ s!i1>',
                                   f'<tether({job["job_info"]["distance"]},0) spcr2^ x^* s*!i3 f^ s!i3>',
                                   f'<tether({job["job_info"]["distance"]*2},0) spcr2^ x^* s*!i4 y^ s!i4> ]]',
                                   '<s!i2 x^ s*!i2 f^*>',
                                   '<s*!i5 y^*>',
                                   '<s!i5> )'])
        targetSpecies = getSingleSpecies('( <s> )', domainLengthStr)
        def addExtraResultInfo(crn, resultInfo):
            assert 'cascade_completed' not in resultInfo
            resultInfo['cascade_completed'] = crn.speciesIsIrreversibleProduct(targetSpecies)
            if job['job_info']['distance'] == 10.88:
                resultInfo['expected_num_reactions_found'] = (resultInfo['numElementaryReactions'] == 23)
            elif job['job_info']['distance'] == 21.76:
                resultInfo['expected_num_reactions_found'] = (resultInfo['numElementaryReactions'] == 8)
            else:
                assert False
    ######
    else:
        assert False
    ###############################################################################################
    assert job['job_info']['algorithm'] in ['sampling', 'least_squares', 'basinhopping']
    useMinimizer = job['job_info']['algorithm'] in ['least_squares', 'basinhopping']
    if job['job_info']['system'] == 'simple':
        if useMinimizer:
            params = makeParamsDict(NICKED_FLAG=True,
                                    SAMPLING_TRIALS=job['job_info']['sampling_attempts'],
                                    MINIMIZER_METHOD=job['job_info']['algorithm'])
        else:
            params = makeParamsDict(NICKED_FLAG=True,
                                    SAMPLING_TRIALS=job['job_info']['sampling_attempts'])
    elif job['job_info']['system'] in ['chatterjee_2stators', 'chatterjee_3stators']:
        if useMinimizer:
            params = makeParamsDict(NICKED_FLAG=True,
                                    NICKEDANGLE_UPPER_BOUND=job['job_info']['nick_angle'],
                                    SAMPLING_TRIALS=job['job_info']['sampling_attempts'],
                                    MINIMIZER_METHOD=job['job_info']['algorithm'])
        else:
            params = makeParamsDict(NICKED_FLAG=True,
                                    NICKEDANGLE_UPPER_BOUND=job['job_info']['nick_angle'],
                                    SAMPLING_TRIALS=job['job_info']['sampling_attempts'])
    #####
    assert params['DS_LENGTH'] == 0.34
    assert params['SS_LENGTH'] == 0.68
    assert params['SAMPLING_TRIALS'] == job['job_info']['sampling_attempts']
    assert params['NICKED_FLAG']
    if useMinimizer:
        assert params['MINIMIZER_METHOD'] == job['job_info']['algorithm']
    if job['job_info']['system'] in ['chatterjee_2stators', 'chatterjee_3stators']:
        assert params['NICKEDANGLE_UPPER_BOUND'] == job['job_info']['nick_angle']
    ###############################################################################################
    results = {}
    numSeeds = len(job['job_info']['seeds'])
    for (idx,thisSeed) in enumerate(job['job_info']['seeds'], 1):
        assert thisSeed not in results
        if useMinimizer:
            thisEnumerator = mkEnumeratorGeometricMinimizer(thisSeed, params)
        else:
            thisEnumerator = mkEnumeratorGeometric(thisSeed, params)
        (crn, elapsedTime, extraInfo) = run_example(domainLengthStr, structureStr, thisEnumerator, verbose=False)
        basicResultInfo = {'elapsedTime':elapsedTime, 'numElementaryReactions':crn.totalElementaryReactions()}
        addExtraResultInfo(crn, basicResultInfo)
        results[thisSeed] = basicResultInfo
        print(f'... Finished seed {thisSeed} ({idx} of {numSeeds}, took {elapsedTime} secs)')
    output = {'job_info':job['job_info'], 'results':results}
    with open(jobfilename, 'w') as f:
        json.dump(output, f, indent=4)
    print(f'Added results to {jobfilename}')

def main():
    jobfilenames = sys.argv[1:]
    for jobfilename in jobfilenames:
        runJob(jobfilename)

if __name__ == '__main__':
    main()
