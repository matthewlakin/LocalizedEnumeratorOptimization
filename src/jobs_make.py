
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
import os
import os.path
import random
import sys

def writeFile(d, fname):
    if os.path.exists(fname):
        print(f'{fname} already exists!!!')
        sys.exit(1)
    with open(fname, 'w') as f:
        json.dump(d, f, indent=4)
    print(f'Wrote job to {fname}')

def getSeed():
    return random.randint(0, int(1e100))

def getSeeds(n):
    assert n > 0
    return [getSeed() for _ in range(n)]

def makeJobsForSimpleExample(numToRun):
    assert numToRun > 0
    for numSamplingAttempts in [10, 25, 50]:
        for algorithm in ['sampling', 'least_squares', 'basinhopping']:
            for distance in range(1, 21):
                label = f'simple_{algorithm}_{distance}nm_{numSamplingAttempts}attempts_{numToRun}seeds'
                fname = f'JOB_{label}.json'
                job = {'job_info':{'system':'simple',
                                   'algorithm':algorithm,
                                   'distance':distance,
                                   'sampling_attempts':numSamplingAttempts,
                                   'seeds':getSeeds(numToRun)}}
                writeFile(job, fname)

def makeJobsForChatterjeeExamples(numStators, numToRun):
    assert numStators in [2, 3]
    assert numToRun > 0
    for numSamplingAttempts in [10, 25, 50]:
        for nickAngle in [90, 120]:
            for distance in [10.88, 21.76]:
                for algorithm in ['sampling', 'least_squares', 'basinhopping']:
                    label = f'chatterjee_{numStators}stators_{distance}nm_{nickAngle}nick_{algorithm}_{numSamplingAttempts}attempts_{numToRun}seeds'
                    fname = f'JOB_{label}.json'
                    job = {'job_info':{'system':f'chatterjee_{numStators}stators',
                                       'algorithm':algorithm,
                                       'distance':distance,
                                       'nick_angle':nickAngle,
                                       'sampling_attempts':numSamplingAttempts,
                                       'seeds':getSeeds(numToRun)}}
                    writeFile(job, fname)

def run():
    validCommands = ['all', 'simple', 'chatterjee_2stators', 'chatterjee_3stators']
    numToRun = 50
    for command in sys.argv[1:]:
        assert command in validCommands
        if command == 'all':
            makeJobsForSimpleExample(numToRun)
            for numStators in [2, 3]:
                makeJobsForChatterjeeExamples(numStators, numToRun)
        elif command == 'simple':
            makeJobsForSimpleExample(numToRun)
        elif command == 'chatterjee_2stators':
            makeJobsForChatterjeeExamples(2, numToRun)
        elif command == 'chatterjee_3stators':
            makeJobsForChatterjeeExamples(3, numToRun)
        else:
            assert False

if __name__ == '__main__':
    run()
