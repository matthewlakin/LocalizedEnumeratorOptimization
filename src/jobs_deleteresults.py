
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

def removeResultsFromJob(jobfilename):
    with open(jobfilename, 'r') as f:
        job = json.load(f)
    assert 'results' in job
    del job['results']
    with open(jobfilename, 'w') as f:
        json.dump(job, f, indent=4)
    print(f'Removed results from {jobfilename}')


def run():
    jobfilenames = sys.argv[1:]
    for jobfilename in jobfilenames:
        removeResultsFromJob(jobfilename)

if __name__ == '__main__':
    run()
