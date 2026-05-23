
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

from lib import error

# Default values for parameters relating to DNA biophysics
___default___DS_LENGTH = 0.34
___default___SS_LENGTH = 0.68 # (0.68 for Chatterjee example, 0.43 for most plots from the Thubagere paper)
___default___DSDNA_PERSISTENCE_LENGTH = 39.0
___default___SSDNA_PERSISTENCE_LENGTH = 2.0

# Default values for parameters related to nick angle constraints
___default___NICKEDANGLE_UPPER_BOUND = 105
___default___NICKED_FLAG = False # True

# Default values for parameters related to sampling
___default___SAMPLING_TRIALS = 1000 # 10 or 100 or 1000

# Default values for parameters related to energy-based methods (for weighting length constraints on SS vs DS regions)
___default___ENERGYWEIGHT_DS_LENGTH = 1.0 # 10.0
___default___ENERGYWEIGHT_SS_LENGTH = 1.0
___default___ENERGYWEIGHT_NICKEDANGLE = 1.0
___default___MINIMIZER_METHOD = 'least_squares'

def validateParamsDict(p):
    if not (p['DS_LENGTH'] > 0):
        error(f"DS_LENGTH value must be greater than zero (found {p['DS_LENGTH']})")
    if not (p['SS_LENGTH'] > 0):
        error(f"SS_LENGTH value must be greater than zero (found {p['SS_LENGTH']})")
    if not (p['DSDNA_PERSISTENCE_LENGTH'] > 0):
        error(f"DSDNA_PERSISTENCE_LENGTH value must be greater than zero (found {p['DSDNA_PERSISTENCE_LENGTH']})")
    if not (p['SSDNA_PERSISTENCE_LENGTH'] > 0):
        error(f"SSDNA_PERSISTENCE_LENGTH value must be greater than zero (found {p['SSDNA_PERSISTENCE_LENGTH']})")
    if not (0 < p['NICKEDANGLE_UPPER_BOUND'] < 180):
        error(f"NICKEDANGLE_UPPER_BOUND value be between 0 and 180 (found {p['NICKEDANGLE_UPPER_BOUND']})")
    if not (p['NICKED_FLAG'] in [True, False]):
        error(f"NICKED_FLAG value must be either True or False (found {p['NICKED_FLAG']}")
    if not (p['SAMPLING_TRIALS'] > 0):
        error(f"SAMPLING_TRIALS value must be greater than zero (found {p['SAMPLING_TRIALS']})")
    if not (p['ENERGYWEIGHT_DS_LENGTH'] > 0):
        error(f"ENERGYWEIGHT_DS_LENGTH value must be greater than zero (found {p['ENERGYWEIGHT_DS_LENGTH']})")
    if not (p['ENERGYWEIGHT_SS_LENGTH'] > 0):
        error(f"ENERGYWEIGHT_SS_LENGTH value must be greater than zero (found {p['ENERGYWEIGHT_SS_LENGTH']})")
    if not (p['ENERGYWEIGHT_NICKEDANGLE'] > 0):
        error(f"ENERGYWEIGHT_NICKEDANGLE value must be greater than zero (found {p['ENERGYWEIGHT_NICKEDANGLE']})")
    valid_minimizer_methods = ['least_squares', 'basinhopping']
    if not (p['MINIMIZER_METHOD'] in valid_minimizer_methods):
        error(f"MINIMIZER_METHOD value is valid (found {p['MINIMIZER_METHOD']}, expected one of {valid_minimizer_methods}")

def makeParamsDict(DS_LENGTH=None, SS_LENGTH=None, DSDNA_PERSISTENCE_LENGTH=None,
                   SSDNA_PERSISTENCE_LENGTH=None, NICKEDANGLE_UPPER_BOUND=None,
                   NICKED_FLAG=None, SAMPLING_TRIALS=None, ENERGYWEIGHT_DS_LENGTH=None,
                   ENERGYWEIGHT_SS_LENGTH=None, ENERGYWEIGHT_NICKEDANGLE=None,
                   MINIMIZER_METHOD=None):
    p = {'DS_LENGTH':DS_LENGTH if DS_LENGTH is not None else ___default___DS_LENGTH,
         'SS_LENGTH':SS_LENGTH if SS_LENGTH is not None else ___default___SS_LENGTH,
         'DSDNA_PERSISTENCE_LENGTH':DSDNA_PERSISTENCE_LENGTH if DSDNA_PERSISTENCE_LENGTH is not None else ___default___DSDNA_PERSISTENCE_LENGTH,
         'SSDNA_PERSISTENCE_LENGTH':SSDNA_PERSISTENCE_LENGTH if SSDNA_PERSISTENCE_LENGTH is not None else ___default___SSDNA_PERSISTENCE_LENGTH,
         'NICKEDANGLE_UPPER_BOUND':NICKEDANGLE_UPPER_BOUND if NICKEDANGLE_UPPER_BOUND is not None else ___default___NICKEDANGLE_UPPER_BOUND,
         'NICKED_FLAG':NICKED_FLAG if NICKED_FLAG is not None else ___default___NICKED_FLAG,
         'SAMPLING_TRIALS':SAMPLING_TRIALS if SAMPLING_TRIALS is not None else ___default___SAMPLING_TRIALS,
         'ENERGYWEIGHT_DS_LENGTH':ENERGYWEIGHT_DS_LENGTH if ENERGYWEIGHT_DS_LENGTH is not None else ___default___ENERGYWEIGHT_DS_LENGTH,
         'ENERGYWEIGHT_SS_LENGTH':ENERGYWEIGHT_SS_LENGTH if ENERGYWEIGHT_SS_LENGTH is not None else ___default___ENERGYWEIGHT_SS_LENGTH,
         'ENERGYWEIGHT_NICKEDANGLE':ENERGYWEIGHT_NICKEDANGLE if ENERGYWEIGHT_NICKEDANGLE is not None else ___default___ENERGYWEIGHT_NICKEDANGLE,
         'MINIMIZER_METHOD':MINIMIZER_METHOD if MINIMIZER_METHOD is not None else ___default___MINIMIZER_METHOD}
    validateParamsDict(p)
    return p

def printParamsDict(p, splitter=' '):
    print(f'ssDNA length per nucleotide (nm):{splitter}{p["DS_LENGTH"]}')
    print(f'dsDNA length per nucleotide (nm):{splitter}{p["SS_LENGTH"]}')
    print(f'ssDNA persistence length (nm):{splitter}{SSDNA_PERSISTENCE_LENGTH}')
    print(f'dsDNA persistence length (nm):{splitter}{DSDNA_PERSISTENCE_LENGTH}')
    print(f'Nick angle upper bound constraints active?{splitter}{p["NICKED_FLAG"]}')
    print(f'Nick angle upper bound (degrees):{splitter}{p["NICKEDANGLE_UPPER_BOUND"]}')
    print(f'Max number of sampling trials:{splitter}{p["SAMPLING_TRIALS"]}')
    print(f'Weight on dsDNA length constraints:{splitter}{p["ENERGYWEIGHT_DS_LENGTH"]}')
    print(f'Weight on ssDNA length constraints:{splitter}{p["ENERGYWEIGHT_SS_LENGTH"]}')
    print(f'Weight on nicked angle constraints:{splitter}{p["ENERGYWEIGHT_NICKEDANGLE"]}')
    print(f'Minimizer method:{splitter}{p["MINIMZER_METHOD"]}')
