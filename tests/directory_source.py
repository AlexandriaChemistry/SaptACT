'''Calculations in directories, as a source for molprop_writer.py, for
the tests only.'''

import json, os
from molprop_writer import esp_points

class DirectorySource:
    '''The calculations at one level of theory in the directories made
    by run_calcs.py, with results.json files. It gives molprop_writer.py
    what DBSource in results_db.py gives it, such that the tests can
    check that a database and the directories give the same molprop
    file.'''
    def __init__(self, lotdir:str):
        # Absolute path, such that nothing depends on the working directory
        self.lotdir = os.path.abspath(lotdir)

    def exists(self)->bool:
        return os.path.exists(self.lotdir)

    def subdirs(self, path:str)->list:
        if not os.path.isdir(path):
            return []
        return sorted([ d for d in os.listdir(path)
                        if not d.startswith(".") and os.path.isdir(os.path.join(path, d)) ])

    def has_type(self, calctype:str)->bool:
        '''Whether there are calculations of this type, e.g. dimer-scans'''
        return os.path.exists(os.path.join(self.lotdir, calctype))

    def systems(self, calctype:str)->list:
        '''The compounds or complexes for a type of calculation, sorted'''
        return self.subdirs(os.path.join(self.lotdir, calctype))

    def indices(self, calctype:str, system:str)->list:
        '''The calculations for a compound or complex, sorted'''
        return self.subdirs(os.path.join(self.lotdir, calctype, system))

    def where(self, calctype:str, system:str, index:str)->str:
        '''Description of a calculation for messages'''
        return os.path.join(self.lotdir, calctype, system, index)

    def results(self, calctype:str, system:str, index:str):
        '''The content of results.json, or None if there is no such file'''
        rj = os.path.join(self.where(calctype, system, index), "results.json")
        if not os.path.exists(rj):
            return None
        with open(rj, "r") as data:
            return json.load(data)

    def interaction_energies(self, calctype:str, system:str)->list:
        '''The interaction energies of all calculations of a complex'''
        eners = []
        for index in self.indices(calctype, system):
            mydict = self.results(calctype, system, index)
            ee = "energies"
            ie = "InteractionEnergy"
            if mydict and ee in mydict and ie in mydict[ee]:
                eners.append(mydict[ee][ie])
        return eners

    def potential(self, calctype:str, system:str, index:str)->list:
        '''The electrostatic potential of an ESP calculation'''
        mydir     = self.where(calctype, system, index)
        grid_file = os.path.join(mydir, "grid.dat")
        esp_data  = os.path.join(mydir, "grid_esp.dat")
        if os.path.exists(grid_file) and os.path.exists(esp_data):
            with open(grid_file, "r") as inf:
                grid_lines = inf.readlines()
            with open(esp_data, "r") as inf:
                esp_lines = inf.readlines()
            return esp_points(grid_lines, esp_lines, system)
        return []
