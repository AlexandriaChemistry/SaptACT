'''Reader of Psi4 log files: turns the log of a calculation made by
run_calcs.py into the results dictionary that results_db.py stores, and
that it writes as results.json with add -write_json. Nothing here
changes directory or writes files.

A log file gives results only if it shows that the calculation
finished. A job that stopped halfway leaves a log file with energies
and coordinates as well, those of the last step it made, which are
not the result of the calculation. What a finished calculation has
printed is checked per type of calculation:

opt     the final optimized geometry, after an SCF calculation
        that converged
esp     the variables of Psi4, which the job script of run_calcs.py
        prints once the potential has been computed, after an SCF
        calculation that converged
sp      the gradient, which run_calcs.py computes in all single
        point calculations: all forces, or with finite differences
        of energies the energy without displacement
SAPT    all the energy terms of the SAPT level'''

import gzip, io, json, os, sys, zlib

energies   = "energies"
monoq_data = "alexandria.json"
Bohr       = 0.529177
# How the message starts that says that a calculation did not finish
not_finished = "The calculation did not finish"
au2Debye   = 2.5417464519
au2DebAng  = 1.3450342976

def get_sapt_map(method:str)->dict:
    '''The lines with energies to look for in the log file of a SAPT
    calculation. The method is the SAPT level followed by the basis
    set, as in the name of the directory, e.g. sapt2+-aug-cc-pvdz.
    An empty dictionary is returned for an unknown SAPT level.'''
    mydict = {}
    # There is no hyphen in the name of a SAPT level, what follows the
    # first one is the basis set.
    level  = method.split("-")[0]
    if method.find("sapt0") >= 0:
        mymap = { "Total sSAPT0": { "name": "InteractionEnergy", "n": 2 },
                  "Electrostatics sSAPT0": { "name": "Electrostatics", "n": 1},
                  "Dispersion sSAPT0": { "name": "Dispersion", "n": 1},
                  "Exchange sSAPT0": { "name": "Exchange", "n": 1},
                  "Induction sSAPT0": { "name": "Induction",  "n": 1} }
        mydict = mymap
    else:
        comps = [ "Electrostatics   ", "Elst10,r    ", "Elst12,r    ",
                  "Exchange   ", "Exch10         ", "Exch10(S^2)    ",
                  "Exch11(S^2)    ", "Exch12(S^2)    ",
                  "Exch-Ind20,r  ", "Exch-Ind22  ",
                  "Induction   ", "Ind20,r     ", "Ind22        ",
                  "delta HF,r (2)  ",
                  "Exch-Disp20   ",
                  "Dispersion   ",
                  "  Disp20  ", "  Disp21  ", "  Disp22 (SDQ)  ", "  Disp22 (T)   " ]
        if level in [ "sapt2+3", "sapt2+" ]:
            mydict = { "Total SAPT2+": { "name": "InteractionEnergy", "n": 2 } }
            comps += [ "  Est. Disp22 (T)    " ]
        elif level == "sapt2+(ccd)dmp2":
            mydict = { "Total SAPT2+(CCD)dMP2": { "name": "InteractionEnergy", "n": 2 } }
            comps += [  "  delta MP2,r (2)    ",
                        "  Disp2 (CCD)   ",
                        "  Disp22 (S) (CCD)  ",
                        "  Disp22 (T) (CCD)  ",
                        "   Est. Disp22 (T) (CCD)  " ]
        elif level == "sapt2+3(ccd)dmp2":
            mydict = { "Total SAPT2+3(CCD)dMP2": { "name": "InteractionEnergy", "n": 2 } }
            comps += [  " Elst13,r  ",
                        " Ind30,r  ",
                        " Exch-Ind30,r     (S^2)  ",
                        " delta HF,r (3)   ",
                        " delta MP2,r (2)    ",
                        " delta MP2,r (3)  ",
                        " Disp30 ",
                        " Disp2 (CCD)   ",
                        " Disp22 (S) (CCD)  ",
                        " Disp22 (T) (CCD)  ",
                        "  Est. Disp22 (T) (CCD)    ",
                        " Ind-Disp30  ",
                        " Exch-Disp30  ",
                        " Exch-Ind-Disp30  " ]

        if len(mydict) > 0:
            for comp in comps:
                # Find location of energy on line
                cstrip = comp.strip()
                n = len(cstrip.split())
                if comp in mydict:
                    sys.exit("Double key '%s'" % comp)
                mydict[comp] =  { "name": cstrip, "n": n }
    return mydict

def to_element(elem:str)->str:
    # Convert element name to uppercase for first character only.
    myelem = elem.upper()[:1]
    if len(elem) > 1:
        myelem += elem[1:].lower()
    return myelem

def extractUnit(line:str)->float:
    if line.find("Bohr") >= 0:
        return Bohr
    else:
        return 1

def lineToAtom(line:str, nwords:int, xUnitFactor:float)->dict:
    myatom = {}
    words = line.split()
    if len(words) >= nwords:
        try:
            myatom = {"elem": to_element(words[0]),
                      "coords": [ float(words[1])*xUnitFactor,
                                  float(words[2])*xUnitFactor,
                                  float(words[3])*xUnitFactor ] }
        except ValueError:
            return {}
    return myatom

def get_monoq(source:dict=None)->dict:
    '''Charge, multiplicity and number of atoms for all the names of
    the compounds in the alexandria.json file of ACT-utilities. If source
    is given, the path of that file and the number of compounds in it are
    stored there under "file" and "compounds".'''
    # From ACT-utilities. Imported here since reading a log file for
    # which these properties are known already does not need it.
    import mol_csv_api
    act_mols = mol_csv_api.Molecules()
    act_mols.read_default()
    if source is not None:
        # The file read_default reads, which depends on ACTDATA
        source["file"]      = os.path.abspath(os.path.join(mol_csv_api.ACTDATA, monoq_data))
        source["compounds"] = len(act_mols.mols)
    monoq    = {}
    for name, molid in act_mols.name_dict.items():
        mymol = act_mols.mols[int(molid)]
        monoq[name] = { "charge": mymol.charge, "mult": mymol.mult, "natom": mymol.natom }
    return monoq

def read_log_bytes(logfile:str)->bytes:
    '''Return the uncompressed content of a Psi4 log file, that may be
    gzipped.'''
    with open(logfile, "rb") as inf:
        data = inf.read()
    if logfile.endswith(".gz"):
        data = gzip.decompress(data)
    return data

def log_lines(data:bytes)->list:
    '''Turn the content of a Psi4 log file into lines.'''
    with io.TextIOWrapper(io.BytesIO(data), encoding="utf-8", errors="replace") as inf:
        return inf.readlines()

def read_log_lines(logfile:str)->list:
    '''Return the lines of a Psi4 log file, that may be gzipped.'''
    return log_lines(read_log_bytes(logfile))

def find_log(workdir:str, index:str):
    '''Look for the log file index.log or index.log.gz in workdir. Returns
    the path of the file and a message. The path is None if there is no
    log file, or if both files are present.'''
    logfile = os.path.join(workdir, index + ".log")
    gzfile  = logfile + ".gz"
    haslog  = os.path.exists(logfile)
    hasgz   = os.path.exists(gzfile)
    if haslog and hasgz:
        return None, "ALARM: both .log and .log.gz present in %s" % workdir
    elif haslog:
        return logfile, ""
    elif hasgz:
        return gzfile, ""
    return None, "No log file in %s" % workdir

def did_not_finish(msgs:list):
    '''The message of the reader, among msgs, that says that the
    calculation did not finish, or None if there is none.'''
    for msg in msgs:
        if msg.startswith(not_finished):
            return msg
    return None

def results_ok(mydict:dict)->bool:
    '''Whether the results of a calculation have both energies and
    coordinates.'''
    return ("energies" in mydict and len(mydict["energies"]) > 0 and
            "mols" in mydict and len(mydict["mols"]) > 0)

class Psi4Reader:
    '''Interprets the log file of a Psi4 calculation. The reader does
    not write files and does not use or change the working directory.'''
    def __init__(self, method:str, index:str, system:str,
                 verbose:bool=False, debug:bool=False):
        self.mydict = { "method": method,
                        "mols": [],
                        "energies": {},
                        "system": system,
                        "index": index }
        self.verbose  = verbose
        self.debug    = debug
        self.msgs     = []
        self.logLines = []
        self.logFile  = ""
        self.sapt     = method.find("sapt") >= 0
        # Whether the gradient is from finite differences of energies
        self.findif   = False
        self.sapt_map = {}
        if self.sapt:
            self.sapt_map = get_sapt_map(method)
            if len(self.sapt_map) == 0:
                self.msgs.append("Unknown SAPT method %s" % method)

    def set_log(self, logLines:list, logFile:str):
        '''Pass the lines of the log file to the reader. The name of
        the file is used in the results and in messages only.'''
        self.logLines = logLines
        self.logFile  = logFile
        if len(self.logLines) > 0:
            self.mydict["logFile"] = os.path.basename(logFile)
        if self.verbose:
            self.msgs.append("Read %d lines from %s" % ( len(self.logLines), self.logFile) )

    def not_finished(self, what:str)->bool:
        '''Note that the log file shows that the calculation did not
        finish, such that there are no results. Returns False.'''
        self.msgs.append("%s: %s in %s" % ( not_finished, what, self.logFile ))
        return False

    def scf_converged(self, end:int=None)->bool:
        '''Whether the last SCF calculation before line end, by default
        in the whole log file, converged. Job scripts for optimizations
        tell Psi4 to go on when the SCF iterations do not converge
        (fail_on_maxiter false); it then prints the exception in the
        log file and uses the energy it has.'''
        if end is None:
            end = len(self.logLines)
        for index in range(min(end, len(self.logLines))-1, -1, -1):
            line = self.logLines[index]
            if line.find("Could not converge SCF iterations") >= 0:
                return False
            if line.find("Energy") >= 0 and line.find("converged") >= 0:
                return True
        return True

    def read(self, calc:str, compounds:list, monoq:dict)->bool:
        '''Interpret the log file for a calculation of type calc, which
        is one of opt, sp, scans, sobol or esp, for a system consisting of
        compounds. Returns whether there are correct results, which
        includes that the calculation finished.'''
        for comp in compounds:
            if not comp in monoq:
                self.msgs.append("Compound %s not found in %s" % ( comp, monoq_data ) )
                return False
        if len(self.logLines) == 0:
            self.msgs.append("Empty or missing logfile %s" % self.logFile)
            return False
        readOK = False
        if self.sapt:
            # A message was issued already for an unknown SAPT method
            if len(self.sapt_map) > 0:
                readOK = self.read_sapt_log(compounds, monoq)
        elif calc == 'opt':
            readOK = self.read_opt_log(compounds, monoq)
        elif calc == 'sp':
            readOK = self.read_sp_log(compounds, monoq)
        elif calc == 'esp':
            readOK = self.read_esp_log(compounds, monoq)
        else:
            self.msgs.append("Do not know how to read a calculation of type %s with method %s" %
                             ( calc, self.mydict["method"] ) )
        if readOK and not results_ok(self.mydict):
            self.msgs.append("No energies or no coordinates in %s" % self.logFile)
            readOK = False
        return readOK

    def read_electrostatics(self, end:int=None):
        '''The dipole and the traceless quadrupole of the last block of
        multipole moments before line end, by default in the whole log
        file, that has them. Psi4 prints a
        block for each density, for MP2 the SCF one first, as lines like
          Dipole X     :   electronic   nuclear   total
        in atomic units. The total is used, also when the electronic or
        the nuclear part is zero, as the nuclear part of a component of
        a molecule in a symmetry plane is.'''
        dipole     = "Dipole"
        quad       = "Quadrupole"
        components = { dipole: [ "X", "Y", "Z" ],
                       "Traceless": [ "XX", "YY", "ZZ" ],
                       quad: [ "XY", "XZ", "YZ" ] }
        found = {}
        block = None
        for myline in self.logLines[:end]:
            line  = myline.strip()
            if line.startswith("Multipole Moments"):
                block = {}
                continue
            words = line.split()
            if (block is None or len(words) != 6 or words[2] != ":" or
                not words[0] in components or not words[1] in components[words[0]]):
                continue
            try:
                total = float(words[5])
            except ValueError:
                continue
            if words[0] == dipole:
                if not dipole in block:
                    block[dipole] = { "unit": "Debye" }
                    found[dipole] = block[dipole]
                block[dipole][words[1]] = total*au2Debye
            else:
                if not quad in block:
                    block[quad] = { "unit": "Debye-Angstrom" }
                    found[quad] = block[quad]
                # Psi4 prints the traceless diagonal elements as
                # Traceless XX/YY/ZZ, the off-diagonal elements are the
                # same for the traceless and the raw quadrupole. The
                # factor 1.5 gives the Buckingham quadrupole.
                block[quad][words[1]] = total*1.5*au2DebAng
        for key, value in found.items():
            self.mydict[key] = value

    def add_mol(self, compound:str, monoq:dict, atoms:list):
        self.mydict["mols"].append({ "compound": compound,
                                     "charge": monoq[compound]["charge"],
                                     "mult": monoq[compound]["mult"],
                                     "atoms": atoms })

    def logcoordsToMydict(self, logcoords:list, monoq:dict, compounds:list):
        '''Distribute the atoms from the log file over the compounds.
        No compounds are stored if the atoms do not match them.'''
        n0     = 0
        elem   = "elem"
        coords = "coords"
        forces = "forces"
        self.mydict["mols"] = []

        # Check total number of atoms
        natom  = 0
        for comp in compounds:
            natom += monoq[comp]["natom"]
        if natom != len(logcoords):
            self.msgs.append("Number of atoms for %s in %s (%d) does not match Psi4 output (%d) in %s. Ignoring this." %
                             ( "#".join(compounds), monoq_data, natom, len(logcoords), self.logFile ) )
            return
        mols = []
        for comp in compounds:
            atoms = []
            if monoq[comp]["natom"] == 0:
                self.msgs.append("Incorrect number of atoms for %s in %s" % (comp, monoq_data ) )
                return

            for k in range(monoq[comp]["natom"]):
                atom = {}
                if elem in logcoords[n0+k] and coords in logcoords[n0+k]:
                    atom["elem"]   = logcoords[n0+k]["elem"]
                    atom["coords"] = logcoords[n0+k]["coords"]
                    if forces in logcoords[n0+k]:
                        atom[forces] = logcoords[n0+k][forces]
                    atoms.append(atom)
                else:
                    self.msgs.append("Incorrect logcoords '%s' in %s" % ( str(logcoords[n0+k]), self.logFile))
                    return
            mols.append(( comp, atoms ))
            n0 += monoq[comp]["natom"]
        for comp, atoms in mols:
            self.add_mol(comp, monoq, atoms)

    def read_geometry(self, index:int, end:int=None):
        '''Read the next geometry from line index on, but not from line
        end or later.'''
        if end is None:
            end = len(self.logLines)
        xUnitFactor = None
        logcoords   = []
        while index < end:
            line = self.logLines[index].strip()
            # Finite difference calculations print the geometry in Bohr
            if line.find("Geometry (in Angstrom)") >= 0 or line.find("Geometry (in Bohr)") >= 0:
                xUnitFactor = extractUnit(line)
                break
            index += 1
        # Jump forward two lines
        index += 2
        # Check if there are geometry calculations
        if index >= len(self.logLines):
            if self.verbose:
                self.msgs.append("Could not find geometry calculation in logFile %s" % self.logFile)
            return index, logcoords

        # And, in some cases, two more lines.
        if self.logLines[index].find("Center") > 0:
            index += 2
        # The atoms follow, up to the first line that is not an atom. A
        # log file of a calculation that was killed may end halfway.
        while index < min(end, len(self.logLines)) and xUnitFactor:
            atom = lineToAtom(self.logLines[index].strip(), 4, xUnitFactor)
            if len(atom.keys()) != 2:
                break
            logcoords.append(atom)
            index += 1
        return index, logcoords

    def read_opt_log(self, compounds:list, monoq:dict)->bool:
        if len(self.logLines) == 0:
            self.msgs.append("Empty or missing logfile %s" % self.logFile)
            return False
        logcoords   = []
        freq        = "frequencies"
        inten       = "intensities"
        index       = 0
        final       = None
        while index < len(self.logLines):
            line = self.logLines[index].strip()
            if line.find("Step    Total Energy") >= 0 and index+4 < len(self.logLines):
                words = self.logLines[index+4].strip().split()
                if len(words) >= 10:
                    try:
                        self.mydict["energies"]["energy"] = float(words[1])
                        self.mydict["energies"]["unit"] = "Hartree"
                    except ValueError:
                        self.msgs.append("Cannot read energy on line %s in %s" % ( index+4, self.logFile))
            elif line.find("Final optimized geometry and variables") >= 0:
                final = index
                index, logcoords = self.read_geometry(index)
                continue

            elif line.startswith("Freq"):
                self.msgs.append("Found frequencies in %s" % self.logFile)
                words = line.strip().split()
                if len(words) > 2:
                    if not freq in self.mydict:
                        self.mydict[freq] = []
                    for w in words[2:]:
                        try:
                            self.mydict[freq].append(float(w))
                        except ValueError:
                            self.msgs.append("Do not understand frequency value '%s' in %s" % ( w, self.logFile ))
            elif line.startswith("IR activ"):
                self.msgs.append("Found intensities in %s" % self.logFile)
                words = line.strip().split()
                if len(words) > 3:
                    if not inten in self.mydict:
                        self.mydict[inten] = []
                    for w in words[3:]:
                        try:
                            self.mydict[inten].append(float(w))
                        except ValueError:
                            self.msgs.append("Do not understand intensity value '%s' in %s" % ( w, self.logFile ))
            elif line.startswith("Entropy, S"):
                rename = { "Electronic": "Selec", "Rotational": "Srot",
                           "Translational": "Strans", "Vibrational": "Svib",
                           "Total": "S0" }
                self.msgs.append("Found entropy in %s" % self.logFile)
                self.mydict["entropy"] = { "unit": "J/mol K" }
                for j in range(index+1, min(index+6, len(self.logLines))):
                    lll = self.logLines[j].strip()
                    words = lll.split()
                    if len(words) >= 10:
                        self.mydict["entropy"][rename[words[0]]] = float(words[5])
                index += 6
            elif line.startswith("Constant volume heat capacity, Cv"):
                rename = { "Electronic": "Cvelec", "Rotational": "Cvrot",
                           "Translational": "Cvtrans", "Vibrational": "Cvvib",
                           "Total": "Cv" }
                self.msgs.append("Found constant volume heat capacity in %s" % self.logFile)
                self.mydict["Cv"] = { "unit": "J/mol K" }
                for j in range(index+1, min(index+6, len(self.logLines))):
                    lll = self.logLines[j].strip()
                    words = lll.split()
                    if len(words) >= 10:
                        self.mydict["Cv"][rename[words[0]]] = float(words[5])
                index += 6
            elif line.startswith("Vibrational ZPVE"):
                words = line.split()
                if len(words) == 10:
                    self.mydict["energies"]["ZPVE"] = float(words[6])

            index += 1

        # The energy and the last geometry of an optimization that
        # stopped halfway are not results
        if final is None:
            return self.not_finished("no final optimized geometry")
        if not self.scf_converged(final):
            return self.not_finished("the SCF iterations for the final optimized geometry did not converge")
        self.logcoordsToMydict(logcoords, monoq, compounds)
        self.mydict["jobtype"] = "Opt"
        return True

    def read_esp_log(self, compounds:list, monoq:dict)->bool:
        if len(self.logLines) == 0:
            self.msgs.append("Empty or missing logfile %s" % self.logFile)
            return False
        # The job script prints the variables of Psi4 when the potential
        # has been computed. Without them the job stopped before that,
        # for instance in the optimization that comes first, and the
        # last energy and multipoles in the log file are not those of
        # the final structure. What follows the variables, like the
        # calculations in an electric field for the polarizability, is
        # not read.
        end = None
        for ii in range(len(self.logLines)):
            if self.logLines[ii].strip().startswith("Variable Map:"):
                end = ii
                break
        if end is None:
            return self.not_finished("the variables of Psi4, which the job prints after computing the potential, are missing")
        if not self.scf_converged(end):
            return self.not_finished("the SCF iterations of the calculation of the potential did not converge")
        logcoords = []
        index     = 0
        while index < end:
            line = self.logLines[index].strip()
            if ((line.find("Total Energy              =") >= 0) or
                (line.find("Total Energy =") >= 0)):
                words = line.strip().split()
                if len(words) >= 4:
                    try:
                        self.mydict["energies"]["energy"] = float(words[3])
                    except ValueError:
                        self.msgs.append("Cannot read energy on line %s in %s" % ( index, self.logFile))
                        return False
            if line.find("Geometry") >= 0 and line.find("==>") < 0:
                index, logcoords = self.read_geometry(index, end)
            else:
                index += 1
        self.mydict["jobtype"] = "Opt"
        self.read_electrostatics(end)
        self.logcoordsToMydict(logcoords, monoq, compounds)
        return True

    def reference_lines(self)->int:
        '''For a gradient from finite differences of energies, the number
        of lines that belong to the calculation at the reference geometry,
        which Psi4 does first, before the displaced geometries. For other
        log files the number of lines. Returns -1 if the reference
        calculation cannot be identified.'''
        nlines = len(self.logLines)
        # Psi4 prints the energy at the reference geometry when all the
        # displaced geometries are done. The beginning of the log file
        # of a job that stopped may be missing.
        findif = any([ line.find("Energy without displacement:") >= 0 for line in self.logLines ])
        if not findif and not any([ line.find("FiniteDifference Computations") >= 0 for line in self.logLines ]):
            return nlines
        self.findif = True
        geoms = [ i for i in range(nlines) if self.logLines[i].find("Geometry (in ") >= 0 ]
        end   = nlines
        if len(geoms) > 1:
            end = geoms[1]
        # Psi4 prints the energy at the reference geometry afterwards
        reference = None
        for line in self.logLines:
            if line.find("Energy without displacement:") >= 0:
                try:
                    reference = float(line.split()[-1])
                except ValueError:
                    pass
                break
        if reference is None:
            self.not_finished("no energy without displacement for the finite differences")
            return -1
        for line in self.logLines[:end]:
            if line.lower().find("total energy") >= 0:
                for word in line.replace("=", " ").split():
                    try:
                        if abs(float(word) - reference) < 1e-8:
                            return end
                    except ValueError:
                        pass
        self.msgs.append("The first calculation is not the one at the reference geometry in %s" % self.logFile)
        return -1

    def read_sp_log(self, compounds:list, monoq:dict)->bool:
        if len(self.logLines) == 0:
            self.msgs.append("Empty or missing logfile %s" % self.logFile)
            return False
        logcoords   = []
        # Of a gradient from finite differences, only the calculation at
        # the reference geometry
        nlines = self.reference_lines()
        if nlines < 0:
            return False
        inMP2  = False
        for ii in range(nlines):
            line = self.logLines[ii].strip()
            if line.find("Geometry (in ") >= 0:
                _, logcoords = self.read_geometry(ii, nlines)
            if line.find("-Total Gradient:") >= 0:
                forces = []
                for k in range(ii+3, ii+3 + len(logcoords)):
                    if len(self.logLines) > k:
                        words = self.logLines[k].strip().split()
                        if len(words) == 4:
                            try:
                                forces.append( [ -float(words[1]), -float(words[2]), -float(words[3]) ] )
                            except ValueError:
                                self.msgs.append("Incorrect forces on line '%s' in %s" % ( self.logLines[k].strip(), self.logFile ))
                if len(forces) == len(logcoords):
                    for k in range(len(logcoords)):
                        logcoords[k]["forces"] = forces[k]
            # The MP2 energy, not the spin-component scaled one that
            # Psi4 prints next, such that it goes with the MP2 gradient
            if line.find("Energies <") >= 0:
                inMP2 = line.find("MP2 Energies") >= 0 and line.find("SCS") < 0
            elif inMP2 and line.startswith("Total Energy") and line.find("=") > 0:
                words = line.split()
                if len(words) >= 4:
                    try:
                        self.mydict["energies"]["energy"] = float(words[3])
                    except ValueError:
                        self.msgs.append("Cannot read energy from line '%s' in %s" % ( line.strip(), self.logFile ) )
            elif line.find("CCSD(T) total energy") >= 0:
                words = line.split()
                if len(words) >= 5:
                    try:
                        self.mydict["energies"]["energy"] = float(words[5])

                    except (ValueError, IndexError):
                        if not line.find("Delta") > 0:
                            self.msgs.append("Cannot read energy from line '%s' in %s" % ( line.strip(), self.logFile ) )

        # run_calcs.py computes the gradient in all single point
        # calculations, and that is the last thing the job does. With
        # finite differences reference_lines has checked that the
        # displaced geometries are done; the forces are not read then.
        if not self.findif and ( len(logcoords) == 0 or
                                 not all([ "forces" in atom for atom in logcoords ]) ):
            return self.not_finished("no gradient")
        self.logcoordsToMydict(logcoords, monoq, compounds)
        self.mydict["jobtype"] = "SP"
        return True

    def read_sapt_log(self, compounds:list, monoq:dict)->bool:
        if len(self.logLines) == 0:
            self.msgs.append("Empty or missing logfile %s" % self.logFile)
            return False

        self.mydict[energies] = {}
        centerDone  = False
        logcoords   = []
        xUnitFactor = 1
        for ii in range(len(self.logLines)):
            line = self.logLines[ii]
            if line.find("Geometry") >= 0:
                xUnitFactor = extractUnit(line)
            if not centerDone and line.find("Center") >= 0 and line.find("Mass") >= 0:
                k = ii + 2
                while k < len(self.logLines):
                    atom = lineToAtom(self.logLines[k].strip(), 5, xUnitFactor)
                    if len(atom.keys()) != 2:
                        break
                    logcoords.append(atom)
                    k += 1

                centerDone = True
                # Skip to next line
                continue

            # Now check for SAPT energies, reset energy from outfile if present
            nmax  = 0
            mkey  = None
            mlen  = 0
            words = line.split()
            if len(words) > 6:
                for mm,mval in self.sapt_map.items():
                    if line.find(mm) >= 0:
                        n = mval["n"]
                        if n > nmax and len(mval["name"]) > mlen:
                            nmax = n
                            mkey = mval["name"]
                            mlen = len(mkey)
            # Check whether we found something
            if mkey and nmax > 0:
                try:
                    if mkey in self.mydict[energies]:
                        self.msgs.append("Warning: duplicate key '%s' in %s" % ( mkey, self.logFile ))
                    self.mydict[energies][mkey] = float(words[nmax])/1000
                except ValueError:
                    self.msgs.append("Incomprehensible line '%s' n = %d in %s" % ( line.strip(), nmax, self.logFile ))
                    return False

        self.logcoordsToMydict(logcoords, monoq, compounds)
        if self.debug:
            self.msgs.append("Found %d energies in %s" %
                             ( len(self.mydict[energies]), self.logFile ) )
        self.mydict["jobtype"] = "SP"
        # TODO: Check whether this is overly demanding.
        if len(self.mydict[energies]) == len(self.sapt_map):
            return True
        else:
            for sm in self.sapt_map:
                if not self.sapt_map[sm]["name"] in self.mydict[energies]:
                    self.msgs.append("Missing energy '%s' in %s" % ( sm.strip(), self.logFile ))
            self.msgs.append("Read %d energies, but expected %d. Read %s" % ( len(self.mydict[energies]), len(self.sapt_map), str(self.mydict[energies]) ) )
            return False

def read_psi4_log(logfile:str, method:str, calc:str, compounds:list,
                  monoq:dict, index:str, system:str,
                  verbose:bool=False, debug:bool=False, lines:list=None):
    '''Interpret the Psi4 log file of one calculation, without writing
    a file or changing directory.

    logfile   path of the log file, that may be gzipped
    method    method and basis set as in the directory name, e.g. MP2-aug-cc-pvtz
    calc      type of calculation: opt, sp, scans, sobol or esp
    compounds names of the compounds in the system
    monoq     charge, multiplicity and number of atoms of (at least)
              these compounds, see get_monoq
    index     name of the calculation, e.g. 0261
    system    name of the system, e.g. water#ammonia
    lines     the content of the log file, if it was read already. In
              that case logfile is used as a name only.

    Returns the dictionary that makes up results.json and the list of
    messages. The dictionary is None if there are no correct results.'''
    reader = Psi4Reader(method, index, system, verbose, debug)
    if lines is None:
        try:
            lines = read_log_lines(logfile)
        except (OSError, EOFError, zlib.error) as err:
            reader.msgs.append("Cannot read %s: %s" % ( logfile, str(err) ))
            return None, reader.msgs
    reader.set_log(lines, logfile)
    if reader.read(calc, compounds, monoq):
        return reader.mydict, reader.msgs
    return None, reader.msgs

def json_text(mydict:dict)->str:
    '''The content of results.json for a results dictionary.'''
    return json.dumps(mydict, sort_keys=True, indent=4)
