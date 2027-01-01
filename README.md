# SaptACT
Scripts to perform SAPT calculations and generate input files for the Alexandria Chemistry Toolkit

## Prerequisites
You need to have a recent and working Psi4 installation, which you can obtain, for instance, using
[conda](https://anaconda.org/conda-forge/psi4). For conda to work, you need to install 
[miniconda](https://docs.anaconda.com/miniconda/).

The scripts use the Python modules and the compound database (*alexandria.json*) of
[ACT-utilities](https://github.com/AlexandriaChemistry/ACT-utilities), which you can install using
```
conda install -c alexandriachemistry -c conda-forge act-utilities
```
The charge and multiplicity of the compounds are taken from that database, therefore the names of
the compounds in your selection file have to be present in it. The scripts that generate
conformations and run the calculations take the structures of the compounds from ACT-utilities as well, for which
you need a version that has them (a directory *COMPOUNDS* next to *alexandria.json*). Keep
ACT-utilities up to date to get the latest compounds and structures.

## Generating conformations of monomers
The script *generate_conformations.py* makes different conformations of the compounds in a selection
file, with one name per line:
```
./generate_conformations.py -monomers monomers.dat -nconf 100
```
All conformations of a compound are written to one file in sdf format, *conf/monomer/compound.sdf*,
in which they are named *compound_0000*, *compound_0001* and so on. The atoms are in the order of the
input structure. That is the structure of the compound in ACT-utilities, which is taken to be the
equilibrium structure.

The conformations are made by the distance geometry code of [RDKit](https://www.rdkit.org)
(EmbedMultipleConfs) in three steps.
- Ten times as many conformations as asked for are embedded (flag -ntry). RDKit is told to let
  the bond lengths and angles vary around those of the input structure, as far as the limits below
  allow, instead of around its own ideal values, which can differ by several percent. All rotations
  around bonds occur, not just the energy minima. The embedded conformations of larger compounds
  exceed these bounds a little; if fewer conformations than asked for are within the limits, more
  are embedded with the bounds narrowed to 90%, 80% and so on, down to 50%, of the limits.
- Conformations in which a bond length deviates more than 5% or an angle more than 10% from the input
  structure are discarded (flags -bondtol and -angletol). So are those in which an atom with three
  neighbours that is planar in the input structure, with an improper dihedral between -5 and 5 degrees,
  has an improper dihedral outside that range (flag -improper). Pyramidal atoms, like the nitrogen of
  an amine, are not checked.
- From the rest the number asked for (flag -nconf) that differ most from each other is selected:
  each next one is the conformation with the largest root mean square deviation (RMSD) from the
  nearest one selected before. There is no lower limit to the RMSD, since how different the
  conformations can be depends on the compound: those of a rigid compound like water or benzene
  differ in the bond lengths and angles only, by a few hundredths of an Angstrom.

For some compounds RDKit imposes a geometry that differs from the input structure, for instance a
linear sulfur in a sulfine (C=S=O) or a planar amino group next to a double bond, such that none of
the conformations is within the limits. For those the embedding is repeated with plain distance
geometry, without the ideal geometries and the torsion preferences of RDKit; the script then checks
itself that the chirality is that of the input structure. If that does not give any conformation
within the limits either, the input structure is written as the only conformation. The compounds
for which this happened are listed at the end.

The RMSD is computed after superposition, for all atoms except the hydrogens on carbon (all atoms
if that leaves fewer than three, as in methane). Equivalent
atoms may swap places, for instance the oxygens of a nitro group, such that the same conformation
with another numbering is not counted twice. Mirror images have the same energy, hence only one
of each pair is kept unless you use the flag -mirror.

For each compound the script prints how many conformations were written, the smallest RMSD between
them and the largest deviations of a bond, an angle and an improper dihedral.
Compounds without any conformation are listed at the end, with the reason on their own line: the
name is not in *alexandria.json* or RDKit cannot interpret the structure. Compounds that have a file
with conformations from an earlier run are skipped, use -force to replace these. The result is the same every time unless you change the
random number seed (flag -seed). See
```
./generate_conformations.py -h
```
for all flags.

### Adding the structure that a force field has its minimum at
With the flag -ff the script does not generate conformations. Instead it minimizes the energy of each
compound in the selection with an ACT force field, starting from the input structure, and adds the
minimized structure as one more conformation to the file of the compound:
```
./generate_conformations.py -monomers monomers.dat -ff forcefield.xml
```
The file *conf/monomer/compound.sdf* has to be there, so generate the conformations first. What is in
it stays as it is, and the new structure comes last with the next number in its name, for instance
*compound_0100* after a hundred conformations. The calculations that were done for the conformations
therefore remain valid, and *run_calcs.py* with -conf computes the new structure only. This minimized
structure is not the one that the flag -minimized of *run_calcs.py* is about, which is the input
structure in *COMPOUNDS*.

The minimization is done by the program *alexandria minimize* of ACT, which has to be in your PATH
as *alexandria* or *alexandria_d*; give another program with -alexandria. The charges are generated by
the force field, unless you give a molprop file with charges (flag -charges), as for the programs of
ACT. As many minimizations as there are cores run at the same time (flag -ncores).

The structure has the atoms of the input structure in the same order, without the shells and virtual
sites of the force field. It comes with data items that tell where it is from: the program, the file
name and the checksum of the force field and the energy. For each compound the script prints how far
the structure is from the input structure (RMSD after superposition) and the largest deviations of a
bond and an angle. The limits of -bondtol, -angletol and -improper do not apply: a force field that
has its minimum far from the input structure is what this is meant to show.

A structure is not added, and the compound is listed at the end, if
- the force field has no parameters for the compound, or the minimization fails otherwise; the
  message of ACT is printed,
- the minimization does not converge,
- the structure is another isomer than the input structure: the chirality or the configuration of a
  double bond changed, for instance a rotation around a double bond from E to Z. Add such structures
  as well with -isomers; they get a data item *isomer*.

A structure that the file has already is not added again, such that running the command twice
changes nothing, while a run with another force field adds its structure after the earlier one.

## Performing calculations
You need to prepare a selection file that looks like
```
guanine#guanine
guanine#cytosine
guanine#water
cytosine#cytosine
cytosine#water
water#water
```
and so on. The structures of the monomers are taken from the sdf files in the directory *COMPOUNDS* of
ACT-utilities, named like the compounds in *alexandria.json*; give another directory with -compounds.

Then, you can run the script
```
./run_calcs.py -v -ncore 32 -hours 48 -method sapt2+ -basis aug-cc-pvdz -dimers sample.dat -ndist 3 -mindist 0.95 -maxdist 1.05 -norient 4 
```
This will create a subdirectory method-basisset/dimer-scans in which you find the results sorted by dimer name.
The above command line will generate 4 sets of random rotations of the two molecules, with all orientations equally likely, and place them at three distances along
the vector connecting the nearest two atoms in the dimer. The distances are determined from the sum of the Van der Waals radii
of the two closest atoms and then scaled by the factors indicated, in this case 0.95, 1.0, 1.05. The command should give you
3 x 4 calculations per dimer. The level of theory is given by the -method and -basis flags, which are required; each may have more than one value.


Alternatively, you prepare your own structures of dimers that you put in a "user" directory.
In that case the filenames should correspond to monomer1#monomer2xxx.pdb where xxx is a number. 
The selection file remains the same, but you have to use a slightly different command line to do the SAPT calculations:
```
./run_calcs.py -v -ncore 32 -hours 48 -method sapt2+ -basis aug-cc-pvdz -dimers sample.dat -user 
```

### Dimer structures from a Sobol sequence
Random orientations cover the relative positions of two molecules unevenly, in particular when there are few.
With -sobol the structures of a dimer are taken from a
[Sobol sequence](https://en.wikipedia.org/wiki/Sobol_sequence) instead, which covers the direction of approach, the orientation
of the second molecule and the distance evenly, and gives the same structures every time:
```
./run_calcs.py -ncore 32 -hours 48 -method sapt2+ -basis aug-cc-pvdz -dimers sample.dat -sobol 4096 -select 200 -mindist 0.8 -maxdist 2
```
For each dimer this makes 4096 candidate structures (powers of two cover best) from the structures of the two compounds in
*COMPOUNDS*. The first compound stays where it is. The second one is rotated and moved in the direction of the Sobol point,
until the relative contact distance has the value of that point, between -mindist and -maxdist, which have to be given.
The relative contact distance is the smallest distance between an atom of the one and an atom of the other compound, divided
by the sum of their Van der Waals radii: at 1 the closest two atoms touch and no pair of atoms is closer than that.
With -select the script computes only that many of the candidates, those that differ most from each other in the distances
between the atoms of the two compounds (farthest-point sampling). Without it all candidates are computed. There can be at most
10000 structures per dimer.

The calculations go into *method-basisset/dimer-sobol/compound1#compound2*, in the directories 0000, 0001 and so on, in the
order in which the structures were selected. Next to them you find
* *sobol.csv*, a table with the Sobol point, the angles, the relative contact distance and the shift (Angstrom) of each
  structure. The Sobol point is also the remark of the calculation (*sobol-17*),
* *sobol.json*, the flags the structures were made with and a checksum of the structures of the two compounds,
* *compound1#compound2-series.py*, the job that runs the calculations of the dimer one after the other.

Use -chunk to divide the calculations of a dimer over more jobs: with -chunk 50 there is a job for every 50 directories
(*compound1#compound2-series-000.py* and so on), and -hours is the time for one such job.

Running the same command again continues where it stopped: calculations that have finished are skipped, and a job that is
still in the queue is not submitted again. A larger -select adds structures and keeps those that are there, so you can start
with few structures and extend the set later. Another -sobol, -mindist or -maxdist, -conf or -nosym where there was none,
or other structures of the compounds, would give other structures for the same directories; the script then leaves the dimer alone and tells you so. Move the
directory of the dimer away if you want to start anew. Do not change -chunk while jobs of a dimer are in the queue.

With -conf the dimers are made of the conformations of the two compounds in *conf/monomer/compound.sdf*, written by
*generate_conformations.py* (see above), instead of the single structures in *COMPOUNDS*:
```
./run_calcs.py -ncore 32 -hours 48 -method sapt2+ -basis aug-cc-pvdz -dimers sample.dat -sobol 4096 -select 200 -mindist 0.8 -maxdist 2 -conf
```
The Sobol point then also tells which conformation of the first and which of the second compound a structure is made of, so
that the conformations, and their combinations, are spread evenly over the candidates. The position and the orientation of
the second compound for a point are the same with and without -conf. The table *sobol.csv* has the names of the two
conformations of each structure. Both compounds need a file with conformations, also if there is just one, as for an atom;
a dimer for which one is missing is skipped with a message. The selection with -select compares the distances between the
atoms of the two compounds only, not those within a compound.

The conformations do not include the minimized structure of a compound, the one in *COMPOUNDS*. Which structures of the
compounds the dimers are made of is your choice:

| Flags | Structures of the compounds |
|---|---|
| -sobol, or -sobol -minimized | the minimized structures only |
| -sobol -conf | the conformations only |
| -sobol -conf -minimized | the conformations and the minimized structures |

With -conf -minimized the minimized structure is one more conformation of each compound, as likely to be used as each of the
others, and has the name of the compound in *sobol.csv*. With 99 conformations in the file, one in a hundred structures of a
dimer has the first compound in its minimized structure, and as many the second.

Many structures are the same but for the numbering of the atoms: a water molecule with its two hydrogens exchanged, or
the two molecules of a water dimer taking each other's place. The selection treats such structures as the same one, so that
-select covers more structures that really differ. The symmetry operations are taken from the structure of each compound, or
with -conf of each conformation: atoms of the same element may change places if no distance within the compound changes by
more than 0.1 Angstrom, which holds for the rotations and reflections of a symmetric molecule, also if it is slightly
distorted. For a dimer of one compound the two molecules may change places as well. The script prints the number of
equivalent numberings it found, for instance 8 for the water dimer. With -nosym the atoms are taken as numbered, which you
need to continue a set of structures that was made that way.

The flag cannot be combined with -norient, -ndist, -absdist, -user, -opt or -esp. It needs the Python modules numpy
and scipy (*conda install -c conda-forge scipy*). The code that makes and selects the structures is in *dimer_sampling.py*; the
method and the code it is derived from are by Julian Köngeter.

For monomers the script computes the structure in *COMPOUNDS* of ACT-utilities (or the directory given
with -compounds), or, with -conf, all conformations
in *conf/monomer/compound.sdf* written by *generate_conformations.py* (see above):
```
./run_calcs.py -monomers monomers.dat -method MP2 -basis aug-cc-pvtz -conf -hours 72
```
Give a directory after -conf to take the files from somewhere else. One job per compound runs all
calculations one after the other: the script *compound-series.py* in the directory of the compound.
Conformation number i in the file (counted from zero) goes to directory i, e.g. 0000. If the job stops
before the series is complete, for instance at the time limit, the same command continues the series
where it ended. Finished calculations are skipped, and the job is not submitted again while it is still
in the queue. When there are more conformations in the file than before, the new ones are added to the
series. A directory with an input script for another structure, for instance from an earlier set of
conformations, is left alone and reported.

A calculation has finished when its file *i.out* has the energy (*i-output.xyz* for an optimization).
To store the calculations that finished in a results database while the series continues, give that
database with -db:
```
./results_db.py add mydata.db -method MP2 -basis aug-cc-pvtz -remove_files
./run_calcs.py -monomers monomers.dat -method MP2 -basis aug-cc-pvtz -conf -db mydata.db
```
Calculations in the database, for the same method and basis set, then count as finished, also when
their files were removed or their directory is gone, so these two commands can be repeated in any order.
A calculation in the database of another structure than the conformation with its number is left alone
and reported, as is a directory with another structure.

Without -conf there is one calculation per compound, in directory *0000*, also with -opt and -esp. Running the
script again does not repeat it if it has finished, if it is in a database given with -db, or if its job is
in the queue. A calculation of which the job never started is submitted again. One that started and stopped
without results (it has a log file or a file *slurm-\*.out*), for instance since it crashed, is run again at
most twice (flag -retries); the files of each attempt are kept, e.g. as *0000.log.1* and *slurm-123.out.1*. If
Slurm stopped it at the time limit, it is only run again with a larger -hours than before, and if it ran out of
memory only with a larger -ncores. Otherwise it is left alone and reported; delete the directory to start over. A file with another structure
in *COMPOUNDS* gives a new calculation, in *0001* and so on. When the queue does not accept a job, for
instance because you have as many jobs in the queue as allowed, the script submits no more jobs in that run,
but it still writes the job scripts. So you can give a selection of more compounds than the queue takes, and
run the same command again later until all calculations have been done:
```
./run_calcs.py -monomers monomers.dat -method HF -basis aug-cc-pvtz -esp
```

The memory for Psi4 is determined by each job when it starts: 80% (flag -memfrac) of the lowest of
the memory limit of its control group, which is what Slurm enforces, the memory Slurm gave the job
and the memory available on the machine. The job prints the amount. On a shared partition, such as
on dardel, the memory comes with the cores, so use more cores (flag -ncores) for a larger calculation,
or add a memory request when submitting, e.g. `sbatch --mem=28G compound-series.py`. On a machine without
Slurm, where several calculations may run at the same time, limit the memory per core (MB) with -mem.

Some more information is available directly from the script, by
```
./run_calcs.py -h
```

## Extracting inputs for ACT
The results of the calculations are read from the Psi4 log files and stored in a results database, from
which the *molprop* file for the Alexandria Chemistry Toolkit is written:
```
./results_db.py create mydata
./results_db.py add mydata.db -method MP2 -basis aug-cc-pvtz
./results_db.py molprop mydata.db -method MP2 -basis aug-cc-pvtz -o new.xml
```
See the next section for the details. The scripts *json2curve.py*, *results2xyz.py* and *create_dimer_pdb.py*
read the file *results.json* in the directory of a calculation. To get those files, add the calculations with
the flag -write_json, or extract them from a database.

## Storing calculations in a results database
Finished calculations can be stored in a results database, a single file that holds the Psi4 log file,
the input script, the output file of *run_calcs.py* (*i.out*, or *i-output.xyz* of an optimization)
and the content of *results.json* of many calculations in compressed form, and for
ESP calculations the files *grid.dat* and *grid_esp.dat* as well. A database takes less space than the
directories, it is one file to copy or share, and the energies in it can be looked up without unpacking anything.

Make a database and add all calculations at one level of theory to it:
```
./results_db.py create mydata -desc "SAPT2+ energies of dimers"
./results_db.py add mydata.db -method sapt2+ -basis aug-cc-pvdz
```
The second command reads the log files below the directory *sapt2+-aug-cc-pvdz*. Only calculations with a correct and complete log file are added.
The others are counted on the screen and listed with the reason in the file *results_db.log*.
Calculations that are in the database already are skipped, so you can run the command again when more
calculations have finished. No file in the directories is changed or removed. With the flag -write_json the
*results.json* files are written to the directories too.

A calculation that did not finish is not added, and gets no *results.json*: a job that stopped halfway
leaves a log file with the energy and the structure of the last step it made, which are not the result.
The log file has to show the end of the calculation: the final geometry of an optimization, the variables
that the job prints when the potential of an ESP calculation is done, the gradient of a single point
calculation (*run_calcs.py* always computes the forces), all the energy terms of a SAPT calculation.
An optimization, also the one before the potential in an ESP calculation, has to end with SCF iterations
that converged. A calculation of a single atom with *run_calcs.py --esp* therefore needs --fixed_geometry,
since the optimization of one atom stops with an error.
With -write_json, a *results.json* that an earlier version of the script wrote for such a calculation is
renamed to *results.json.failed*.

Two more flags of this command change what is there, in the database or on disk:
- With -update a calculation that is in the database already is replaced if its log file, input script,
  output file or ESP files on disk differ from those in the database, provided that the new log file is correct.
  When the log file is gone, for instance deleted with -remove_files, the files of that calculation that
  are not in the database yet, like an *i.out* left by an older version of this script, are added to it.
  A file that differs from the one in the database is then left alone and listed, since there is no log
  file to tell which one is right.
- With -remove_files the log file, the input script, the output file and the ESP files of the calculations
  that were just added are deleted from the directories. This is done per system (a compound or a dimer),
  as soon as all its calculations are stored and committed, such that the number of files goes down while the
  command runs. In a new database the files of the first few hundred calculations are deleted a bit later,
  once the compression dictionaries have been made. Each file is first read back from the database and
  compared to the file on disk, and no file of a system is deleted if any of them differs. If the command is
  interrupted, the systems that were done stay in the database and only the last one has to be added again.
  Other files, like
  *results.json*, and the directories stay. Without the output file only *run_calcs.py -conf -db* with this
  database sees that a calculation has finished; *run_calcs.py -monomers* without it runs the calculation again.
  Calculations added before the output files were stored get them with -update.

To see what is in a database:
```
./results_db.py info mydata.db
./results_db.py list mydata.db -system 'water#*' -count
```
Calculations can be selected with the flags -method, -basis, -type (for instance dimer-scans or dimer-sobol), -system, -index
and with a selection file (-sel) like the one for *run_calcs.py*. Put the database before these flags: each of
them takes all the words up to the next flag. If a selection matches nothing, the script tells which part of
it is not in the database.

The energies are available without unpacking any file, as a table on the screen or in a csv file, with
one line per calculation and one column per energy term. They are the numbers in *results.json*, in Hartree:
```
./results_db.py energies mydata.db -system 'water#*' -term InteractionEnergy Electrostatics Exchange
./results_db.py energies mydata.db -type dimer-scans -csv energies.csv
```
For anything else you can use an SQL query, which can only read from the database:
```
./results_db.py sql mydata.db "SELECT system, count(*) FROM calc GROUP BY system"
```
The tables are listed by `./results_db.py sql -h`.

A molprop file for the Alexandria Chemistry Toolkit can be written directly from a database:
```
./results_db.py molprop mydata.db -method sapt2+ -basis aug-cc-pvdz -o new.xml
```
The calculations are selected with the flags above, and all selected levels of theory go to the one file.
The bonds in the compounds are taken from reference structures, one file *name.sdf* for each compound,
in the directory given by the -compounds flag (default the directory *COMPOUNDS* of ACT-utilities); these
are not in the database. For a compound without a reference structure the bonds are determined from the
coordinates of the calculations instead, which is noted in the log file (-g, default *molprop.log*). That
fails or gives wrong bond orders for some compounds, like strained rings and hypervalent compounds. See `./results_db.py molprop -h` for the
other flags, like -dEmax, -rmax, -rmin, -dimsel, -deltaHF and -se. If the program *alexandria* is found, the
file is processed by `alexandria edit_mp`.

The molprop command uses the results that were stored when the calculations were added. After a fix of the
reader of the log files, the stored log files can be interpreted again:
```
./results_db.py reread mydata.db -type monomer-esp -ncore 8
```
This replaces the stored results that differ. A calculation whose log file cannot be interpreted, or whose
energies would change, keeps its results; those are listed in *reread.log*. With -dry_run only the
calculations whose results would change are counted. Databases made before December 2026 need this for
correct multipoles: the dipole of a molecule was left out if a component had a nuclear part of exactly zero,
and the off-diagonal elements of the quadrupole were sometimes left out as well.

To remove calculations from a database:
```
./results_db.py remove mydata.db -system water#ammonia -index 0261
```
The script shows how many calculations match and asks for confirmation before it removes them;
with -yes it does not ask, which a batch job needs. Files on disk are not touched.

Databases made before 21 December 2026 may hold calculations that did not finish, see above. To find and
remove them:
```
./results_db.py remove mydata.db -failed -dry_run -ncore 8
./results_db.py remove mydata.db -failed -dir . -ncore 8
```
The stored log files are read again for this. The first command only counts the calculations that did not
finish, the second one removes them, without asking for confirmation such that it can run in a batch job;
both list them with the reason in the file *failed.log*. A selection, like -type monomer-esp, limits the check to those calculations. With -dir the
*results.json* files of the removed calculations in the directories below that directory are renamed to
*results.json.failed*: as long as *results.json* is there, *run_calcs.py* takes the calculation for
finished and does not run it again. A calculation without a stored log file cannot be checked and is kept.
Make a new molprop file afterwards.

To get the files of calculations back in the directory layout of *run_calcs.py*:
```
./results_db.py extract mydata.db -system water#ammonia -o restored
```
Existing files are not overwritten. Add -esp to get the files *grid.dat* and *grid_esp.dat* of ESP calculations too.

To look at the structures of calculations, for instance the optimized structure and the conformations of a
compound, write them to one structure file:
```
./results_db.py structures mydata.db -system water -type monomer-opt monomer-sp -o water.sdf
./results_db.py structures mydata.db -system water#ammonia -o dimer.pdb
```
The ending of the name gives the format: an sdf file with a record per structure, a pdb file with a model
per structure (one system only) or an xyz file with a frame per structure. The structures are those in
*results.json*, the final one of an optimization, in the order of the command list. Each comes with the energy
of its calculation and with how far that is, in kJ/mol, above the lowest energy of that system in the file;
in an sdf file these are the data items *energy* and *relative_energy*. SAPT calculations have no total
energy. The bonds, their orders and the formal charges are those of the reference structure of each
compound in the directory COMPOUNDS of ACT-utilities, or in the directory given with -compounds, and they are
the same in all structures of a system, whatever the distances. For a compound without a reference
structure with the same atoms in the same order, atoms that are close are bonded by a single bond.

To check that a database and all the files in it are intact:
```
./results_db.py verify mydata.db
```

### A data set in several databases
A data set can be split over several databases, for instance one with the calculations that were
distributed before and one with those that were added since. The commands that read (list, energies, sql,
molprop, info, extract, structures and verify) take any number of databases and treat them as one data set:
```
./results_db.py list base.db update1.db -system 'water#*'
./results_db.py energies base.db update1.db -type dimer-scans -csv energies.csv
```
The order of the databases matters, the earliest comes first. If two databases have a calculation with
the same method, basis set, type, system and index, the one in the later database is used.

A manifest is a small JSON file that lists the databases of a data set in order, with the number of
calculations, the size and the SHA-256 checksum of each. It can be given instead of the databases,
which have to stay where they are relative to it:
```
./results_db.py manifest base.db update1.db -o mydata.json -desc "SAPT2+ energies of dimers"
./results_db.py info mydata.json
./results_db.py verify mydata.json
```
The last command checks each database, also against the manifest, which tells whether a copy of the
data set is complete. To distribute more calculations later, make a new database with them and write
the manifest again with that database added at the end. The databases that were distributed before
need not change.

A calculation in an earlier database that should not be used anymore can be listed as withdrawn in a
later database, without changing the earlier one:
```
./results_db.py withdraw update1.db -in base.db -system water#ammonia -index 0261 -reason "wrong geometry"
./results_db.py list mydata.json -withdrawn
```
When the databases are read as one data set that calculation is left out. With -undo it is taken off the
list again.

To join databases into a single new one:
```
./results_db.py merge alldata mydata.json
./results_db.py merge alldata base.db update1.db
```
The new database has what the data set has: the later version of a calculation that is there twice, and
no withdrawn calculations. The databases it is made from are not changed.

### Requirements
The script needs Python 3.14 or newer, or else the Python package *zstandard*
(`conda install -c conda-forge zstandard`). See
```
./results_db.py -h
./results_db.py add -h
```
for more information.

## Updating the structures in ACT-utilities
The script *update_compounds.py* puts the structures from geometry optimizations (`run_calcs.py -opt`) into the
directory *COMPOUNDS* of ACT-utilities. Give it the directory in your copy of the ACT-utilities repository,
such that you can inspect the changes with git and make a pull request there:
```
./update_compounds.py -method MP2 -basis aug-cc-pvtz -compounds ~/ACT-utilities/share/COMPOUNDS -dryrun
```
With -dryrun the script prints what it would do without changing any file. It reads the optimizations in
*MP2-aug-cc-pvtz/monomer-opt* below the working directory, and those in the results databases given with -db.
The structure is taken from the file *i-output.xyz*, which an optimization writes when it has finished, or
else from the final structure in *results.json* (in a database: the content of that file), which is there for
converged optimizations only. If a compound has more than one optimized structure, for instance
from different conformations, the one with the lowest energy is used. All compounds with an optimized structure
are updated, or those in a selection file (flag -monomers).

In *compound.sdf* the coordinates of the first structure are replaced and the comment line gets the level of
theory and the energy. The calculation is also described in data items of the structure, which are changed if
the file has them and added otherwise: *program* (Psi4), *method*, *basis*, *energy*, the final energy of the
optimization, and *energy_unit* (Hartree):
```
>  <energy>
-76.34409167

>  <energy_unit>
Hartree
```
A file without the line `$$$$` that ends a structure gets one. The atoms and their
order, the bonds, the other data items and further structures in the file stay as they are. Therefore a
compound is not updated, and listed at the end with the reason, if
- there is no file *compound.sdf*,
- the elements of the atoms, in the order of the calculation, differ from those in the file,
- bonds formed or broke during the optimization, for instance a proton that moved in a zwitterion. Two
  atoms count as bonded if their distance is less than 1.3 times the sum of their covalent radii, and the
  optimized structure is compared to the one in the file,
- the optimized structure is another stereoisomer than the one in the file. This is checked with
  [RDKit](https://www.rdkit.org), and not at all if that is not installed.

With -force the last two checks are skipped. Running the script again changes nothing. Note that
*run_calcs.py* starts a new calculation for a compound whose structure in *COMPOUNDS* changed.

## Tests
The directory *tests* has tests of the reader of Psi4 log files (*psi4reader.py*), of the results database and of the molprop writer (*molprop_writer.py*), on a few small
Psi4 calculations, and of the script that generates conformations. Run them with
```
pytest tests
```
