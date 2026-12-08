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
the compounds in your selection file have to be present in it.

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
and so on. You also need to make sure that either the monomers are in the xyz/monomers directory
(in correct xyz format). 

Then, you can run the script
```
./run_calcs.py -v -ncore 32 -hours 48 -dimers sample.dat -ndist 3 -mindist 0.95 -maxdist 1.05 -norient 4 
```
This will create a subdirectory method-basisset/dimer-scans in which you find the results sorted by dimer name.
The above command line will generate 4 sets of random rotations of the two molecules and place them at three distances along
the vector connecting the nearest two atoms in the dimer. The distances are determined from the sum of the Van der Waals radii
of the two closest atoms and then scaled by the factors indicated, in this case 0.95, 1.0, 1.05. The command should give you
3 x 4 calculations per dimer. Note that you can change the SAPT level of theory by using the -method and -basis flags.


Alternatively, you prepare your own structures of dimers that you put in a "user" directory.
In that case the filenames should correspond to monomer1#monomer2xxx.pdb where xxx is a number. 
The selection file remains the same, but you have to use a slightly different command line to do the SAPT calculations:
```
./run_calcs.py -v -ncore 32 -hours 48 -dimers sample.dat -user 
```

For monomers the script computes the structure in xyz/monomers, or, with -nconf, conformations
taken from gromacs/compound/index/index.xyz:
```
./run_calcs.py -monomers monomers.dat -method MP2 -basis aug-cc-pvtz -nconf 100 -hours 72
```
With more than one conformation, one job per compound runs all calculations one after the other: the
script *compound-series.py* in the directory of the compound. Conformation number i (counted from zero) goes to
directory i, e.g. 0000. If the job stops before the series is complete, for instance at the time limit,
the same command continues the series where it ended. Finished calculations are skipped, and the job is
not submitted again while it is still in the queue. A directory with an input script for another structure,
for instance from an earlier version of this script, is left alone and reported.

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
the input script and the content of *results.json* of many calculations in compressed form, and for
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

Two more flags of this command change what is there, in the database or on disk:
- With -update a calculation that is in the database already is replaced if its log file, input script or
  ESP files on disk differ from those in the database, provided that the new log file is correct.
- With -remove_files the log file, the input script and the ESP files of the calculations that were just
  added are deleted from the directories. Each file is first read back from the database and compared to
  the file on disk, and nothing at all is deleted if any of them differs. Other files, like *results.json*,
  and the directories stay.

To see what is in a database:
```
./results_db.py info mydata.db
./results_db.py list mydata.db -system 'water#*' -count
```
Calculations can be selected with the flags -method, -basis, -type (for instance dimer-scans), -system, -index
and with a selection file (-sel) like the one for *run_calcs.py*.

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
in the directory given by the -compounds flag (default *COMPOUNDS*); these are not in the database. For a
compound without a reference structure the bonds are determined from the coordinates of the calculations
instead, which is noted in the log file (-g, default *molprop.log*). See `./results_db.py molprop -h` for the
other flags, like -dEmax, -rmax, -rmin, -dimsel, -deltaHF and -se. If the program *alexandria* is found, the
file is processed by `alexandria edit_mp`.

To remove calculations from a database:
```
./results_db.py remove mydata.db -system water#ammonia -index 0261
```
The script shows how many calculations match and asks for confirmation before it removes them.
Files on disk are not touched.

To get the files of calculations back in the directory layout of *run_calcs.py*:
```
./results_db.py extract mydata.db -system water#ammonia -o restored
```
Existing files are not overwritten. Add -esp to get the files *grid.dat* and *grid_esp.dat* of ESP calculations too.

To check that a database and all the files in it are intact:
```
./results_db.py verify mydata.db
```

### A data set in several databases
A data set can be split over several databases, for instance one with the calculations that were
distributed before and one with those that were added since. The commands that read (list, energies, sql,
molprop, info, extract and verify) take any number of databases and treat them as one data set:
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

## Tests
The directory *tests* has tests of the reader of Psi4 log files (*psi4reader.py*), of the results database and of the molprop writer (*molprop_writer.py*), on a few small
Psi4 calculations. Run them with
```
pytest tests
```
