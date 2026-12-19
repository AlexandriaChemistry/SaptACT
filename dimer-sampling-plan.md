# Plan: Sobol sampling of dimer structures in run_calcs.py

Status: stages 1 to 4 are in main (pull requests 55, 57 and 58,
2026-12-19), stage 5 is implemented on the branch `orient-uniform`.
Written 2026-12-19, after the decisions in section 3.

## 1. Goal

`run_calcs.py -dimers` should be able to make a set of dimer structures that
covers the relative positions and orientations of the two compounds evenly,
is the same every time it is made, and can be thinned to the structures that
differ most from each other. The method comes from the script
`sobol_fsp_sampling_multimers_nm.py` by Julian Köngeter (csb,
`/home/julkon/sampling`), which is not in a repository. The parts of it that
fit SaptACT are moved into this repository, with Julian as their author.

## 2. What there is now

### run_calcs.py

With `-norient N -ndist M` the function `run_one_dimer` rotates both
compounds randomly and puts the second one at M distances along z. The
distance is the closest contact relative to the sum of the Van der Waals
radii of the two closest atoms (`-mindist`, `-maxdist`). This has three
weaknesses:

- **The orientations are not uniform.** `orient()` draws all three angles
  uniformly. In a check with 200,000 draws, 29% of the approach directions
  fell within the cap |x| > 0.9 around the x axis of the compound, where a
  uniform distribution gives 10%.
- **A run cannot be repeated or continued.** There is no seed, and a second
  run adds new directories instead of recognising the earlier ones.
- **Each structure is a job of its own.** Hundreds of structures per dimer
  mean hundreds of jobs.

### The Sobol script

- `generate` places the moving compound with a six-dimensional Sobol
  sequence: direction of its centre of mass (2), orientation (3) and
  distance (1). It rejects candidates with atoms too close or a centre of
  mass distance out of range.
- `subsample` computes an interaction energy for every candidate with
  OpenMM, keeps those in an energy window, and selects the most different
  ones by farthest-point sampling on all distances between atoms of
  different compounds, plus the energy. Optionally it distorts the monomers
  afterwards, by bond and angle changes or along normal modes.

## 3. Decisions

Taken by David van der Spoel on 2026-12-19:

- D1. The distance coordinate is the closest contact relative to the sum of
  the Van der Waals radii, the meaning `-mindist` and `-maxdist` already have.
  There is no variant with the centre of mass distance.
- D2. No energy screening in SaptACT. It will be done in ACT later.
- D3. Flexible monomers come from the conformations that
  `generate_conformations.py` writes (`-conf`). The normal-mode sampling is
  not taken over.
- D4. Julian is part of the team and agrees to his code going into SaptACT.

Choices made in this plan, confirmed by David van der Spoel on 2026-12-19:

- C1. The Sobol structures go into their own directory `dimer-sobol`, next
  to `dimer-scans` (section 5.4).
- C2. `orient()` is corrected as well (stage 5).
- C3. A series of a dimer can be split over several jobs (section 5.5).

## 4. What is taken over

| Part of the Sobol script | Here | Reason |
|---|---|---|
| `sobol_points`, `rotation`, the placement loop of `generate` | Taken over | Reproducible, even coverage |
| `descriptor`, `scale`, `farthest_points`, removal of duplicates | Taken over, without the energy | Works on the geometry alone |
| `minimum_distance`, `geometry_allowed` | Replaced | The contact distance is set exactly (section 5.2), so nothing needs to be rejected for it |
| `symmetry_permutations` | Replaced by `symmetries` in `dimer_sampling.py`, which takes the operations from the structure | See section 5.6 |
| OpenMM energies, energy window, energy regions | Left out | D2 |
| Normal-mode and bond/angle perturbation, Hessian readers | Left out | D3 |
| Multimers, shells, PDB and CSV files of the candidates | Left out | `run_calcs.py` and SAPT handle two compounds, and write job directories directly |

## 5. Design

### 5.1 Files

- `dimer_sampling.py`, a new module that `run_calcs.py` imports when
  `-sobol` is given. It holds functions on arrays of coordinates only: no
  files, no Psi4, no ACT-utilities. It needs numpy and scipy
  (`scipy.stats.qmc.Sobol`); RDKit only for the symmetry of stage 4.
- `run_calcs.py`: new flags, a new branch for `-sobol` in `run_one_dimer`,
  and the series job for dimers.
- `tests/test_dimer_sampling.py` and additions to `tests/test_run_calcs.py`.

### 5.2 Placement

The first compound stays where it is, with its centre of mass at the origin.
For candidate i the Sobol point q (unscrambled, so always the same) gives:

| Coordinate | Meaning | Value |
|---|---|---|
| q0, q1 | direction d of the second compound | phi = 2 pi q0, cos(theta) = 2 q1 - 1 |
| q2, q3, q4 | its orientation, Rz(alpha) Ry(beta) Rz(gamma) | alpha = 2 pi q2, gamma = 2 pi q3, cos(beta) = 2 q4 - 1 |
| q5 | relative contact distance s | s = mindist + q5 (maxdist - mindist) |
| q6, q7 | conformations of the two compounds, with `-conf` only | floor(q6 n1), floor(q7 n2) |

The second compound is rotated and then moved along d to the distance r at
which the smallest value of d_ij / (R_i + R_j) over all pairs of atoms i of
the first and j of the second compound equals s, with R the Van der Waals
radii of `data/vdwradii.dat`. This r has a closed form. For each pair, with
c the vector from atom i to atom j before the move,

    r_ij = -c.d + sqrt((c.d)^2 - c.c + (s (R_i + R_j))^2)

and r is the largest r_ij. A candidate is dropped if no pair has a real
root or r is not positive (a compound that would have to pass through the
other one).

This differs in one detail from the present code, which takes the pair of
atoms with the shortest distance and divides by their radii. The smallest
ratio is the better measure when hydrogens and heavy atoms are both close.

### 5.3 Selection

- The descriptor of a candidate is the list of all distances between an atom
  of the first and an atom of the second compound.
- Candidates with the same descriptor, rounded to 1e-5 Angstrom, are
  duplicates; the one with the lowest index is kept.
- Each column is scaled with its median and interquartile range.
- Farthest-point sampling starts from the candidate closest to the origin of
  the scaled descriptors and adds the one farthest from all chosen so far.
  Ties go to the lowest index.

The selection is incremental: the first M structures chosen are the same
whatever the total number asked for. Raising `-select` later therefore only
adds structures.

### 5.4 Flags and directories

| Flag | Meaning |
|---|---|
| `-sobol N` | Make N Sobol candidates for each dimer. Powers of two cover best. |
| `-select M` | Keep the M candidates that differ most. Without it all are kept. |
| `-mindist`, `-maxdist` | Range of the relative contact distance. Must be given with `-sobol`: the defaults (2.5 and 5.0) are not meant as relative values. |
| `-chunk K` | Divide the calculations of a dimer over jobs of K directories each. Without it one job runs them all. |
| `-nosym` | Do not use the symmetry of the compounds in the selection (section 5.6). |
| `-minimized` | With `-conf`: the structure of each compound in COMPOUNDS is a conformation as well, the first, unless it is among the conformations already. Without `-conf`: the minimized structures only, which is what happens without the flag too. Asked for by David van der Spoel on 2026-12-19, branch `dimer-sobol-minimized`. Stored in `sobol.json` if `-conf` is used. |
| `-conf` | Take the structures of the compounds from the conformations in `conf/monomer`. |

`-sobol` cannot be combined with `-norient`, `-ndist`, `-absdist`, `-user`,
`-opt`, `-esp` or `-freq`.

The structures go into `method-basis/dimer-sobol/mon1#mon2/0000`, `0001` and
so on, numbered by their rank in the selection. A directory of their own
keeps them apart from the scans in `dimer-scans`, which are numbered from
0200, and lets `results_db.py` select them with `-type dimer-sobol`. For
that, `sobol` is in the list `calcs` in `results_db.py` and in the types of
dimers that `molprop_writer.py` reads. Four digits allow 10,000 structures
per dimer.

Each dimer directory gets a file `sobol.json` with the flags used (N,
mindist, maxdist, whether `-conf`, and the chunk size) and a checksum of
the structures of the two compounds, and a file
`sobol.csv` with one line per selected structure: directory, Sobol index,
the angles, s, r and the distance to the structures selected before it;
with `-conf` the names of the two conformations as well. The job script carries
the Sobol index as its remark (`sobol-<index>`), which ends up in the
results. The coordinates are rounded to 1e-6 Angstrom before they are
written, so that a second run compares equal numbers.

### 5.5 Jobs and repeated runs

- One series job per dimer runs its calculations one after the other, with
  `write_series_script` as for the conformations of a monomer. With
  `-chunk K` the series is split into jobs of K directories (C3): directory
  i is always in part i // K, with the script `mon1#mon2-series-000.py` and
  so on and the part number at the end of the job name. A part is submitted
  if it has calculations left and is not in the queue. Since a directory
  does not change part, a part that is in the queue is never run by a second
  job. Another K while jobs of the dimer are in the queue is refused for
  that reason. Series scripts that the run did not write are removed: they
  divide the directories in another way or have nothing left to do.
- A second run with the same flags skips what has finished, does not submit
  a series that is in the queue, and leaves a directory with another
  structure alone, as the monomer series does. `write_dimer_input` gets a
  function for the geometry lines, as `geometry_lines` for monomers, so that
  the comparison uses what is written.
- A second run with another N, mindist or maxdist, with or without `-conf`
  where the first was not, or with other structures of the compounds (a new
  set of conformations, an updated structure in COMPOUNDS) would select
  other structures for the same ranks. `run_calcs.py` compares the flags and
  the checksum of the structures with `sobol.json` and, if they differ,
  leaves that dimer alone with a message and goes on with the other dimers. A smaller `-select` than before works
  on the first structures only and keeps the longer `sobol.csv`.
- If there are fewer different structures than `-select` asks for, all of
  them are used, with a message.

### 5.6 Symmetry

As in the Sobol script, the descriptor of a structure is put in the order,
out of all orders that the symmetry allows, that comes first when the lists
of distances are compared number by number (rounded to 1e-5 Angstrom).
Equivalent structures then have the same descriptor: exact duplicates are
removed and near-equivalent ones are close to each other in the
farthest-point sampling. The distance between two such descriptors is never
smaller than the smallest distance over all numberings, so no difference is
hidden. Where two orders of one structure start with nearly the same
distances the choice between them is arbitrary, and two near-equivalent
structures can still end up far apart; that leaves some redundancy in.

The symmetry operations are not taken from the bond graph
(`symmetry_permutations` of `generate_conformations.py`), as first planned
and as the Sobol script does, but from the structure: the ways to renumber
atoms of the same element that change no distance within the compound by
more than 0.1 Angstrom (`symmetries` in `dimer_sampling.py`). Reasons:

- For a rigid compound only these give equivalent dimers. Exchanging two
  hydrogens of a methyl group of ethanol, which the bond graph allows, gives
  a structure with other distances to the rest of the molecule, never one of
  the candidates.
- The bond graph gives very many operations for ordinary compounds: 6 for
  each methyl and 2 for each methylene group, 48 for 1-butanol and 4608 for
  its dimer, above any practical limit, upon which nothing would be used,
  not even the exchange of the two molecules. The structure gives the point
  group: 2 for water, 12 for benzene, 24 for methane, 48 for SF6.
- No RDKit and no bonds are needed.

With `-conf` each conformation has its own operations. The tolerance lets a
slightly distorted conformation of a symmetric molecule keep its symmetry.
Because of the tolerance the operations found are completed to a group.
Two molecules of one compound can also take each other's place (the
transposed distances). If a structure has more than 4096 orders, only that
exchange is used, with a message.

`sobol.json` stores whether symmetry was used. `-nosym` turns it off, and is
needed to continue a set of structures made before this stage, for which
the file has no such entry.

Measured for water#water, 200 structures out of 4096 points: the mean
distance of a selected structure to the nearest other one, in the best of
the 8 numberings, is 0.81 Angstrom with and 0.58 without symmetry; the
smallest 0.34 and 0.17.

## 6. Stages

Each stage is a branch and a pull request of its own.

1. `dimer_sampling.py` with placement and selection, and its tests.
2. `-sobol` and `-select` in `run_calcs.py`: directories, `sobol.json`,
   `sobol.csv`, series job, `-chunk`, `sobol` in `results_db.py` and
   `molprop_writer.py`, README.
3. `-conf` with `-sobol`: flexible monomers. The sequence has eight
   coordinates, of which the last two give the conformations; the first six
   are those of the sequence of six, so the placement for a point does not
   depend on `-conf`. With n conformations and N a multiple of n points
   each conformation is used N/n times. A dimer of which a compound has no
   file with conformations is skipped with a message. The descriptor of the
   selection stays the distances between the atoms of the two compounds:
   with the distances within the compounds added, farthest-point sampling
   would prefer the most distorted conformations.
4. Symmetry: the descriptor is made the same for structures that differ by
   an exchange of equivalent atoms, or of the two compounds of a homodimer
   such as water#water. Without this stage equivalent structures count as
   different, which costs some redundancy but is not wrong. See section 5.6
   for how it is done, which is not as first planned.
5. `orient()` draws uniform orientations (C2). Independent of the other
   stages. Done on the branch `orient-uniform` (2026-12-19): the angles
   come from `random_angles()`, with the sine of beta uniform instead of
   beta itself, and gamma over the whole circle instead of half. Checked on
   the rotation matrix of 20,000 draws: each of its nine elements is larger
   than 0.9 in size in 10% of the draws, where it was 7 to 29%. The
   orientations are random still, not the same in every run.

## 7. Tests

- Rotation matrices are orthonormal with determinant 1; the directions of a
  Sobol set are uniform.
- After placement the smallest ratio equals s and no pair is below it; two
  single atoms end at r = s (R1 + R2).
- The same call gives the same structures; the first N candidates of 2N are
  those of N.
- Farthest-point sampling on a small set with a known answer; the first M of
  a larger selection are the selection of M; duplicates are removed.
- `run_calcs.py -dryrun -sobol 64 -select 8` writes eight directories, the
  series script and the two files. A second run adds nothing, `-select 12`
  adds four, another `-mindist` is refused with a message.
- `-chunk`: the parts, their job names, a part in the queue, another chunk
  size while a job is in the queue.
- `results_db.py` and the molprop writer read `dimer-sobol` as they read
  `dimer-scans`.
- The combinations of flags that are not allowed give a message.
- Stage 3: the conformations in the scripts are those in `sobol.csv`; they
  and their combinations are used equally often; one conformation gives the
  structures made without `-conf`; other conformations than before are
  refused.
- Stage 4: the operations of water, ammonia, methane and benzene; the
  descriptor of water#water does not change when the hydrogens of one water
  or the two waters are exchanged; a structure and its mirror image in a
  symmetry plane of the first compound are one structure for the selection;
  the selected structures are further apart with symmetry than without.

The conda job of the CI fails on a skipped test, so scipy has to be in its
environment. The act-utilities package depends on numpy but not on scipy,
which is therefore on the install line of `.github/workflows/tests.yml`.
The job without conda has neither and skips these tests.

## 8. Not in this plan

- Energy screening, an energy window and a balance between attractive and
  repulsive structures: later, in ACT (D2). Until then the selection is by
  geometry alone, and only `-mindist` keeps strongly repulsive structures
  out.
- Normal-mode (Wigner) distortions of the monomers (D3). If they are wanted
  later, they fit best as a mode of `generate_conformations.py`.
- Clusters of more than two compounds.
- `-db` for dimers, so that a structure in a results database counts as
  finished. It works for monomers only now.
