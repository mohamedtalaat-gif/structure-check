# structure-check

A Python package and a command line that read a PDB or an mmCIF file strictly and either accept it or refuse it, with the line, the columns and the reason. It repairs nothing: no column is guessed, no record is skipped, no atom is dropped, and a refused file gives no atoms. It uses the Python standard library only, runs offline, and reads one file at a time. I wrote it so that a number computed from a structure file, an area, a contact or a burial, is never computed from a file that a reader had quietly mended.

```bash
python -m structure_check tests/fixtures/valid/single.pdb      # from a clone of this repository, Python 3.10 or later
```

```
tests/fixtures/valid/single.pdb: valid, pdb, 1 model, 65 atoms in all (65 in the first model), content 4ec0e8c374899a55
```

```bash
python -m structure_check tests/fixtures/hostile/pdb_nan_x.pdb
```

```
tests/fixtures/hostile/pdb_nan_x.pdb: refused, 1 problem
  line 4: bad-coordinate: A coordinate is not a plain decimal number in the form the format fixes. columns 31-38 [     nan]
```

The exit status is 0 when every file is valid, 1 when any file is refused and 2 when a file cannot be read or an option is wrong. `pip install .` in a clone puts the command `structure-check` on the path.

| Option | Meaning |
|---|---|
| `--format pdb` or `--format mmcif` | read the file as that format; by default the first record decides (`data_` means mmCIF, a PDB record name means PDB) |
| `--json` | print the whole report of each file as JSON, keys in order, instead of one line for each problem |
| `--max-atoms N` | refuse a file with more atoms than N (default 1000000) |
| `--max-bytes N` | refuse a file larger than N bytes (default 268435456) |
| `-` as a file name | read standard input |

## From Python

```python
import structure_check as sc

report = sc.check_file("model.pdb")          # a dict, described below
if report["verdict"] == "valid":
    ...

report, models = sc.read_bytes(data)         # raises sc.Refused, with .report, when the file is refused
atom = models[0][0]                          # Atom(model, line, group, serial, key, alt, res_name, element, x, y, z, occupancy, b_factor)
atom.xyz()                                   # Angstrom as floats; x, y and z themselves are whole micro-Angstrom
report, models = sc.analyze(data)            # never raises for a bad file; models is None when it is refused
```

`check_bytes`, `check_file`, `read_bytes` and `analyze` take `(data, fmt=None, limits=None)`; `limits` may hold `max_bytes`, `max_atoms`, `max_problems_scanned` and `max_close_pairs`, each a positive whole number, and anything else raises `ValueError`. A coordinate is kept as a whole number of micro-Angstrom, read from the text without passing through a float, so the distance test is integer arithmetic and gives the same answer on every machine.

## What it checks

PDB, version 3.3 of the wwPDB format, by column:

- the bytes: not empty, only tab, line feed, carriage return and the printable ASCII range, so a byte order mark, UTF-16, a control character and non-ASCII text (also in a REMARK) are refused; every line ends with LF or every line with CRLF, never both, and a lone CR is refused; no line of more than 80 characters (blanks after column 80 do not count); no blank line between records (blank lines at the end are accepted);
- the records: every record name is one of the 55 of the format, nothing follows END, and the last record is END or ENDMDL, so a file that was cut is seen;
- ATOM and HETATM: every field is tested against its pattern and its columns, and columns 12, 21 and 28 to 30 must be blank. The serial is digits, the atom name is four printable characters that are not all blank, the alternate location, chain and insertion code are one letter, digit or blank, the residue name is one to three letters or digits, the residue number is a whole number right-justified in four columns, the coordinates are right-justified decimals with exactly three decimals, the occupancy is blank or two decimals from 0.00 to 1.00, the B-factor is blank or two decimals, the element is required and must be a capital-letter symbol of the table of 118 elements or D, and the charge is blank or a digit and a sign. A record shorter than 54 characters is refused;
- MODEL and ENDMDL: the model number is a whole number of 1 or more in columns 11 to 14 and unused before, models are not nested and each is closed, and once a file uses models no atom stands outside one. Every model holds the same atoms (chain, residue number, insertion code, atom name, alternate location, residue name and element) as the first, in any order;
- ANISOU repeats the identity of the atom before it and holds six whole numbers; TER has a whole serial or none; CONECT is made of five-column whole numbers and every serial it names is an atom of the file;
- identity: inside one model no two atoms have the same chain, residue number, insertion code, atom name and alternate location;
- distance: inside one model no two heavy atoms are closer than 0.5 Angstrom, strictly. Hydrogen and deuterium are not compared, and two atoms with different alternate location letters are not compared with each other.

mmCIF, the syntax of CIF 1.1 and the atom_site category:

- the same rule on bytes and line endings, and no line of more than 10000 characters;
- the syntax: exactly one data block, comments, quoted values, text fields, tags of the form `_category.item` without a repeat (case does not count), loops that are whole (tags, then a multiple of that many values, then something else), no value without a tag, no tag without a value, and no `save_`, `global_`, `stop_`, `$` or bracket token;
- the atom_site category, as a loop or as single items, and nothing else in that loop. Required: `group_PDB`, `id`, `type_symbol`, `Cartn_x`, `Cartn_y`, `Cartn_z`, and one of the label or auth form of the atom name, the residue name and the chain. Each row: the group is ATOM or HETATM, the id is a whole number and unique, the element is in the table, each coordinate is an unquoted decimal of at most four digits before the point and six after it, names are printable text that is not `?` or `.`, the alternate location and the insertion code are one character or unknown, the sequence numbers are whole or unknown, the model number is 1 or more, the occupancy is unknown or from 0 to 1, and the B-factor is unknown or at most 9999.99 in size. Quoted numbers are refused; quoted names and symbols are accepted;
- models, identity and distance as for PDB, with the identity made of the chain, both sequence numbers, the insertion code, the atom name and the alternate location. Models are the groups of rows with one model number, in the order in which a number first appears.

A report lists every check as passed, failed or not run. The problems of the syntax, the records and the fields are collected from the whole file until 1000 have been found (then the scan stops and the report says so); the checks of identity, models, connections and distance run only on a file whose records are all in form, because they need its atoms. Fifty are listed with their line, columns and value; the count is exact up to the stop. The distance scan stops after 20 close pairs and says so in the same way.

## The problems

Sixty-five codes, each with one fixed sentence. A report holds nothing else about a problem than its code, that sentence, the line, the columns, the name of the field and the value found (printable ASCII, cut at 40 characters). It never holds an exception text or a path. A test compares this table with the code.

| Code | Check | Sentence |
|---|---|---|
| `file-too-large` | limits | The file is larger than the limit set for this check. |
| `too-many-atoms` | limits | The file has more atoms than the limit set for this check. |
| `too-many-problems` | limits | The scan stopped because the number of problems reached the limit. |
| `bad-format-option` | encoding | The format asked for is not pdb or mmcif. |
| `empty-file` | encoding | The file has no content. |
| `not-text` | encoding | The file contains a byte that is not tab, line feed, carriage return or printable ASCII. |
| `unknown-format` | encoding | The file is neither a PDB file nor an mmCIF file. |
| `bare-carriage-return` | lines | A carriage return that is not followed by a line feed was found. |
| `blank-line` | lines | A blank line stands between records. |
| `line-too-long` | lines | A line is longer than the format allows. |
| `mixed-line-endings` | lines | The file mixes line feed and carriage return plus line feed as line endings. |
| `atom-record-short` | records | An ATOM or HETATM record ends before the end of the z coordinate. |
| `missing-end` | records | The last record is neither END nor ENDMDL, so the file may be cut off. |
| `record-after-end` | records | A record follows the END record. |
| `unknown-record` | records | The record name is not one of the PDB record names. |
| `bad-alt-loc` | fields | The alternate location indicator is not a letter, a digit or a blank. |
| `bad-anisou` | fields | An ANISOU record does not hold six whole numbers in its columns. |
| `bad-atom-name` | fields | The atom name is empty. |
| `bad-b-factor` | fields | The temperature factor is not blank and is not a plain decimal number. |
| `bad-chain-id` | fields | The chain identifier is not a letter, a digit or a blank. |
| `bad-charge` | fields | The charge is not blank and is not a digit followed by plus or minus. |
| `bad-conect` | fields | A CONECT record holds a field that is not a whole number five characters wide. |
| `bad-coordinate` | fields | A coordinate is not a plain decimal number in the form the format fixes. |
| `bad-element` | fields | The element symbol is not one of the element symbols. |
| `bad-insertion-code` | fields | The insertion code is not a letter, a digit or a blank. |
| `bad-occupancy` | fields | The occupancy is not blank and is not a decimal number from 0 to 1. |
| `bad-residue-name` | fields | The residue name is empty or holds a character that is not a letter or a digit. |
| `bad-residue-number` | fields | The residue number is not a right-justified whole number of up to four digits. |
| `bad-serial` | fields | The atom serial number is not a right-justified whole number of up to five digits. |
| `bad-ter` | fields | A TER record has a serial number that is not a whole number. |
| `cif-bad-field` | fields | A value is empty, unknown, or holds a character it may not hold. |
| `cif-bad-group` | fields | The group is neither ATOM nor HETATM. |
| `cif-bad-id` | fields | The atom id is not a whole number. |
| `element-missing` | fields | The element symbol is missing, so the atom cannot be classed as hydrogen or heavy. |
| `nonblank-spacer` | fields | A column that must be blank is not blank. |
| `cif-duplicate-id` | identity | Two atoms have the same id. |
| `duplicate-atom` | identity | Two atoms of one model have the same identity. |
| `no-atoms` | identity | The file has no atom. |
| `atom-outside-model` | models | An atom stands outside a model in a file that has models. |
| `bad-model-record` | models | A MODEL record does not hold a positive whole number in its columns. |
| `cif-bad-model-number` | models | The model number is not a positive whole number. |
| `duplicate-model-number` | models | Two models have the same number. |
| `endmdl-without-model` | models | An ENDMDL record appears outside a model. |
| `model-not-closed` | models | A model is not closed by an ENDMDL record. |
| `models-differ` | models | A model does not hold the same atoms as the first model. |
| `nested-model` | models | A MODEL record appears inside a model. |
| `anisou-mismatch` | connections | An ANISOU record does not repeat the identity of the atom record before it. |
| `conect-unknown-atom` | connections | A CONECT record names a serial number that no atom has. |
| `atoms-too-close` | distances | Two heavy atoms are closer than 0.5 Angstrom. |
| `cif-bad-tag` | syntax | A tag is not of the form _category.item. |
| `cif-duplicate-tag` | syntax | A tag appears twice. |
| `cif-loop-ragged` | syntax | The number of values in a loop is not a multiple of its number of tags. |
| `cif-loop-without-tags` | syntax | A loop has no tags. |
| `cif-loop-without-values` | syntax | A loop has no values. |
| `cif-multiple-data-blocks` | syntax | The file has more than one data block. |
| `cif-no-data-block` | syntax | The file has no data block. |
| `cif-reserved-word` | syntax | A reserved word of the format (save_, global_, stop_) or a character that starts another syntax was found. |
| `cif-stray-value` | syntax | A value stands where no tag asks for one. |
| `cif-tag-without-value` | syntax | A tag has no value. |
| `cif-text-before-data` | syntax | Text other than comments stands before the first data block. |
| `cif-unterminated-quote` | syntax | A quoted value is not closed on its line. |
| `cif-unterminated-text-field` | syntax | A text field that starts with a semicolon is not closed. |
| `cif-missing-column` | columns | A column that atom_site needs is missing. |
| `cif-mixed-loop` | columns | A loop mixes the tags of atom_site with other tags. |
| `cif-no-atom-site` | columns | The data block has no atom_site category. |

## The report

`check_bytes` returns this dictionary, and `--json` prints it:

| Key | Content |
|---|---|
| `tool`, `verdict` | `structure-check`; `valid` or `refused` |
| `format` | `pdb` or `mmcif`, or null when the format could not be found |
| `counts` | lines; for a valid file also models, atoms, atoms per model, hetero atoms, heavy atoms and the elements of the first model |
| `content_sha256` | for a valid file, the SHA-256 of its atoms in file order (model, group, identity, residue name, element, coordinates in micro-Angstrom); null for a refusal |
| `checks` | each check as `passed`, `failed` or `not run` |
| `problems`, `problem_count`, `scan_stopped` | up to 50 problems, the number found, and whether a limit stopped the scan |
| `not_checked` | what the tool never does, written into every report next to what it did |
| `provenance` | the next section |

## The record of a run

`provenance` holds the SHA-256 and the size of the input, the SHA-256 of the rules, the parameters and the version of the tool. The rules are everything that decides whether a file is accepted: the limits, the sentences, the table of elements, the record names, and the pattern and columns of every field (`structure_check/rules.py`), so a change to any rule changes the hash, and a test pins its value so that such a change is made in the open. The report holds no date, no machine, no path and no platform on purpose, so the same file and the same parameters give the same bytes on any machine, in any working folder, with any hash seed and in any thread; tests check each of these, and a test lets the package run with the clock, the platform, the host name and the working folder made to raise an error.

## Tests

`python scripts/check_test_count.py tests` runs every test file and counts the functions named `test` in them. The count has to equal the number the runner reports as run and as passed (170 of 170). `unittest` alone accepts a test that never registers, for instance one in a class that is not a test case. A skipped test or an expected failure fails the check, and so does a count below a floor given with `--min`. The check itself is tested, with folders that hold a test that never registers, a failing, an erroring, a skipped and an expected-failure test, a file that does not import and a folder with fewer tests than the floor. The suite passes on Python 3.10, 3.11, 3.12 and 3.13.

- `test_accounting.py`: the count check described above, run on folders made for the purpose.
- `test_valid.py`: the valid files are accepted with their counts and elements; the atoms equal those of a plain reader written in `tests/helpers.py` that does not use the package; both formats of one structure give the same atoms; CRLF gives the same content hash as LF; alternate locations and hydrogen at one place are not a clash; models whose rows lack a label sequence number are compared.
- `test_hostile.py` and `tests/fixtures/hostile/`: 174 hostile files, each with the problem and the line that `expected.json` names for it: not a number where a coordinate belongs (nan, infinities, exponents, text, commas, hexadecimal, a blank), every field of the record out of form, records cut short or in the middle of a line, every atom twice, an empty file, binary, UTF-8, tabs, over-long lines, mixed line endings, models that are nested, unclosed, repeated or different, a CONECT to an atom that is not there, a collapsed ligand, an mmCIF with each kind of broken syntax, a column missing, a duplicate id or a model number of zero, and the files read as the wrong format. Every code of the closed list is produced by some file, but three: the option, the file size and the atom count, which have tests of their own. No report holds a path or an exception text.
- `test_distance.py`: the 0.5 Angstrom test is exact. A pair at 0.500 is accepted and one at 0.499 is refused, a 0.3, 0.4 pair is exactly 0.5 (as a float it is not), six decimals in mmCIF, pairs across the origin and across every cell of the grid along each axis and each diagonal, in both orders of the two atoms, and a lattice of 1000 atoms at exactly 0.5 Angstrom.
- `test_encoding.py`: each of the 256 byte values in the text of a PDB record and of an mmCIF line, a byte order mark, UTF-16, the line endings.
- `test_reference.py` and `tests/fixtures/reference-values.json`: the ten valid files read by gemmi 0.7.5 and Biopython 1.88; models, atoms, elements and every coordinate to the micro-Angstrom (as a SHA-256 of the sorted atoms) must equal what they read. Four of the ten files were written by those programs from the made-up structure. `scripts/make_reference_values.py` writes the file and the versions into it; the tests need neither package.
- `test_invariance.py`: the order of the atoms and of the columns of a loop does not change the atoms, a shift by whole Angstrom and a quarter turn move every atom exactly and leave the verdict, CRLF leaves the content hash, a second run, another hash seed and four threads give the same bytes.
- `test_fuzz.py`: 3500 damaged copies of five valid files (a byte changed, deleted, inserted, a line removed, repeated or swapped, the file cut, a hostile token such as `nan` or `\x00` written over a few bytes) from a seeded generator, and 600 files of random bytes or random text. Each must be refused with a report of the closed list or accepted; an accepted file must give the same atoms as the plain reader of the tests; a second run gives the same report. The damage leaves about 10 per cent of the files valid (369 of 3500), so the plain reader is used often. Once, outside the test run, I did the same for 200000 damaged files from five other seeds: 21907 stayed valid and gave the atoms of the plain reader, 178093 were refused, and 58 different codes came up as the first problem.
- `test_provenance.py`: the hash and size of the input, the hash of the rules (pinned), the hash of the content (pinned), the same version in the package, the report and `pyproject.toml`, no date, platform or path in a report, and the package imports only the standard library, opens no file but for reading and calls neither the clock nor the network.
- `test_rules.py`, `test_api.py`, `test_cli.py`, `test_fixtures.py`: the rules hang together (every code has a check, every pattern compiles, the columns do not overlap), the limits and options, the exit codes, and the committed fixtures equal what `scripts/make_fixtures.py` writes, byte for byte.
- `test_budget.py`: a PDB file of 100000 atoms is read in 0.7 to 1.0 s and the test allows 8 s, an mmCIF file of 100000 atoms in 1.2 to 1.8 s (12 s), eight times the atoms take less than 24 times the time (it took 9), the traced memory is 1000 bytes an atom for PDB and 1500 for mmCIF (limits 2500 and 3000), fifteen inputs made to be slow (quotes, quotes and spaces, 100000 comments, 100000 loops, 100000 tags, a million blank lines, one line of 5 MB, a million TER records, 200000 models, a text field of 500000 lines and others) are each read in under 0.5 s and the test allows 4 s, 300000 CONECT records take 0.8 s (limit 8 s), a lattice of 27000 atoms at exactly 0.5 Angstrom 0.2 s (limit 4 s), and the source is 57 KB in ten files (limit 70 KB). Measured on one Mac with Python 3.10 and nothing else running.
- `test_readme.py`: the table above is the code's, and the counts and the version named in this file are the real ones.

To see whether the tests would notice a mistake, I changed the package in 136 ways by hand (a limit, a pattern, a sign, a comparison made inclusive, a cell of the grid left out of the search, a field not checked, a check run in the wrong place, a record accepted that should be refused, a hash that leaves out a byte) and ran the tests, all but the budget and this file, on each copy. The first run caught 103 of the 139 I started with (three of them touched code that I then removed or changed on purpose, which leaves 136). For each fault that could change a result I added a fixture or a test, and 132 of the 136 are caught now. The four that remain cannot change a result, because a second check refuses the same input: a lower case element symbol is also refused by the table of elements, a coordinate of five digits is also refused by the size limit, a refusal never carries a content hash because the hash is only made for a valid file, and a comment that ends the line by `continue` instead of `break` has nothing after it to read.

## Limits

- It checks the form of a file and the one distance above. It does not check bond lengths or angles, chirality, planarity, names against a chemical dictionary, SEQRES, DBREF, HELIX, SHEET, SSBOND, LINK or MASTER against the atoms, or any mmCIF category but atom_site (only the syntax of the rest). The report says so in `not_checked`. A structure with clashes of 1 Angstrom passes; the 0.5 Angstrom limit is there to refuse the impossible, not to judge a model.
- It is strict, and that refuses some files that other programs read. A record name that is not one of the 55 of version 3.3 is refused (some programs write LINKR or USER), as are serial numbers in hybrid-36, a coordinate with other than three decimals, a PDB file with a byte above 126 anywhere, an mmCIF file with two data blocks or a save frame, and a coordinate in mmCIF of five digits before the point. I found no such file among the real ones below.
- I read the files below with it, and only for reading. All 130 mmCIF entries of the RCSB PDB that I had on disk were accepted (707577 atoms in all, read in 13 s), and for each of them the atoms equal those of gemmi to the micro-Angstrom (130 of 130) and those of Biopython within 0.0015 Angstrom, which is the precision of its 32-bit floats (130 of 130). The same 130 written as PDB by gemmi: 130 accepted, the same atoms. Written as PDB by Biopython: 111 accepted and 19 refused, all at column 21, because a ligand with a five-character identifier is written across columns 18 to 22, which the format cannot hold; I take that refusal to be right. 612 PDB files of ligand and protein complexes written by other programs (docking poses, relaxed structures and converted files): 612 accepted, with the same atoms as gemmi and Biopython. The mmCIF that gemmi writes without `setup_entities()` has `.` for the chain of every atom and is refused (`cif-bad-field`); with it the file is accepted.
- It reads the whole file into memory. At the default limit of 1000000 atoms it took 8.7 s and 1.2 GB for a PDB file and 14.8 s and 1.8 GB for an mmCIF file, on one Mac. A bigger file is refused (`too-many-atoms`) unless the limit is raised. It reads no compressed file, and `-` reads standard input whole.
- A file that is cut after a whole row of an mmCIF atom_site cannot be seen, because the format has no end marker. A PDB file that is cut before END is.
- The limits above and the 0.5 Angstrom value are fixed in the code and in every report, and there is no lenient mode.
- I ran the tests on a Mac. The CI runs them on Linux with Python 3.10, 3.12 and 3.13. I did not run them on Windows.

## Data and credits

The structure in the tests is made up (`tests/synth.py`): a peptide on a helix, a heme-like group with an iron, a small ligand, three waters and two atoms with alternate locations. It is not a real structure and says so in its header. The files in `tests/fixtures/` come from it through `scripts/make_fixtures.py`, except four that gemmi and Biopython wrote from it. The real files named under Limits were read from my disk and are not in this repository; `scripts/cross_check.py` compares this tool with gemmi, and with Biopython where asked, on any files or folders you give it.

The reference values were written with gemmi (MPL-2.0, Wojdyr 2022, JOSS 7:4200) and Biopython (BSD-3-Clause, Cock et al. 2009, Bioinformatics 25:1422), versions in `tests/fixtures/reference-values.json`. The formats are the wwPDB format description 3.3 (2011) and the CIF 1.1 syntax (Hall SR, Allen FH, Brown ID (1991) Acta Cryst A47:655). I wrote the code for the structure checks of BrainPermit (Gabr Lab, Columbia University) and took no code from other tools.

## Licence

MIT. See `LICENSE`.
