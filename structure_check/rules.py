"""
The rules of structure-check, in one place, so that one hash covers all of them.

Everything that decides whether a file is accepted is written here as data: the limits, the closed list of problem
codes with one plain sentence each, the table of elements, the record names of the PDB format, and the pattern of
every fixed-width field. The code in pdb.py, cif.py and checks.py reads these and decides nothing of its own. The
SHA-256 of the canonical text of RULES goes into every report, so a change of any rule changes the hash.
MIT licence.
"""

# Limits that a caller may change (smaller or larger); the values used are written into every report.
DEFAULT_LIMITS = {
    'max_bytes': 268435456,          # 256 MiB of input
    'max_atoms': 1000000,            # ATOM and HETATM records in all models together
    'max_problems_scanned': 1000,    # the scan stops here and the report says so
    'max_close_pairs': 20,           # the distance check stops here and the report says so
}

# Limits that are part of the rules and cannot be changed by a caller.
FIXED = {
    'max_problems_reported': 50,
    'pdb_line_chars': 80,
    'cif_line_chars': 10000,
    'min_heavy_distance_um': 500000,       # 0.5 Angstrom in micro-Angstrom; a pair strictly closer is refused
    'coordinate_abs_max_um': 9999999999,   # 9999.999999 Angstrom in micro-Angstrom
    'cif_coordinate_decimals_max': 6,
    'occupancy_range': [0, 1],
    'b_factor_abs_max': 9999.99,
    'text_bytes': 'tab, line feed, carriage return, and the printable ASCII range 0x20 to 0x7E',
}

# One plain sentence for every problem a report can hold. Nothing else ever reaches a reader: no exception text, no
# class name, no path. A code that is not in this table cannot be reported.
CODES = {
    # the file as a whole
    'file-too-large': 'The file is larger than the limit set for this check.',
    'empty-file': 'The file has no content.',
    'not-text': 'The file contains a byte that is not tab, line feed, carriage return or printable ASCII.',
    'unknown-format': 'The file is neither a PDB file nor an mmCIF file.',
    'bad-format-option': 'The format asked for is not pdb or mmcif.',
    'mixed-line-endings': 'The file mixes line feed and carriage return plus line feed as line endings.',
    'bare-carriage-return': 'A carriage return that is not followed by a line feed was found.',
    'line-too-long': 'A line is longer than the format allows.',
    'too-many-atoms': 'The file has more atoms than the limit set for this check.',
    'too-many-problems': 'The scan stopped because the number of problems reached the limit.',
    # PDB records
    'blank-line': 'A blank line stands between records.',
    'unknown-record': 'The record name is not one of the PDB record names.',
    'record-after-end': 'A record follows the END record.',
    'missing-end': 'The last record is neither END nor ENDMDL, so the file may be cut off.',
    'atom-record-short': 'An ATOM or HETATM record ends before the end of the z coordinate.',
    'nonblank-spacer': 'A column that must be blank is not blank.',
    'bad-serial': 'The atom serial number is not a right-justified whole number of up to five digits.',
    'bad-atom-name': 'The atom name is empty.',
    'bad-alt-loc': 'The alternate location indicator is not a letter, a digit or a blank.',
    'bad-residue-name': 'The residue name is empty or holds a character that is not a letter or a digit.',
    'bad-chain-id': 'The chain identifier is not a letter, a digit or a blank.',
    'bad-residue-number': 'The residue number is not a right-justified whole number of up to four digits.',
    'bad-insertion-code': 'The insertion code is not a letter, a digit or a blank.',
    'bad-coordinate': 'A coordinate is not a plain decimal number in the form the format fixes.',
    'bad-occupancy': 'The occupancy is not blank and is not a decimal number from 0 to 1.',
    'bad-b-factor': 'The temperature factor is not blank and is not a plain decimal number.',
    'bad-element': 'The element symbol is not one of the element symbols.',
    'element-missing': 'The element symbol is missing, so the atom cannot be classed as hydrogen or heavy.',
    'bad-charge': 'The charge is not blank and is not a digit followed by plus or minus.',
    'bad-ter': 'A TER record has a serial number that is not a whole number.',
    'bad-anisou': 'An ANISOU record does not hold six whole numbers in its columns.',
    'anisou-mismatch': 'An ANISOU record does not repeat the identity of the atom record before it.',
    'bad-conect': 'A CONECT record holds a field that is not a whole number five characters wide.',
    'conect-unknown-atom': 'A CONECT record names a serial number that no atom has.',
    # PDB models
    'bad-model-record': 'A MODEL record does not hold a positive whole number in its columns.',
    'duplicate-model-number': 'Two models have the same number.',
    'nested-model': 'A MODEL record appears inside a model.',
    'endmdl-without-model': 'An ENDMDL record appears outside a model.',
    'model-not-closed': 'A model is not closed by an ENDMDL record.',
    'atom-outside-model': 'An atom stands outside a model in a file that has models.',
    # mmCIF syntax
    'cif-text-before-data': 'Text other than comments stands before the first data block.',
    'cif-no-data-block': 'The file has no data block.',
    'cif-multiple-data-blocks': 'The file has more than one data block.',
    'cif-reserved-word': 'A reserved word of the format (save_, global_, stop_) or a character that starts another syntax was found.',
    'cif-unterminated-quote': 'A quoted value is not closed on its line.',
    'cif-unterminated-text-field': 'A text field that starts with a semicolon is not closed.',
    'cif-tag-without-value': 'A tag has no value.',
    'cif-loop-without-tags': 'A loop has no tags.',
    'cif-loop-without-values': 'A loop has no values.',
    'cif-loop-ragged': 'The number of values in a loop is not a multiple of its number of tags.',
    'cif-duplicate-tag': 'A tag appears twice.',
    'cif-bad-tag': 'A tag is not of the form _category.item.',
    'cif-mixed-loop': 'A loop mixes the tags of atom_site with other tags.',
    'cif-stray-value': 'A value stands where no tag asks for one.',
    # mmCIF atom_site
    'cif-no-atom-site': 'The data block has no atom_site category.',
    'cif-missing-column': 'A column that atom_site needs is missing.',
    'cif-bad-group': 'The group is neither ATOM nor HETATM.',
    'cif-bad-id': 'The atom id is not a whole number.',
    'cif-duplicate-id': 'Two atoms have the same id.',
    'cif-bad-field': 'A value is empty, unknown, or holds a character it may not hold.',
    'cif-bad-model-number': 'The model number is not a positive whole number.',
    # identity and geometry, both formats
    'no-atoms': 'The file has no atom.',
    'duplicate-atom': 'Two atoms of one model have the same identity.',
    'models-differ': 'A model does not hold the same atoms as the first model.',
    'atoms-too-close': 'Two heavy atoms are closer than 0.5 Angstrom.',
}

# The 118 element symbols and D for deuterium.
ELEMENTS = (
    'H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo '
    'Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl '
    'Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og D'
).split()

# Elements that are not heavy atoms for the distance check.
HYDROGEN = ('H', 'D')

# The record names of the PDB format, version 3.3, and the older ones that are still found in files.
PDB_RECORDS = (
    'HEADER OBSLTE TITLE SPLIT CAVEAT COMPND SOURCE KEYWDS EXPDTA NUMMDL MDLTYP AUTHOR REVDAT SPRSDE JRNL REMARK '
    'DBREF DBREF1 DBREF2 SEQADV SEQRES MODRES HET HETNAM HETSYN FORMUL HELIX SHEET TURN SSBOND LINK SLTBRG CISPEP SITE '
    'CRYST1 ORIGX1 ORIGX2 ORIGX3 SCALE1 SCALE2 SCALE3 MTRIX1 MTRIX2 MTRIX3 MODEL ATOM ANISOU SIGATM SIGUIJ TER HETATM '
    'ENDMDL CONECT MASTER END'
).split()

# The pattern of every fixed-width field of an ATOM or HETATM record. Each is applied with a full match to the columns
# named, counted from 1. A field that may be blank is tested for blank first.
PDB_FIELDS = {
    'serial':     {'columns': [7, 11],  'pattern': ' *[0-9]+'},
    'name':       {'columns': [13, 16], 'pattern': '[ -~]{4}'},
    'alt_loc':    {'columns': [17, 17], 'pattern': '[A-Za-z0-9 ]'},
    'res_name':   {'columns': [18, 20], 'pattern': ' *[A-Za-z0-9]+ *'},
    'chain':      {'columns': [22, 22], 'pattern': '[A-Za-z0-9 ]'},
    'res_seq':    {'columns': [23, 26], 'pattern': ' *-?[0-9]+'},
    'ins_code':   {'columns': [27, 27], 'pattern': '[A-Za-z0-9 ]'},
    'x':          {'columns': [31, 38], 'pattern': ' *-?[0-9]+\\.[0-9]{3}'},
    'y':          {'columns': [39, 46], 'pattern': ' *-?[0-9]+\\.[0-9]{3}'},
    'z':          {'columns': [47, 54], 'pattern': ' *-?[0-9]+\\.[0-9]{3}'},
    'occupancy':  {'columns': [55, 60], 'pattern': ' *[0-9]+\\.[0-9]{2}'},
    'b_factor':   {'columns': [61, 66], 'pattern': ' *-?[0-9]+\\.[0-9]{2}'},
    'element':    {'columns': [77, 78], 'pattern': ' [A-Z]|[A-Z]{2}'},
    'charge':     {'columns': [79, 80], 'pattern': '[0-9][+-]'},
}
PDB_SPACERS = [[12, 12], [21, 21], [28, 30]]

# Other fixed-width fields.
PDB_OTHER = {
    'model_number': {'columns': [11, 14], 'pattern': ' *[0-9]+'},
    'conect_field': {'pattern': ' *[0-9]+', 'width': 5},
    'anisou_u':     {'columns': [29, 70], 'pattern': '(?: *-?[0-9]+){6}', 'width': 7},
    'ter_serial':   {'columns': [7, 11], 'pattern': ' *[0-9]+'},
}

# What an mmCIF value must look like, by column of atom_site. A value of ? or . means unknown and is refused where the
# column is listed as required to be known.
CIF_NUMBER = '-?[0-9]{1,4}(?:\\.[0-9]{1,6})?'
CIF_ATOM_SITE = {
    'required_columns': ['group_pdb', 'id', 'type_symbol', 'cartn_x', 'cartn_y', 'cartn_z'],
    'one_of': [['label_atom_id', 'auth_atom_id'], ['label_comp_id', 'auth_comp_id'], ['label_asym_id', 'auth_asym_id']],
    'groups': ['ATOM', 'HETATM'],
    'id_pattern': '[0-9]{1,12}',
    'model_pattern': '[0-9]{1,9}',
    'occupancy_pattern': '[0-9]+(?:\\.[0-9]+)?',
    'b_factor_pattern': '-?[0-9]+(?:\\.[0-9]+)?',
    'text_pattern': '[!-~]+',
}

# Facts about what the tool never does, written into every report next to what it did.
NOT_CHECKED = [
    ['bond lengths and angles', 'only the distance between heavy atoms is checked'],
    ['stereochemistry', 'no chirality, planarity or clash other than the 0.5 Angstrom limit'],
    ['names against a chemical dictionary', 'residue names and atom names are checked for form, not for meaning'],
    ['sequence and header records against the atoms', 'SEQRES, DBREF, HELIX, SHEET, SSBOND, LINK, MASTER and the like are read as text only'],
    ['other mmCIF categories', 'only the syntax of the whole file and the atom_site category are checked'],
    ['a cut at a row boundary of an mmCIF file', 'the format has no end marker, so a cut after a whole row cannot be seen'],
]

PDB_CHECKS = ['limits', 'encoding', 'lines', 'records', 'fields', 'identity', 'models', 'connections', 'distances']
CIF_CHECKS = ['limits', 'encoding', 'lines', 'syntax', 'columns', 'fields', 'identity', 'models', 'distances']

# The check each problem code belongs to. A report lists every check as passed, failed or not run.
CHECK_OF = {
    'file-too-large': 'limits', 'too-many-atoms': 'limits', 'too-many-problems': 'limits',
    'empty-file': 'encoding', 'not-text': 'encoding', 'unknown-format': 'encoding', 'bad-format-option': 'encoding',
    'mixed-line-endings': 'lines', 'bare-carriage-return': 'lines', 'line-too-long': 'lines', 'blank-line': 'lines',
    'unknown-record': 'records', 'record-after-end': 'records', 'missing-end': 'records', 'atom-record-short': 'records',
    'nonblank-spacer': 'fields', 'bad-serial': 'fields', 'bad-atom-name': 'fields', 'bad-alt-loc': 'fields',
    'bad-residue-name': 'fields', 'bad-chain-id': 'fields', 'bad-residue-number': 'fields',
    'bad-insertion-code': 'fields', 'bad-coordinate': 'fields', 'bad-occupancy': 'fields', 'bad-b-factor': 'fields',
    'bad-element': 'fields', 'element-missing': 'fields', 'bad-charge': 'fields', 'bad-ter': 'fields',
    'bad-anisou': 'fields', 'bad-conect': 'fields',
    'anisou-mismatch': 'connections', 'conect-unknown-atom': 'connections',
    'bad-model-record': 'models', 'duplicate-model-number': 'models', 'nested-model': 'models',
    'endmdl-without-model': 'models', 'model-not-closed': 'models', 'atom-outside-model': 'models',
    'models-differ': 'models', 'cif-bad-model-number': 'models',
    'duplicate-atom': 'identity', 'no-atoms': 'identity', 'cif-duplicate-id': 'identity',
    'atoms-too-close': 'distances',
    'cif-text-before-data': 'syntax', 'cif-no-data-block': 'syntax', 'cif-multiple-data-blocks': 'syntax',
    'cif-reserved-word': 'syntax', 'cif-unterminated-quote': 'syntax', 'cif-unterminated-text-field': 'syntax',
    'cif-stray-value': 'syntax', 'cif-tag-without-value': 'syntax', 'cif-loop-without-tags': 'syntax', 'cif-loop-without-values': 'syntax',
    'cif-loop-ragged': 'syntax', 'cif-duplicate-tag': 'syntax', 'cif-bad-tag': 'syntax',
    'cif-mixed-loop': 'columns', 'cif-no-atom-site': 'columns', 'cif-missing-column': 'columns',
    'cif-bad-group': 'fields', 'cif-bad-id': 'fields', 'cif-bad-field': 'fields',
}

RULES = {
    'limits_default': DEFAULT_LIMITS,
    'fixed': FIXED,
    'codes': CODES,
    'elements': list(ELEMENTS),
    'hydrogen': list(HYDROGEN),
    'pdb_records': list(PDB_RECORDS),
    'pdb_fields': PDB_FIELDS,
    'pdb_spacers': PDB_SPACERS,
    'pdb_other': PDB_OTHER,
    'cif_number': CIF_NUMBER,
    'cif_atom_site': CIF_ATOM_SITE,
    'not_checked': NOT_CHECKED,
    'pdb_checks': PDB_CHECKS,
    'cif_checks': CIF_CHECKS,
    'check_of': CHECK_OF,
}
