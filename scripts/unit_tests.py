import numpy as np
import astropy.table as table
from astropy.io import ascii
import os

import bibtexparser
import local_volume_database as lvdb
from collections import Counter

import numpy.ma as ma

import yaml

lvdb_path = os.environ.get('LVDBDIR')
print("lvdb_path", lvdb_path)

comb_all = table.Table(ascii.read(lvdb_path + 'data/comb_all.csv'))

## read the bibliography once; used by check_references() and check_discovery_location_references()
library = bibtexparser.parse_file(lvdb_path + 'table/lvdb.bib')
bib_keys = set(entry.key for entry in library.entries)

lvdb.add_column(comb_all,'structure_exponential','ref_structure_exponential', col_type='U50')
lvdb.add_column(comb_all,'structure_plummer','ref_structure_plummer', col_type='U50')
lvdb.add_column(comb_all,'structure_eff','ref_structure_eff', col_type='U50')
lvdb.add_column(comb_all,'star_formation_history','ref_star_formation_history', col_type='U50')

lvdb.add_column(comb_all,'distance','distance_fixed_host', col_type=bool)
lvdb.add_column(comb_all,'distance','distance_measurement_method', col_type='U50')

def ra_dec_values():
    print("unit tests started")
    ra_dec_to_large = comb_all[np.logical_or.reduce((comb_all['ra']<0, comb_all['ra']>360., comb_all['dec']<-90, comb_all['dec']>90.))]
    if len(ra_dec_to_large)==0:
        print("ra dec checked")
    else:
        print("ra_dec_to_large", len(ra_dec_to_large))
        for i in range(len(ra_dec_to_large)):
            print(i, ra_dec_to_large['key'][i], ra_dec_to_large['ra'][i], ra_dec_to_large['dec'][i])
        print()
    print("check for repeats:")
    print(Counter(comb_all['name']).most_common(10))

def check_references():
    print('checking references')
    ref_keys = ['ref_structure', 'ref_age', 'ref_distance', 'ref_m_v', 'ref_stellar_kinematics', 'ref_vlos_systemic', 'ref_proper_motion', 'ref_metallicity_spectroscopic', 'ref_structure_king', 'ref_structure_sersic', 'ref_metallicity_isochrone', 'ref_flux_HI', 'ref_HI_kinematics', 'ref_metallicity_photometric','ref_structure_exponential','ref_structure_plummer','ref_structure_eff','ref_star_formation_history']

    all_reference = np.array([])
    for i in ref_keys:
        all_reference = np.ma.concatenate([comb_all[i], all_reference ])

    keep = np.zeros(len(all_reference), dtype=bool)
    for i in range(len(all_reference)):
        if np.ma.is_masked(all_reference[i])==False:
            keep[i] = True
        else:
            keep[i] = False
    all_reference_clean = all_reference[keep]
    print("number of references",len(all_reference_clean), len(all_reference))

    print("bib_keys length", len(bib_keys))
    reference_counts = Counter(all_reference_clean)
    bad_reference = []
    for i in reference_counts.keys():
        if i not in bib_keys:
            bad_reference.append(i)
            # print(i)
    print("bad references follow")
    ## one line per use: reference, yaml key, field (same format as check_discovery_location_references)
    missing = []          # (reference, yaml key, field)
    for bad in bad_reference:
        for ref in ref_keys:
            for key in comb_all['key'][comb_all[ref]==bad]:
                missing.append((bad, key, ref))
    print("number of missing references", len(missing))
    for bad, key, field in sorted(missing):
        print(bad, key, field)
    ## summary of how many times each missing reference is used, most used first
    print("missing reference counts:", Counter({bad: reference_counts[bad] for bad in bad_reference}).most_common())
    print('references checked')

def check_distance():
    print("check for distance measurements fixed to host values")
    fixed_host = comb_all[comb_all['distance_fixed_host'] == True]
    print("number of dwarfs fixed to host distance",len(comb_all), len(fixed_host))

    keep = np.zeros(len(fixed_host), dtype=bool)
    for i in range(len(fixed_host)):
        if ma.is_masked(fixed_host['distance_measurement_method'][i])==False:
            keep[i]=True
        else:
            keep[i]=False
    temp_fixed = fixed_host[keep]
    print("number of dwarfs fixed to host distance with distance_measurement_method",len(temp_fixed))
    print("distance_measurement_method", Counter(temp_fixed['distance_measurement_method']))
    system_with_issue =temp_fixed[temp_fixed['distance_measurement_method']!='host']
    print("number of systems with host distance issue", len(system_with_issue))
    print(system_with_issue['key'])

    large_errors = comb_all[np.logical_or(comb_all['distance_modulus_em'] >1, comb_all['distance_modulus_ep'] >1)]
    print("number of systems with large distance errors", len(large_errors))
    print(large_errors['key'])

def check_keys():
    print("check that keys are unique")
    x = list(Counter(comb_all['key']).values())
    
    print("Counter keys", Counter(x))
    if len(list(Counter(x).keys()))>1:
        print("keys issue")
        print("repeat keys", Counter(comb_all['key']).most_common(5))
    print("end keys test")

def check_yaml_files():
    ## files to check
    path = lvdb_path + "data_input/"
    dir_list = os.listdir(path)
    dir_list = [i for i in dir_list if i.endswith('.yaml')]
    
    # load example yaml keys files, these are the default yaml keys
    with open(lvdb_path + 'code/example_yaml.yaml', 'r') as stream:
        example_yaml_keys = yaml.load(stream, Loader=yaml.Loader)

    ## check yaml files if extra keys are in the files
    for i in range(len(dir_list)):
        yaml_name  = path + dir_list[i]
        with open(yaml_name, 'r') as stream:
            stream_yaml = yaml.load(stream, Loader=yaml.Loader)
            for stream_yaml_keys in list(stream_yaml.keys()):
                if stream_yaml_keys not in list(example_yaml_keys.keys()):
                    print("overall yaml key wrong",  stream_yaml['key'], stream_yaml_keys)
                elif stream_yaml_keys in ['key', 'table', 'notes']:
                    continue
                else:
                    for stream_yaml_keys_keys in list(stream_yaml[stream_yaml_keys].keys()):
                        if stream_yaml_keys_keys not in list(example_yaml_keys[stream_yaml_keys].keys()):
                            print("extra yaml key ",  stream_yaml['key'], stream_yaml_keys, stream_yaml_keys_keys)

def check_discovery_location_references():
    ## ref_discovery and ref_location are not in comb_all.csv, so read them from the yaml files
    print("checking ref_discovery and ref_location")
    path = lvdb_path + "data_input/"
    dir_list = [i for i in os.listdir(path) if i.endswith('.yaml')]

    missing = []          # (reference, yaml key, field)
    for name in dir_list:
        with open(path + name, 'r') as stream:
            stream_yaml = yaml.load(stream, Loader=yaml.Loader)

        refs = []
        discovery = (stream_yaml.get('name_discovery') or {}).get('ref_discovery')
        if discovery is not None:
            if isinstance(discovery, str):
                discovery = [discovery]
            refs += [(r, 'ref_discovery') for r in discovery]
        location = (stream_yaml.get('location') or {}).get('ref_location')
        if location is not None:
            refs.append((location, 'ref_location'))

        for ref, field in refs:
            if ref not in bib_keys:
                missing.append((ref, stream_yaml['key'], field))

    print("number of missing ref_discovery/ref_location references", len(missing))
    for ref, key, field in sorted(missing):
        print(ref, key, field)
    print("missing discovery/location reference counts:", Counter([m[0] for m in missing]).most_common())
    print("discovery/location references checked")

def check_infinite_values():
    ## check that no +/-inf values leaked into the combined table (see issue #49).
    ## these should be masked/empty instead -- typically caused by taking log10()
    ## of a value derived from a masked (missing) input without checking the mask first.
    ## this was written by Claude
    print("checking for inf/-inf values")
    n_bad_total = 0
    for col in comb_all.colnames:
        if comb_all[col].dtype.kind != 'f':
            continue
        vals = np.ma.filled(np.ma.masked_invalid(comb_all[col]), np.nan)
        bad = np.isinf(vals)
        n_bad = np.sum(bad)
        if n_bad > 0:
            n_bad_total += n_bad
            print("inf/-inf found in column", col, ":", n_bad, "system(s)")
            print(comb_all['key'][bad])
    if n_bad_total == 0:
        print("no inf/-inf values found")
    else:
        print("TOTAL inf/-inf values found:", n_bad_total)

ra_dec_values()
check_references()
check_discovery_location_references()
check_distance()
check_keys()
check_yaml_files()
check_infinite_values()

print("unit tests completed")