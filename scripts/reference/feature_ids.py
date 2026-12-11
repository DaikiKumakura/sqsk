"""List feature identifiers with gffutils (reference for ADR-0026).

Usage: feature_ids.py FILE FEATURE_TYPE ATTRIBUTE > ids.txt
Prints the sorted distinct values of ATTRIBUTE over features of FEATURE_TYPE.
"""
import sys

import gffutils

path, ftype, attr = sys.argv[1:4]
db = gffutils.create_db(path, ":memory:", merge_strategy="create_unique",
                        disable_infer_genes=True, disable_infer_transcripts=True,
                        keep_order=True)
ids = set()
for f in db.features_of_type(ftype):
    v = f.attributes.get(attr)
    if v and v[0]:
        ids.add(v[0])
print("\n".join(sorted(ids)))
