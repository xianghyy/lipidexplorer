from pathlib import Path
from LipidExplorer.loader import load_database_condition
from ..provenance import sha256_file

def validate_library(path):
    p=Path(path); db=load_database_condition(str(p)); rules=db.lipid_ion_conditions
    return {'status':'valid','library':str(p.resolve()),'sha256':sha256_file(p),'rule_count':len(rules),'adduct_count':len(db.adduct_ions),'substituent_group_count':len(db.substituent_groups),'product_ion_count':sum(len(r.product_ions) for r in rules)}
