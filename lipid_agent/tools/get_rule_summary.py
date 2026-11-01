def get_rule_summary(engine,class_key=None):
 rules=[r for r in engine.db.lipid_ion_conditions if class_key is None or r.class_key==class_key]
 return [{'class_key':r.class_key,'subclass_key':r.subclass_key,'subclass_name':r.subclass_name,'adducts':list(r.adduct_ion_conditions),'product_ions':len(r.product_ions)} for r in rules]
