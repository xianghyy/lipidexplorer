"""Executable, versioned lipid method packages."""
import sys

# Provide aliases for historical / flat package paths
try:
    from .glycerolipids.tg import triacyl_ms2 as tg_triacyl_ms2
    from .glycerolipids.tg.triacyl_ms2 import review as tg_review, controller as tg_controller
    sys.modules['lipid_agent.methods.tg_triacyl_ms2'] = tg_triacyl_ms2
    sys.modules['lipid_agent.methods.tg_triacyl_ms2.review'] = tg_review
    sys.modules['lipid_agent.methods.tg_triacyl_ms2.controller'] = tg_controller
except ImportError:
    pass

try:
    from .glycerolipids.dg import diacyl_ms2 as dg_diacyl_ms2
    from .glycerolipids.dg.diacyl_ms2 import review as dg_review, controller as dg_controller
    sys.modules['lipid_agent.methods.dg_diacyl_ms2'] = dg_diacyl_ms2
    sys.modules['lipid_agent.methods.dg_diacyl_ms2.review'] = dg_review
    sys.modules['lipid_agent.methods.dg_diacyl_ms2.controller'] = dg_controller
except ImportError:
    pass

try:
    from .glycerolipids.mg import monoacyl_ms2 as mg_monoacyl_ms2
    from .glycerolipids.mg.monoacyl_ms2 import review as mg_review, controller as mg_controller
    sys.modules['lipid_agent.methods.mg_monoacyl_ms2'] = mg_monoacyl_ms2
    sys.modules['lipid_agent.methods.mg_monoacyl_ms2.review'] = mg_review
    sys.modules['lipid_agent.methods.mg_monoacyl_ms2.controller'] = mg_controller
except ImportError:
    pass

# Glycerophospholipids aliases
try:
    from .glycerophospholipids.pe import diacyl_ms2 as pe_diacyl_ms2
    from .glycerophospholipids.pe.diacyl_ms2 import review as pe_review, controller as pe_controller
    sys.modules['lipid_agent.methods.pe_diacyl_ms2'] = pe_diacyl_ms2
    sys.modules['lipid_agent.methods.pe_diacyl_ms2.review'] = pe_review
    sys.modules['lipid_agent.methods.pe_diacyl_ms2.controller'] = pe_controller
except ImportError:
    pass

try:
    from .glycerophospholipids.pc import diacyl_ms2 as pc_diacyl_ms2
    from .glycerophospholipids.pc.diacyl_ms2 import review as pc_review, controller as pc_controller
    sys.modules['lipid_agent.methods.pc_diacyl_ms2'] = pc_diacyl_ms2
    sys.modules['lipid_agent.methods.pc_diacyl_ms2.review'] = pc_review
    sys.modules['lipid_agent.methods.pc_diacyl_ms2.controller'] = pc_controller
except ImportError:
    pass

try:
    from .glycerophospholipids.ps import diacyl_ms2 as ps_diacyl_ms2
    from .glycerophospholipids.ps.diacyl_ms2 import review as ps_review, controller as ps_controller
    sys.modules['lipid_agent.methods.ps_diacyl_ms2'] = ps_diacyl_ms2
    sys.modules['lipid_agent.methods.ps_diacyl_ms2.review'] = ps_review
    sys.modules['lipid_agent.methods.ps_diacyl_ms2.controller'] = ps_controller
except ImportError:
    pass

try:
    from .glycerophospholipids.pa import diacyl_ms2 as pa_diacyl_ms2
    from .glycerophospholipids.pa.diacyl_ms2 import review as pa_review, controller as pa_controller
    sys.modules['lipid_agent.methods.pa_diacyl_ms2'] = pa_diacyl_ms2
    sys.modules['lipid_agent.methods.pa_diacyl_ms2.review'] = pa_review
    sys.modules['lipid_agent.methods.pa_diacyl_ms2.controller'] = pa_controller
except ImportError:
    pass

try:
    from .glycerophospholipids.pg import diacyl_ms2 as pg_diacyl_ms2
    from .glycerophospholipids.pg.diacyl_ms2 import review as pg_review, controller as pg_controller
    sys.modules['lipid_agent.methods.pg_diacyl_ms2'] = pg_diacyl_ms2
    sys.modules['lipid_agent.methods.pg_diacyl_ms2.review'] = pg_review
    sys.modules['lipid_agent.methods.pg_diacyl_ms2.controller'] = pg_controller
except ImportError:
    pass

try:
    from .glycerophospholipids.pi import diacyl_ms2 as pi_diacyl_ms2
    from .glycerophospholipids.pi.diacyl_ms2 import review as pi_review, controller as pi_controller
    sys.modules['lipid_agent.methods.pi_diacyl_ms2'] = pi_diacyl_ms2
    sys.modules['lipid_agent.methods.pi_diacyl_ms2.review'] = pi_review
    sys.modules['lipid_agent.methods.pi_diacyl_ms2.controller'] = pi_controller
except ImportError:
    pass

try:
    from .glycerophospholipids.cl import cardiolipin_ms2 as cl_cardiolipin_ms2
    from .glycerophospholipids.cl.cardiolipin_ms2 import review as cl_review, controller as cl_controller
    sys.modules['lipid_agent.methods.cl_cardiolipin_ms2'] = cl_cardiolipin_ms2
    sys.modules['lipid_agent.methods.cl_cardiolipin_ms2.review'] = cl_review
    sys.modules['lipid_agent.methods.cl_cardiolipin_ms2.controller'] = cl_controller
except ImportError:
    pass

# Fatty Acyls & Conjugated Lipids aliases
try:
    from .fatty_acyls.car import carnitine_ms2 as car_carnitine_ms2
    from .fatty_acyls.car.carnitine_ms2 import review as car_review, controller as car_controller
    sys.modules['lipid_agent.methods.car_carnitine_ms2'] = car_carnitine_ms2
    sys.modules['lipid_agent.methods.car_carnitine_ms2.review'] = car_review
    sys.modules['lipid_agent.methods.car_carnitine_ms2.controller'] = car_controller
except ImportError:
    pass

try:
    from .fatty_acyls.coa import fatty_acyl_coa_ms2 as coa_fatty_acyl_coa_ms2
    from .fatty_acyls.coa.fatty_acyl_coa_ms2 import review as coa_review, controller as coa_controller
    sys.modules['lipid_agent.methods.coa_fatty_acyl_coa_ms2'] = coa_fatty_acyl_coa_ms2
    sys.modules['lipid_agent.methods.coa_fatty_acyl_coa_ms2.review'] = coa_review
    sys.modules['lipid_agent.methods.coa_fatty_acyl_coa_ms2.controller'] = coa_controller
except ImportError:
    pass

try:
    from .fatty_acyls.fa import free_acid_ms2 as fa_free_acid_ms2
    from .fatty_acyls.fa.free_acid_ms2 import review as fa_review, controller as fa_controller
    sys.modules['lipid_agent.methods.fa_free_acid_ms2'] = fa_free_acid_ms2
    sys.modules['lipid_agent.methods.fa_free_acid_ms2.review'] = fa_review
    sys.modules['lipid_agent.methods.fa_free_acid_ms2.controller'] = fa_controller
except ImportError:
    pass

try:
    from .fatty_acyls.fahfa import hydroxy_fatty_acid_ester_ms2 as fahfa_hydroxy_fatty_acid_ester_ms2
    from .fatty_acyls.fahfa.hydroxy_fatty_acid_ester_ms2 import review as fahfa_review, controller as fahfa_controller
    sys.modules['lipid_agent.methods.fahfa_hydroxy_fatty_acid_ester_ms2'] = fahfa_hydroxy_fatty_acid_ester_ms2
    sys.modules['lipid_agent.methods.fahfa_hydroxy_fatty_acid_ester_ms2.review'] = fahfa_review
    sys.modules['lipid_agent.methods.fahfa_hydroxy_fatty_acid_ester_ms2.controller'] = fahfa_controller
except ImportError:
    pass

try:
    from .fatty_acyls.nae import ethanolamine_amide_ms2 as nae_ethanolamine_amide_ms2
    from .fatty_acyls.nae.ethanolamine_amide_ms2 import review as nae_review, controller as nae_controller
    sys.modules['lipid_agent.methods.nae_ethanolamine_amide_ms2'] = nae_ethanolamine_amide_ms2
    sys.modules['lipid_agent.methods.nae_ethanolamine_amide_ms2.review'] = nae_review
    sys.modules['lipid_agent.methods.nae_ethanolamine_amide_ms2.controller'] = nae_controller
except ImportError:
    pass

try:
    from .fatty_acyls.oxfa import oxfa_ms2 as oxfa_oxfa_ms2
    from .fatty_acyls.oxfa.oxfa_ms2 import review as oxfa_review, controller as oxfa_controller
    sys.modules['lipid_agent.methods.oxfa_oxfa_ms2'] = oxfa_oxfa_ms2
    sys.modules['lipid_agent.methods.oxfa_oxfa_ms2.review'] = oxfa_review
    sys.modules['lipid_agent.methods.oxfa_oxfa_ms2.controller'] = oxfa_controller
except ImportError:
    pass

try:
    from .fatty_acyls.we import wax_ester_ms2 as we_wax_ester_ms2
    from .fatty_acyls.we.wax_ester_ms2 import review as we_review, controller as we_controller
    sys.modules['lipid_agent.methods.we_wax_ester_ms2'] = we_wax_ester_ms2
    sys.modules['lipid_agent.methods.we_wax_ester_ms2.review'] = we_review
    sys.modules['lipid_agent.methods.we_wax_ester_ms2.controller'] = we_controller
except ImportError:
    pass



