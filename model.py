from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional


@dataclass(frozen=True)
class AdductIon:
    ion_key: str
    name: str
    charge: int
    formula: str


@dataclass(frozen=True)
class Modification:
    mod_key: str
    mod_type: str
    key_filter: Optional[str]
    target_structure: str
    replace_structure: str


@dataclass(frozen=True)
class SubstituentTarget:
    site_key: str
    base_key: str
    direction: str
    # XML subModification@variantMode.  ``base-and-each`` means the
    # unmodified substituent and every applicable modification are independent
    # candidates; the historical default keeps the existing sequential mode.
    modification_mode: Optional[str] = None
    modifications: tuple[Modification, ...] = ()


@dataclass(frozen=True)
class DoubleBondLimit:
    c_index: int
    max_db: int


@dataclass(frozen=True)
class ProductIon:
    product_key: str
    category: str
    level: int
    charge: int
    expression: str

    # Optional attributes observed in library.xml
    parent_key: Optional[str] = None
    ion_filter: Optional[str] = None
    name: Optional[str] = None
    sub_mod_filter: Optional[str] = None
    # Exact substituent member applicability, e.g. Resolvin_D2-d5@R1.
    # Semicolon-delimited choices are OR, unlike modification templates.
    sub_key_filter: Optional[str] = None


@dataclass(frozen=True)
class EvidenceCondition:
    """Optional hard MS/MS evidence constraints for one adduct path.

    Product-ion ``ion_filter`` remains an applicability filter.  These fields
    express source-method conditions such as required diagnostic ions or a
    forbidden diagnostic m/z, without changing the normal score weights.
    """

    ion_filter: Optional[str] = None
    required_all: tuple[str, ...] = ()
    required_any: tuple[str, ...] = ()
    min_any: int = 0
    forbidden_mz: tuple[float, ...] = ()
    forbidden_precursor_losses: tuple[float, ...] = ()
    forbidden_products: tuple[ProductIon, ...] = ()


@dataclass(frozen=True)
class LipidIonCondition:
    class_key: str
    tname: str
    group: str
    site: int
    fa_chain: int
    subclass_key: str
    subclass_name: str

    base_structure_type: Optional[str] = None
    base_structure: Optional[str] = None

    # `baseModification` element exists in many entries and may contain nested tags.
    # Preserve it as raw XML (string) to ensure we don't lose information.
    base_modification_raw_xml: Optional[str] = None

    min_sum_c: Optional[int] = None
    max_sum_c: Optional[int] = None
    min_sum_u: Optional[int] = None
    max_sum_u: Optional[int] = None

    substituent_targets: tuple[SubstituentTarget, ...] = ()
    double_bond_limits: tuple[DoubleBondLimit, ...] = ()

    adduct_ion_conditions: tuple[str, ...] = ()
    product_ions: tuple[ProductIon, ...] = ()
    evidence_conditions: tuple[EvidenceCondition, ...] = ()

    # Any child elements we don't explicitly model are captured here as raw XML strings.
    unknown_children: tuple[str, ...] = ()


@dataclass(frozen=True)
class Substituent:
    sub_key: str
    right_structure: str
    left_structure: str


@dataclass(frozen=True)
class SubstituentGroup:
    sg_key: str
    type: str
    substituents: tuple[Substituent, ...] = ()


@dataclass
class DatabaseCondition:
    adduct_ions: dict[str, AdductIon] = field(default_factory=dict)
    substituent_groups: dict[str, SubstituentGroup] = field(default_factory=dict)
    lipid_ion_conditions: list[LipidIonCondition] = field(default_factory=list)
