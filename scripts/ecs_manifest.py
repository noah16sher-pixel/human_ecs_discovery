"""Canonical 60-gene Human Endocannabinoidome (eCBome) manifest and organ system mappings."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List


@dataclass(frozen=True)
class ManifestGene:
    symbol: str
    category: str
    axis: str
    role: str
    human_specific_note: str = ""


ECBOME_MANIFEST: List[ManifestGene] = [
    # Canonical CB receptors (2)
    ManifestGene("CNR1", "receptor", "canonical_cb", "Gi/o-coupled CB1 receptor"),
    ManifestGene("CNR2", "receptor", "canonical_cb", "Gi/o-coupled CB2 receptor"),
    # Extended eCBome GPCRs (7)
    ManifestGene("GPR55", "receptor", "extended_gpcr", "LPI / cannabinoid-responsive GPCR"),
    ManifestGene("GPR18", "receptor", "extended_gpcr", "NAGly / RvD2 / cannabinoid-responsive GPCR"),
    ManifestGene("GPR119", "receptor", "extended_gpcr", "OEA / 2-OG-activated incretin GPCR"),
    ManifestGene("GPR3", "receptor", "extended_gpcr", "Constitutively active class-A orphan lipid GPCR"),
    ManifestGene("GPR6", "receptor", "extended_gpcr", "Constitutively active class-A orphan lipid GPCR"),
    ManifestGene("GPR12", "receptor", "extended_gpcr", "Constitutively active class-A orphan lipid GPCR"),
    ManifestGene("HTR1A", "receptor", "extended_gpcr", "Serotonin 5-HT1A receptor with CBD/eCB crosstalk"),
    # Ionotropic TRP channels (6)
    ManifestGene("TRPV1", "receptor", "trp_channel", "AEA/NADA-activated vanilloid calcium channel"),
    ManifestGene("TRPV2", "receptor", "trp_channel", "Cannabinoid/lipid-modulated TRP channel"),
    ManifestGene("TRPV3", "receptor", "trp_channel", "Epithelial/keratinocyte eCB-modulated TRP channel"),
    ManifestGene("TRPV4", "receptor", "trp_channel", "2-AG/EET-modulated mechano-osmotic TRP channel"),
    ManifestGene("TRPA1", "receptor", "trp_channel", "Electrophile/cannabinoid-modulated TRP channel"),
    ManifestGene("TRPM8", "receptor", "trp_channel", "Cold/menthol receptor inhibited by AEA/cannabinoids"),
    # Nuclear receptors (3)
    ManifestGene("PPARA", "receptor", "nuclear_receptor", "OEA/PEA nuclear receptor"),
    ManifestGene("PPARD", "receptor", "nuclear_receptor", "Acyl-lipid nuclear receptor"),
    ManifestGene("PPARG", "receptor", "nuclear_receptor", "AEA/2-AG/metabolite nuclear receptor"),
    # 2-AG / MAG biosynthesis (5)
    ManifestGene("DAGLA", "biosynthesis", "2ag_synthesis", "sn-1 diacylglycerol lipase alpha"),
    ManifestGene("DAGLB", "biosynthesis", "2ag_synthesis", "sn-1 diacylglycerol lipase beta"),
    ManifestGene("PLCB1", "biosynthesis", "2ag_synthesis", "Phospholipase C beta 1 (DAG precursor)"),
    ManifestGene("PLCB4", "biosynthesis", "2ag_synthesis", "Phospholipase C beta 4 (DAG precursor)"),
    ManifestGene("ABHD16A", "biosynthesis", "2ag_synthesis", "Phosphatidylserine lipase / eCBome lipase"),
    # NAE / AEA biosynthesis (11)
    ManifestGene("NAPEPLD", "biosynthesis", "nae_synthesis", "Canonical NAPE phospholipase D"),
    ManifestGene("ABHD4", "biosynthesis", "nae_synthesis", "NAPE/lyso-NAPE hydrolase"),
    ManifestGene("GDE1", "biosynthesis", "nae_synthesis", "Glycerophosphodiester phosphodiesterase 1 (GP-NAE -> NAE)"),
    ManifestGene("GDPD1", "biosynthesis", "nae_synthesis", "GDE4 lyso-NAPE phospholipase D"),
    ManifestGene("GDPD3", "biosynthesis", "nae_synthesis", "GDE7 lyso-NAPE phospholipase D"),
    ManifestGene("PTPN22", "biosynthesis", "nae_synthesis", "Phospho-anandamide phosphatase"),
    ManifestGene("INPP5D", "biosynthesis", "nae_synthesis", "SHIP1 phospho-anandamide phosphatase"),
    ManifestGene("PLA2G4E", "biosynthesis", "nae_synthesis", "Calcium-dependent N-acyltransferase (NAPE synthesis)"),
    ManifestGene("PLAAT1", "biosynthesis", "nae_synthesis", "Ca2+-independent N-acyltransferase (HRASLS1)"),
    ManifestGene("PLAAT3", "biosynthesis", "nae_synthesis", "PLA2G16 / AdPLA N-acyltransferase & PLA1/2"),
    ManifestGene("PLAAT5", "biosynthesis", "nae_synthesis", "HRASLS5 N-acyltransferase"),
    # Catabolic & clearance enzymes (10)
    ManifestGene("MGLL", "catabolism", "mag_clearance", "Monoacylglycerol lipase (primary 2-AG hydrolase)"),
    ManifestGene("FAAH", "catabolism", "nae_clearance", "Fatty acid amide hydrolase 1"),
    ManifestGene(
        "FAAH2",
        "catabolism",
        "nae_clearance",
        "Fatty acid amide hydrolase 2 (lipid-droplet localized)",
        human_specific_note="Present in humans/primates; absent in mouse and rat",
    ),
    ManifestGene("NAAA", "catabolism", "nae_clearance", "Lysosomal N-acylethanolamine acid amidase"),
    ManifestGene("ABHD6", "catabolism", "mag_clearance", "Postsynaptic/microglial 2-AG hydrolase"),
    ManifestGene("ABHD12", "catabolism", "mag_clearance", "LysoPS / microglial 2-AG hydrolase"),
    ManifestGene("CES1", "catabolism", "mag_clearance", "Human hepatic/macrophage carboxylesterase 1 (2-AG/eCB hydrolysis)"),
    ManifestGene("CES2", "catabolism", "mag_clearance", "Human intestinal/hepatic carboxylesterase 2 (2-AG hydrolysis)"),
    ManifestGene("PLAAT2", "catabolism", "nae_synthesis", "HRASLS2 phospholipid-metabolizing enzyme"),
    ManifestGene("PLAAT4", "catabolism", "nae_synthesis", "RARRES3/TIG3 phospholipid-metabolizing enzyme"),
    # Oxygenation / eicosanoid shunt enzymes (7)
    ManifestGene("PTGS1", "oxygenation", "cox_shunt", "COX-1 (prostaglandin ethanolamide/glycerol ester shunt)"),
    ManifestGene("PTGS2", "oxygenation", "cox_shunt", "COX-2 (prostaglandin ethanolamide/glycerol ester shunt)"),
    ManifestGene("ALOX15", "oxygenation", "lox_shunt", "15-lipoxygenase (15-HETE-G / HETE-EA)"),
    ManifestGene("ALOX12", "oxygenation", "lox_shunt", "12-lipoxygenase (12-HETE-G / HETE-EA)"),
    ManifestGene("ALOX5", "oxygenation", "lox_shunt", "5-lipoxygenase (eCB oxygenation)"),
    ManifestGene("CYP2J2", "oxygenation", "cyp_shunt", "Epoxygenase converting AEA/2-AG to EET-EAs/EET-Gs"),
    ManifestGene("CYP4F2", "oxygenation", "cyp_shunt", "Omega-hydroxylase acting on AEA / fatty acid amides"),
    # Intracellular chaperones, carriers, and lipid mobilizers (10)
    ManifestGene("FABP1", "chaperone", "lipid_chaperone", "Hepatic/intestinal fatty acid & acyl-lipid binding protein"),
    ManifestGene("FABP3", "chaperone", "lipid_chaperone", "Heart/brain cytosolic AEA/2-AG chaperone"),
    ManifestGene("FABP4", "chaperone", "lipid_chaperone", "Adipocyte/macrophage lipid chaperone"),
    ManifestGene("FABP5", "chaperone", "lipid_chaperone", "Ubiquitous AEA/2-AG intracellular carrier to FAAH/PPARs"),
    ManifestGene("FABP7", "chaperone", "lipid_chaperone", "Radial glia/astrocyte/neural AEA carrier"),
    ManifestGene("SCP2", "chaperone", "lipid_chaperone", "Sterol carrier protein 2 (AEA/2-AG intracellular carrier)"),
    ManifestGene("CD36", "chaperone", "lipid_transport", "Membrane fatty acid translocase / lipid uptake"),
    ManifestGene("SLC27A4", "chaperone", "lipid_transport", "FATP4 acyl-CoA synthetase / fatty acid transport"),
    ManifestGene("PNPLA2", "chaperone", "lipid_mobilization", "ATGL neutral lipase feeding DAG pools"),
    ManifestGene("ABHD12B", "catabolism", "mag_clearance", "ABHD12 paralog serine hydrolase"),
]

MANIFEST_SYMBOLS: List[str] = [g.symbol for g in ECBOME_MANIFEST]
MANIFEST_BY_SYMBOL: Dict[str, ManifestGene] = {g.symbol: g for g in ECBOME_MANIFEST}

# Explicit gene groups for Sender-Receiver circuit scoring
SENDER_2AG_SYNTH = ["DAGLA", "DAGLB"]
SENDER_2AG_SINK = ["MGLL", "ABHD6", "ABHD12"]
SENDER_NAE_SYNTH = ["NAPEPLD", "ABHD4", "GDE1", "PTPN22", "PLA2G4E"]
SENDER_NAE_SINK = ["FAAH", "FAAH2", "NAAA"]
OXIDATIVE_SHUNT = ["PTGS2", "ALOX15"]

RECEIVER_RECEPTORS = [
    "CNR1", "CNR2", "GPR55", "GPR18", "GPR119",
    "TRPV1", "TRPV2", "TRPV3", "TRPV4", "TRPA1",
    "PPARA", "PPARG", "HTR1A",
]
CHAPERONE_GENES = ["FABP3", "FABP5", "FABP7", "SCP2"]

# Negative control housekeeping / non-ECS genes for permutation & specificity checks
NEGATIVE_CONTROL_GENES = [
    "ACTB", "GAPDH", "B2M", "RPLP0", "TBP", "HPRT1", "HBB", "HBA1"
]

# Mapping CZ CELLxGENE Census tissue_general values -> 11 major human organ systems
TISSUE_GENERAL_TO_SYSTEM: Dict[str, str] = {
    # 1. Nervous System
    "brain": "01_nervous",
    "spinal cord": "01_nervous",
    "nervous system": "01_nervous",
    "central nervous system": "01_nervous",
    "peripheral nervous system": "01_nervous",
    "cerebrospinal fluid": "01_nervous",
    "cortex": "01_nervous",
    # 2. Digestive / Gastrointestinal System
    "intestine": "02_digestive",
    "small intestine": "02_digestive",
    "large intestine": "02_digestive",
    "colon": "02_digestive",
    "stomach": "02_digestive",
    "esophagus": "02_digestive",
    "esophagogastric junction": "02_digestive",
    "liver": "02_digestive",
    "pancreas": "02_digestive",
    "gallbladder": "02_digestive",
    "tongue": "02_digestive",
    "digestive system": "02_digestive",
    "salivary gland": "02_digestive",
    "saliva": "02_digestive",
    "lamina propria": "02_digestive",
    "paracolic gutter": "02_digestive",
    "omentum": "02_digestive",
    # 3. Respiratory System
    "lung": "03_respiratory",
    "respiratory system": "03_respiratory",
    "nose": "03_respiratory",
    "trachea": "03_respiratory",
    "pleura": "03_respiratory",
    "pleural fluid": "03_respiratory",
    # 4. Cardiovascular System
    "heart": "04_cardiovascular",
    "vasculature": "04_cardiovascular",
    "blood vessel": "04_cardiovascular",
    # 5. Immune / Hematopoietic System
    "blood": "05_immune",
    "bone marrow": "05_immune",
    "spleen": "05_immune",
    "lymph node": "05_immune",
    "thymus": "05_immune",
    "tonsil": "05_immune",
    "immune system": "05_immune",
    # 6. Urinary / Renal System
    "kidney": "06_urinary",
    "bladder organ": "06_urinary",
    "urinary bladder": "06_urinary",
    "ureter": "06_urinary",
    # 7. Reproductive System
    "ovary": "07_reproductive",
    "uterus": "07_reproductive",
    "testis": "07_reproductive",
    "prostate gland": "07_reproductive",
    "placenta": "07_reproductive",
    "breast": "07_reproductive",
    "fallopian tube": "07_reproductive",
    "reproductive system": "07_reproductive",
    "milk": "07_reproductive",
    # 8. Endocrine System
    "thyroid gland": "08_endocrine",
    "adrenal gland": "08_endocrine",
    "endocrine gland": "08_endocrine",
    "pituitary gland": "08_endocrine",
    "exocrine gland": "08_endocrine",
    # 9. Musculoskeletal System
    "musculature": "09_musculoskeletal",
    "skeletal system": "09_musculoskeletal",
    "connective tissue": "09_musculoskeletal",
    "tendon of semitendinosus": "09_musculoskeletal",
    "hindlimb": "09_musculoskeletal",
    "forelimb": "09_musculoskeletal",
    # 10. Integumentary & Adipose System
    "skin of body": "10_integumentary_adipose",
    "adipose tissue": "10_integumentary_adipose",
    "mucosa": "10_integumentary_adipose",
    "scalp": "10_integumentary_adipose",
    "axilla": "10_integumentary_adipose",
    # 11. Sensory / Ocular System
    "eye": "11_sensory",
    "ear": "11_sensory",
    "sensory system": "11_sensory",
}

if __name__ == "__main__":
    print(f"Total manifest genes: {len(ECBOME_MANIFEST)} (unique: {len(set(MANIFEST_SYMBOLS))})")
